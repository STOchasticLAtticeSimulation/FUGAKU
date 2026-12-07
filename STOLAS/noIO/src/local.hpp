#ifndef INCLUDED_local_hpp_
#define INCLUDED_local_hpp_

// slocal: evolve only the cube [-Rlocal,Rlocal]^3 and the even sublattice (for <N>).
// Noise: direct Fourier sum on the cube, (NLnoise/2)^3 FFT of the folded spectrum on the sublattice.

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

static_assert(!slocal || (!spower && !sfield && !sanimation && !EoI_noise && internumber == 0),
              "slocal: power spectrum / field / animation output, EoI noise and zoom-in need the full box");
static_assert(!slocal || Rlocal >= 6, "slocal: Rlocal must be >= 6");
static_assert(!slocal || NLnoise % 4 == 0, "slocal: NLnoise must be a multiple of 4");
static_assert(!(slocal || szeta) || 2*Rlocal + 1 <= NLnoise, "2*Rlocal+1 must be <= NLnoise");
#if MODEL==2
static_assert(!slocal, "slocal is not supported for MODEL 2");
#endif

// ---- evolved points and <N> ----

inline std::vector<int> evolveIdx;
inline std::vector<int> gridIdx;
inline std::array<bool,NLnoiseAll> regionmask{};

constexpr int NLgrid = NLnoise/2;
constexpr int NLgridHalf = NLgrid/2 + 1;
constexpr int NLgridAll = NLgrid*NLgrid*NLgrid;

constexpr int NRprofile = slocal ? Rlocal - 2 : NLnoise/2;

inline std::vector<int> region_coordinates() {
  std::vector<int> J;
  for (int t = -Rlocal; t <= Rlocal; t++) J.push_back(t < 0 ? t + NLnoise : t);
  return J;
}

inline void init_local_region() {
  static bool is_initialized = false;
  if (is_initialized) return;
  is_initialized = true;

  if (!slocal) {
    evolveIdx.resize(NLnoiseAll);
    for (int i = 0; i < NLnoiseAll; i++) evolveIdx[i] = i;
    regionmask.fill(true);
    return;
  }

  std::vector<bool> evolvedmask(NLnoiseAll, false);
  regionmask.fill(false);
  const std::vector<int> J = region_coordinates();
  for (int a : J) for (int b : J) for (int c : J) {
    int idx = index(a, b, c);
    regionmask[idx] = true;
    evolvedmask[idx] = true;
  }

  gridIdx.reserve(NLgridAll);
  for (int yi = 0; yi < NLgrid; yi++) for (int yj = 0; yj < NLgrid; yj++) for (int yk = 0; yk < NLgrid; yk++) {
    int idx = index(2*yi, 2*yj, 2*yk);
    gridIdx.push_back(idx);
    evolvedmask[idx] = true;
  }

  for (int n = 0; n < NLnoiseAll; n++) if (evolvedmask[n]) evolveIdx.push_back(n);

  std::cout << "Local evolution : " << evolveIdx.size() << " / " << NLnoiseAll << " points (region R = "
            << Rlocal << ": " << J.size()*J.size()*J.size() << ", even sublattice for <N>: " << gridIdx.size() << ")" << std::endl;
}

// slocal: the even-sublattice average equals the box average up to the modes k_i in {0, NLnoise/2}, which get no noise
inline double BoxAverageN(const std::array<double,NLnoiseAll>& Ndata) {
  if (!slocal) {
    double Nsum = 0;
    for (size_t n = 0; n < NLnoiseAll; n++) Nsum += Ndata[n];
    return Nsum / NLnoiseAll;
  }

  double Nsum = 0;
  for (int idx : gridIdx) Nsum += Ndata[idx];
  return Nsum / gridIdx.size();
}

// ---- zeta output on the cube ----

constexpr int NZcube = 2*Rlocal + 1;
constexpr int NZcubeAll = NZcube*NZcube*NZcube;

// do not use (a + NLnoise) % NLnoise: Apple clang 21 -O2/-O3 miscompiles it in save_zeta_local
inline int ZetaLatticeIndex(int a, int b, int c) {
  return index(a < 0 ? a + NLnoise : a, b < 0 ? b + NLnoise : b, c < 0 ? c + NLnoise : c);
}

// ---- direct Fourier sum on Jx x Jy x Jz ----
// dw(x) = Re sum_{half-space modes} w0 v exp(+2 pi i n.x/NLnoise), summed over k, j, i in turn

struct LocalMode {
  int i, j, k;
  double re, im;
  double w0;
};

struct LocalShellColumns {
  std::vector<int> order;
  std::vector<int> colStart;
  std::vector<int> colJ;
  std::vector<int> iStart;
  std::vector<int> iVal;
  std::vector<int> bucket;

  int ncol() const { return (int)colJ.size(); }
  int nI() const { return (int)iVal.size(); }

  void build(const std::vector<LocalMode>& modes) {
    const int nmode = modes.size();
    bucket.assign((size_t)NLnoise*NLnoise, 0);
    for (const LocalMode& m : modes) bucket[(size_t)m.i*NLnoise + m.j]++;

    colStart.clear(); colJ.clear(); iStart.clear(); iVal.clear();
    int pos = 0;
    for (int i = 0; i < NLnoise; i++) {
      bool first = true;
      for (int j = 0; j < NLnoise; j++) {
        int &b = bucket[(size_t)i*NLnoise + j];
        if (b == 0) continue;
        if (first) { iStart.push_back(colJ.size()); iVal.push_back(i); first = false; }
        colStart.push_back(pos);
        colJ.push_back(j);
        int nb = b;
        b = pos;
        pos += nb;
      }
    }
    colStart.push_back(pos);
    iStart.push_back(colJ.size());

    order.resize(nmode);
    for (int m = 0; m < nmode; m++) order[bucket[(size_t)modes[m].i*NLnoise + modes[m].j]++] = m;
  }
};

class LocalNoise {
public:
  void init(const std::vector<int>& Jx, const std::vector<int>& Jy, const std::vector<int>& Jz) {
    nx = Jx.size(); ny = Jy.size(); nz = Jz.size();
    phasetable(Jx, Exr, Exi);
    phasetable(Jy, Eyr, Eyi);
    phasetable(Jz, Ezr, Ezi);
    latticeIdx.resize(size());
    for (size_t a = 0; a < nx; a++)
      for (size_t b = 0; b < ny; b++)
        for (size_t c = 0; c < nz; c++)
          latticeIdx[(a*ny + b)*nz + c] = index(Jx[a], Jy[b], Jz[c]);
    out.assign(size(), 0.);
  }

  size_t size() const { return nx*ny*nz; }

  double cost(const LocalShellColumns& cols, size_t nmode) const {
    return 8.*nmode*nz + 8.*cols.ncol()*ny*nz + 4.*cols.nI()*nx*ny*nz;
  }

  void evaluate(const std::vector<LocalMode>& modes, const LocalShellColumns& cols) {
    const int ncol = cols.ncol(), nI = cols.nI();
    const size_t nyz = ny*nz;
    Ar.resize((size_t)ncol*nz); Ai.resize((size_t)ncol*nz);
    Br.resize((size_t)nI*nyz);  Bi.resize((size_t)nI*nyz);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,16)
#endif
    for (int col = 0; col < ncol; col++) {
      double *ar = &Ar[(size_t)col*nz], *ai = &Ai[(size_t)col*nz];
      for (size_t c = 0; c < nz; c++) { ar[c] = 0.; ai[c] = 0.; }
      for (int p = cols.colStart[col]; p < cols.colStart[col+1]; p++) {
        const LocalMode& m = modes[cols.order[p]];
        const double vr = m.w0*m.re, vi = m.w0*m.im;
        const double *er = &Ezr[(size_t)m.k*nz], *ei = &Ezi[(size_t)m.k*nz];
        for (size_t c = 0; c < nz; c++) {
          ar[c] += vr*er[c] - vi*ei[c];
          ai[c] += vr*ei[c] + vi*er[c];
        }
      }
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,1)
#endif
    for (int ii = 0; ii < nI; ii++) {
      double *br = &Br[(size_t)ii*nyz], *bi = &Bi[(size_t)ii*nyz];
      for (size_t q = 0; q < nyz; q++) { br[q] = 0.; bi[q] = 0.; }
      for (int col = cols.iStart[ii]; col < cols.iStart[ii+1]; col++) {
        const int j = cols.colJ[col];
        const double *ar = &Ar[(size_t)col*nz], *ai = &Ai[(size_t)col*nz];
        for (size_t b = 0; b < ny; b++) {
          const double er = Eyr[(size_t)j*ny + b], ei = Eyi[(size_t)j*ny + b];
          double *brb = br + b*nz, *bib = bi + b*nz;
          for (size_t c = 0; c < nz; c++) {
            brb[c] += ar[c]*er - ai[c]*ei;
            bib[c] += ar[c]*ei + ai[c]*er;
          }
        }
      }
    }

#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static)
#endif
    for (size_t a = 0; a < nx; a++) {
      for (size_t b = 0; b < ny; b++) {
        double *o = &out[(a*ny + b)*nz];
        for (size_t c = 0; c < nz; c++) o[c] = 0.;
        for (int ii = 0; ii < nI; ii++) {
          const int i = cols.iVal[ii];
          const double er = Exr[(size_t)i*nx + a], ei = Exi[(size_t)i*nx + a];
          const double *br = &Br[(size_t)ii*nyz + b*nz], *bi = &Bi[(size_t)ii*nyz + b*nz];
          for (size_t c = 0; c < nz; c++) o[c] += br[c]*er - bi[c]*ei;
        }
      }
    }
  }

  std::vector<double> out;
  std::vector<int> latticeIdx;

private:
  size_t nx = 0, ny = 0, nz = 0;
  std::vector<double> Exr, Exi, Eyr, Eyi, Ezr, Ezi;
  std::vector<double> Ar, Ai, Br, Bi;

  static void phasetable(const std::vector<int>& J, std::vector<double>& Er, std::vector<double>& Ei) {
    Er.resize((size_t)NLnoise*J.size());
    Ei.resize((size_t)NLnoise*J.size());
    for (int n = 0; n < NLnoise; n++)
      for (size_t t = 0; t < J.size(); t++) {
        long long p = ((long long)n * J[t]) % NLnoise;
        double th = 2.*M_PI*p/NLnoise;
        Er[(size_t)n*J.size() + t] = cos(th);
        Ei[(size_t)n*J.size() + t] = sin(th);
      }
  }
};

// ---- noise on the evolved points ----

inline void grid_buffer_clear();
inline void grid_buffer_add(int i, int j, int k, double re, double im);
inline void grid_transform();
inline double grid_buffer_get(int yi, int yj, int yk);

inline std::vector<LocalMode> localModes;
inline LocalShellColumns localColumns;
inline LocalNoise localCube;
inline LocalNoise localGrid;

constexpr double gridFFTcostFactor = 6.;
inline double grid_fft_cost() {
  return gridFFTcostFactor * NLgridAll * std::log2((double)NLgridAll);
}

inline void init_local_noise() {
  static bool is_initialized = false;
  if (is_initialized) return;
  is_initialized = true;

  const std::vector<int> J = region_coordinates();
  localCube.init(J, J, J);
  std::vector<int> Jg;
  for (int t = 0; t < NLnoise; t += 2) Jg.push_back(t);
  localGrid.init(Jg, Jg, Jg);
}

inline void local_noise_dwlist(int Nfield) {
  localColumns.build(localModes);
  const size_t nmode = localModes.size();

  if (localGrid.cost(localColumns, nmode) < grid_fft_cost()) {
    localGrid.evaluate(localModes, localColumns);
    const int ng = localGrid.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int q = 0; q < ng; q++) dwlist[Nfield][localGrid.latticeIdx[q]] = localGrid.out[q];
  } else {
    // fold the spectrum onto the sublattice: F_q = sum_{n = q mod NLgrid} a_n
    grid_buffer_clear();
    for (const LocalMode& m : localModes) {
      int qk = m.k % NLgrid;
      if (qk <= NLgrid/2) grid_buffer_add(m.i % NLgrid, m.j % NLgrid, qk, m.re, m.im);
      // Hermitian partner (stored separately on the k = 0 and NLnoise/2 planes)
      if (m.k != 0 && m.k != NLnoise/2) {
        qk = (NLnoise - m.k) % NLgrid;
        if (qk <= NLgrid/2)
          grid_buffer_add((NLnoise - m.i) % NLgrid, (NLnoise - m.j) % NLgrid, qk, m.re, -m.im);
      }
    }
    grid_transform();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int yi = 0; yi < NLgrid; yi++)
      for (int yj = 0; yj < NLgrid; yj++)
        for (int yk = 0; yk < NLgrid; yk++)
          dwlist[Nfield][index(2*yi, 2*yj, 2*yk)] = grid_buffer_get(yi, yj, yk);
  }

  localCube.evaluate(localModes, localColumns);
  const int nc = localCube.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int q = 0; q < nc; q++) dwlist[Nfield][localCube.latticeIdx[q]] = localCube.out[q];
}

#endif
