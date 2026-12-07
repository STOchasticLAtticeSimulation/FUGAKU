#ifndef INCLUDED_noise_sparse_hpp_
#define INCLUDED_noise_sparse_hpp_

// Noise on the nsigma shell: only the shell modes are filled (sorted by |k| once).
// The bias is added in Fourier space as biasshift/count on every shell mode.

#include <algorithm>
#include <cstdlib>

struct NoiseMode {
  double r;
  int i, j, k;
  int src;       // lattice index for the random numbers
  bool real;
  bool partner;  // value = conj(value of src)
  bool zero;     // not classified by complexpoint(): value 0 (|k| > NLnoise/2 only)
  double w0;     // 1 on the k=0 and k=NLnoise/2 planes, 2 otherwise
};

inline std::vector<NoiseMode> noiseModes;
inline std::vector<double> allRadiiSorted;
inline std::vector<double> noiseModeRe;
inline std::vector<double> noiseModeIm;
inline std::vector<char> noiseModeIn;

inline std::array<double,NFIELDS+2> noise_dw0{}; // unbiased dw at the origin (weight)

inline void init_noise_modes() {
  static bool is_initialized = false;
  if (is_initialized) return;
  is_initialized = true;

  allRadiiSorted.assign(shellRadius.begin(), shellRadius.end());
  std::sort(allRadiiSorted.begin(), allRadiiSorted.end());

  for (int i = 0; i < NLnoise; i++) {
    for (int j = 0; j < NLnoise; j++) {
      for (int k = 0; k < NLnoiseHalf; k++) {
        int idx = i*NLnoise*NLnoise + j*NLnoise + k;
        NoiseMode m;
        m.r = shellRadius[idx];
        m.i = i; m.j = j; m.k = k;
        m.w0 = (k == 0 || k == NLnoise/2) ? 1. : 2.;
        m.zero = false;
        if (realpoint(i, j, k, NLnoise)) {
          m.src = idx; m.real = true; m.partner = false;
        } else if (complexpoint(i, j, k, NLnoise)) {
          m.src = idx; m.real = false; m.partner = false;
        } else {
          int ip = (i == 0 ? 0 : NLnoise - i);
          int jp = (j == 0 ? 0 : NLnoise - j);
          int kp = (k == 0 ? 0 : NLnoise - k);
          m.src = ip*NLnoise*NLnoise + jp*NLnoise + kp; m.real = false; m.partner = true;
          if (!complexpoint(ip, jp, kp, NLnoise)) {
            m.zero = true;
            if (m.r < NLnoise/2) {
              std::cerr << "init_noise_modes: unclassified mode (" << i << "," << j << "," << k
                        << ") inside |k| < NLnoise/2" << std::endl;
              std::exit(1);
            }
          }
        }
        noiseModes.push_back(m);
      }
    }
  }
  std::stable_sort(noiseModes.begin(), noiseModes.end(),
                   [](const NoiseMode& a, const NoiseMode& b) { return a.r < b.r; });
  noiseModeRe.resize(noiseModes.size());

  if (slocal) {
    noiseModeIm.resize(noiseModes.size());
    noiseModeIn.resize(noiseModes.size());
    init_local_noise();
  }
}

inline bool in_noise_shell(double r, double nsigma) {
  return std::abs(r - nsigma) <= dn/2.;
}

inline void shell_mode_value(const NoiseMode& m, int seed, size_t step, int Nfield, int InterpolatingNo,
                             double sqrt_count, double& re, double& im) {
  double z0, z1;
  point_normals((uint64_t)seed, (uint64_t)InterpolatingNo, (uint64_t)step, (uint64_t)Nfield, (uint64_t)m.src, z0, z1);
  if (m.real) {
    re = z0; im = 0.0;
  } else {
    re = z0 * inv_sqrt2; im = z1 * inv_sqrt2;
    if (m.partner) im = -im;
  }
  re /= sqrt_count;
  im /= sqrt_count;
}

inline void dwlist_gen_local(int lo, int hi, double bshift, int Nfield) {
  localModes.clear();
  for (int p = lo; p < hi; p++) {
    if (!noiseModeIn[p]) continue;
    const NoiseMode& m = noiseModes[p];
    localModes.push_back({m.i, m.j, m.k, noiseModeRe[p] + bshift, noiseModeIm[p], m.w0});
  }
  local_noise_dwlist(Nfield);
}

// biasshift: bias * G(N) * sqrt(dN)
void dwlist_gen(double N, int seed, size_t step, int Nfield, int InterpolatingNo, double biasshift = 0.) {
  const double nsigma = sigma*exp(N);
  const double eps = 1e-9;
  const double rlo = nsigma - dn/2. - eps, rhi = nsigma + dn/2. + eps;

  int count = 0;
  for (auto p = std::lower_bound(allRadiiSorted.begin(), allRadiiSorted.end(), rlo);
       p != allRadiiSorted.end() && *p <= rhi; ++p) {
    if (in_noise_shell(*p, nsigma)) count++;
  }

  const int nEvolve = evolveIdx.size();
  if (count == 0) {
    for (int s = 0; s < nEvolve; s++) dwlist[Nfield][evolveIdx[s]] = 0.0;
    noise_dw0[Nfield] = 0.0;
    return;
  }

  auto cmp = [](const NoiseMode& m, double r) { return m.r < r; };
  const int lo = std::lower_bound(noiseModes.begin(), noiseModes.end(), rlo, cmp) - noiseModes.begin();
  int hi = lo;
  while (hi < (int)noiseModes.size() && noiseModes[hi].r <= rhi) hi++;

  const double sqrt_count = sqrt((double)count);
  const double bshift = biasshift * (1.0/count);

  if (slocal) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int p = lo; p < hi; p++) {
      const NoiseMode& m = noiseModes[p];
      noiseModeIn[p] = in_noise_shell(m.r, nsigma);
      if (!noiseModeIn[p] || m.zero) { noiseModeRe[p] = 0.0; noiseModeIm[p] = 0.0; continue; }
      shell_mode_value(m, seed, step, Nfield, InterpolatingNo, sqrt_count, noiseModeRe[p], noiseModeIm[p]);
    }
    double dw0 = 0.;
    for (int p = lo; p < hi; p++) dw0 += noiseModes[p].w0 * noiseModeRe[p];
    noise_dw0[Nfield] = dw0;

    dwlist_gen_local(lo, hi, bshift, Nfield);
    return;
  }

  noise_buffer_clear();

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int p = lo; p < hi; p++) {
    const NoiseMode& m = noiseModes[p];
    if (!in_noise_shell(m.r, nsigma)) { noiseModeRe[p] = 0.0; continue; }
    if (m.zero) { noiseModeRe[p] = 0.0; noise_buffer_set(m.i, m.j, m.k, bshift, 0.0); continue; }

    double re, im;
    shell_mode_value(m, seed, step, Nfield, InterpolatingNo, sqrt_count, re, im);
    noiseModeRe[p] = re;
    noise_buffer_set(m.i, m.j, m.k, re + bshift, im);
  }

  double dw0 = 0.;
  for (int p = lo; p < hi; p++) dw0 += noiseModes[p].w0 * noiseModeRe[p];
  noise_dw0[Nfield] = dw0;

  noise_transform();

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int s = 0; s < nEvolve; s++) {
    int idx = evolveIdx[s];
    dwlist[Nfield][idx] = noise_buffer_get(idx);
  }
}

#endif
