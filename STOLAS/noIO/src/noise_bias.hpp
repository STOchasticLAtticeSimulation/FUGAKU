#ifndef INCLUDED_noise_bias_hpp_
#define INCLUDED_noise_bias_hpp_

#include <cstring>
#include "noise_shell.hpp"

// FFTW backend: NLnoise^3 c2r (full box) or (NLnoise/2)^3 c2r (slocal sublattice).

inline fftw_complex *inhalf;
inline double *out;
inline fftw_plan plan;
inline fftw_complex *gridhalf;
inline double *gridout;
inline fftw_plan gridplan;

inline fftw_plan make_c2r_plan(int n, fftw_complex *in, double *o) {
  const std::string wisdomfile = sdatadir+"/wisdom"+std::to_string(n)+"_c2r.dat";
  fftw_plan p;
  if(splan && FFTWwisdom){
    p = fftw_plan_dft_c2r_3d(n, n, n, in, o, FFTW_PATIENT);
    fftw_export_wisdom_to_filename(wisdomfile.c_str());
    std::cout << "Make the FFTW plan." << std::endl;
    FFTwisdomFirst=true;
  }
  else if (FFTWwisdom){
    fftw_import_wisdom_from_filename(wisdomfile.c_str());
    p = fftw_plan_dft_c2r_3d(n, n, n, in, o, FFTW_WISDOM_ONLY);
  }
  else{
    p = fftw_plan_dft_c2r_3d(n, n, n, in, o, FFTW_MEASURE);
  }
  return p;
}

inline void init_noise_modes();

inline void init_fftw_global() {
  static bool is_initialized = false;
  if (!is_initialized) {
    init_shell_radius();
    init_noise_modes();
    fftw_init_threads();
    #ifdef _OPENMP
      fftw_plan_with_nthreads(omp_get_max_threads());
    #endif

    if (!slocal) {
      inhalf = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * NLnoiseHalfAll);
      out = fftw_alloc_real(NLnoiseAll);
      plan = make_c2r_plan(NLnoise, inhalf, out);
    } else {
      gridhalf = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * NLgrid*NLgrid*NLgridHalf);
      gridout = fftw_alloc_real(NLgridAll);
      gridplan = make_c2r_plan(NLgrid, gridhalf, gridout);
    }

    is_initialized = true;
  }
}

// c2r destroys its input
inline void noise_buffer_clear() {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < NLnoise; i++) {
    std::memset(inhalf + (size_t)i*NLnoise*NLnoiseHalf, 0, sizeof(fftw_complex)*NLnoise*NLnoiseHalf);
  }
}

inline void noise_buffer_set(int i, int j, int k, double re, double im) {
  size_t h = ((size_t)i*NLnoise + j)*NLnoiseHalf + k;
  inhalf[h][0] = re;
  inhalf[h][1] = im;
}

inline void noise_transform() {
  fftw_execute(plan);
}

inline double noise_buffer_get(int idx) {
  return out[idx];
}

inline void grid_buffer_clear() {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < NLgrid; i++) {
    std::memset(gridhalf + (size_t)i*NLgrid*NLgridHalf, 0, sizeof(fftw_complex)*NLgrid*NLgridHalf);
  }
}

inline void grid_buffer_add(int i, int j, int k, double re, double im) {
  size_t h = ((size_t)i*NLgrid + j)*NLgridHalf + k;
  gridhalf[h][0] += re;
  gridhalf[h][1] += im;
}

inline void grid_transform() {
  fftw_execute(gridplan);
}

inline double grid_buffer_get(int yi, int yj, int yk) {
  return gridout[((size_t)yi*NLgrid + yj)*NLgrid + yk];
}

#include "noise_sparse.hpp"

#endif
