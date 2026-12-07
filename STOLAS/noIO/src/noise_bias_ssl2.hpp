#ifndef INCLUDED_noise_bias_ssl2_hpp_
#define INCLUDED_noise_bias_ssl2_hpp_

#include <cstdlib>
#include "noise_shell.hpp"
#include "cssl.h"

// Fujitsu C-SSL II backend (Fugaku's FFTW has no SVE codelets).
// c_dm_v3drcf is in-place with the last dimension padded to SSL2_K.
constexpr int SSL2_K = 2*NLnoiseHalf;
inline std::array<double, (size_t)NLnoise*NLnoise*SSL2_K> ssl2buf{};

// slocal sublattice
constexpr int SSL2_KG = 2*NLgridHalf;
inline std::array<double, (size_t)NLgrid*NLgrid*SSL2_KG> ssl2grid{};

inline void init_noise_modes();

inline void init_fftw_global() {
  static bool is_initialized = false;
  if (!is_initialized) {
    init_shell_radius();
    init_noise_modes();
    is_initialized = true;
  }
}

inline void ssl2_c2r_transform() {
  int isin = 1, isn = -1, icon = 0;
  c_dm_v3drcf(ssl2buf.data(), SSL2_K, NLnoise, NLnoise, NLnoise, isin, isn, &icon);
  if (icon != 0) {
    std::cerr << "c_dm_v3drcf failed, icon=" << icon << std::endl;
    std::exit(1);
  }
}

// in-place transform destroys the input
inline void noise_buffer_clear() {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < NLnoise; i++) {
    std::fill(ssl2buf.begin() + (size_t)i*NLnoise*SSL2_K, ssl2buf.begin() + (size_t)(i+1)*NLnoise*SSL2_K, 0.0);
  }
}

inline void noise_buffer_set(int i, int j, int k, double re, double im) {
  size_t row = ((size_t)i*NLnoise + j) * SSL2_K;
  ssl2buf[row + 2*k]     = re;
  ssl2buf[row + 2*k + 1] = im;
}

inline void noise_transform() {
  ssl2_c2r_transform();
}

inline double noise_buffer_get(int idx) {
  int i = idx/(NLnoise*NLnoise), j = (idx/NLnoise)%NLnoise, k = idx%NLnoise;
  return ssl2buf[((size_t)i*NLnoise + j) * SSL2_K + k];
}

inline void grid_buffer_clear() {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < NLgrid; i++) {
    std::fill(ssl2grid.begin() + (size_t)i*NLgrid*SSL2_KG, ssl2grid.begin() + (size_t)(i+1)*NLgrid*SSL2_KG, 0.0);
  }
}

inline void grid_buffer_add(int i, int j, int k, double re, double im) {
  size_t row = ((size_t)i*NLgrid + j) * SSL2_KG;
  ssl2grid[row + 2*k]     += re;
  ssl2grid[row + 2*k + 1] += im;
}

inline void grid_transform() {
  int isin = 1, isn = -1, icon = 0;
  c_dm_v3drcf(ssl2grid.data(), SSL2_KG, NLgrid, NLgrid, NLgrid, isin, isn, &icon);
  if (icon != 0) {
    std::cerr << "c_dm_v3drcf (sublattice) failed, icon=" << icon << std::endl;
    std::exit(1);
  }
}

inline double grid_buffer_get(int yi, int yj, int yk) {
  return ssl2grid[((size_t)yi*NLgrid + yj) * SSL2_KG + yk];
}

#include "noise_sparse.hpp"

#endif
