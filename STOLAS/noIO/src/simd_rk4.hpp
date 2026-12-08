#ifndef INCLUDED_simd_rk4_hpp_
#define INCLUDED_simd_rk4_hpp_

// SIMD RK4 drift step for MODEL==2 (results in driftedPhievol; phievol is unchanged).

#if defined(__ARM_FEATURE_SVE)
#include <arm_sve.h>
#endif

static std::array<state_type,NLnoiseAll> driftedPhievol{};

inline void scalar_rk4_rhs(double ph, double pp, double &dph, double &dpp) {
  double vv   = (ph>phi1) ? (V0+B1*(ph-phi1)-B2*phi2)
              : (ph>phi2) ? (V0+B2*(ph-phi1-phi2))
                          : (V0+B3*(ph-phi2)-B2*phi1);
  double vphi = (ph>phi1) ? B1 : (ph>phi2) ? B2 : B3;
  double H = std::sqrt((pp*pp*0.5 + vv)/3.0);
  dph = pp/H;
  dpp = -3.0*pp - vphi/H;
}

inline void scalar_rk4_step(double& ph, double& pp, double h) {
  double k1p,k1i,k2p,k2i,k3p,k3i,k4p,k4i;
  scalar_rk4_rhs(ph, pp, k1p, k1i);
  scalar_rk4_rhs(ph+0.5*h*k1p, pp+0.5*h*k1i, k2p, k2i);
  scalar_rk4_rhs(ph+0.5*h*k2p, pp+0.5*h*k2i, k3p, k3i);
  scalar_rk4_rhs(ph+h*k3p,     pp+h*k3i,     k4p, k4i);
  ph += h/6.0*(k1p+2*k2p+2*k3p+k4p);
  pp += h/6.0*(k1i+2*k2i+2*k3i+k4i);
}

inline void scalar_rk4_drift_tail(const state_type* phievol, state_type* out,
                                   int from, int to, int ndivLocal, double dNsubLocal) {
  for (int i = from; i < to; i++) {
    double ph = phievol[i][0], pp = phievol[i][1];
    for (int dn = 0; dn < ndivLocal; dn++) scalar_rk4_step(ph, pp, dNsubLocal);
    out[i][0] = ph; out[i][1] = pp;
  }
}

#if defined(__ARM_FEATURE_SVE)
// SVE (Fugaku): not tested on hardware

inline void simd_rhs_sve(svbool_t pg, svfloat64_t vphi1, svfloat64_t vphi2,
                          svfloat64_t vB1, svfloat64_t vB2, svfloat64_t vB3,
                          svfloat64_t vV0mB2phi1, svfloat64_t vV0mB2phi1phi2, svfloat64_t vV0mB1phi1mB2phi2,
                          svfloat64_t vthird, svfloat64_t vhalf, svfloat64_t vnegthree,
                          svfloat64_t ph, svfloat64_t pp, svfloat64_t &dph, svfloat64_t &dpp) {
  svbool_t gt2 = svcmpgt_f64(pg, ph, vphi2);
  svbool_t gt1 = svcmpgt_f64(pg, ph, vphi1);

  svfloat64_t base = svmla_f64_x(pg, vV0mB2phi1, svsub_f64_x(pg, ph, vphi2), vB3);
  svfloat64_t r2   = svmla_f64_x(pg, vV0mB2phi1phi2, ph, vB2);
  svfloat64_t r1   = svmla_f64_x(pg, vV0mB1phi1mB2phi2, ph, vB1);
  svfloat64_t vv = svsel_f64(gt2, r2, base);
  vv = svsel_f64(gt1, r1, vv);

  svfloat64_t vphi_ = svsel_f64(gt2, vB2, vB3);
  vphi_ = svsel_f64(gt1, vB1, vphi_);

  svfloat64_t Hsq = svmul_f64_x(pg, svmla_f64_x(pg, vv, svmul_f64_x(pg, pp, pp), vhalf), vthird);
  svfloat64_t H = svsqrt_f64_x(pg, Hsq);
  svfloat64_t invH = svdiv_f64_x(pg, svdup_f64(1.0), H);

  dph = svmul_f64_x(pg, pp, invH);
  dpp = svsub_f64_x(pg, svmul_f64_x(pg, vnegthree, pp), svmul_f64_x(pg, vphi_, invH));
}

inline int simd_width() { return (int)svcntd(); }

inline void simd_rk4_drift_kernel(const state_type* phievol, state_type* out, int n,
                                   int ndivLocal, double dNsubLocal) {
  const svbool_t pg = svptrue_b64();
  const svfloat64_t vphi1 = svdup_f64(phi1), vphi2 = svdup_f64(phi2);
  const svfloat64_t vB1 = svdup_f64(B1), vB2 = svdup_f64(B2), vB3 = svdup_f64(B3);
  const svfloat64_t vV0mB2phi1        = svdup_f64(V0 - B2*phi1);
  const svfloat64_t vV0mB2phi1phi2    = svdup_f64(V0 - B2*(phi1+phi2));
  const svfloat64_t vV0mB1phi1mB2phi2 = svdup_f64(V0 - B1*phi1 - B2*phi2);
  const svfloat64_t vthird = svdup_f64(1.0/3.0), vhalf = svdup_f64(0.5), vnegthree = svdup_f64(-3.0);
  const svfloat64_t vh = svdup_f64(dNsubLocal), vh2 = svdup_f64(0.5*dNsubLocal), vh6 = svdup_f64(dNsubLocal/6.0);
  const svfloat64_t vtwo = svdup_f64(2.0);

  const int VW = (int)svcntd();
  const int nVec = (n/VW)*VW;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < nVec; i += VW) {
    svfloat64x2_t pair = svld2_f64(pg, &phievol[i][0]);
    svfloat64_t phi0 = svget2_f64(pair, 0);
    svfloat64_t pi0  = svget2_f64(pair, 1);

    for (int dn = 0; dn < ndivLocal; dn++) {
      svfloat64_t k1p,k1i,k2p,k2i,k3p,k3i,k4p,k4i;
      simd_rhs_sve(pg,vphi1,vphi2,vB1,vB2,vB3,vV0mB2phi1,vV0mB2phi1phi2,vV0mB1phi1mB2phi2,vthird,vhalf,vnegthree,
                   phi0, pi0, k1p, k1i);
      simd_rhs_sve(pg,vphi1,vphi2,vB1,vB2,vB3,vV0mB2phi1,vV0mB2phi1phi2,vV0mB1phi1mB2phi2,vthird,vhalf,vnegthree,
                   svmla_f64_x(pg, phi0, vh2, k1p), svmla_f64_x(pg, pi0, vh2, k1i), k2p, k2i);
      simd_rhs_sve(pg,vphi1,vphi2,vB1,vB2,vB3,vV0mB2phi1,vV0mB2phi1phi2,vV0mB1phi1mB2phi2,vthird,vhalf,vnegthree,
                   svmla_f64_x(pg, phi0, vh2, k2p), svmla_f64_x(pg, pi0, vh2, k2i), k3p, k3i);
      simd_rhs_sve(pg,vphi1,vphi2,vB1,vB2,vB3,vV0mB2phi1,vV0mB2phi1phi2,vV0mB1phi1mB2phi2,vthird,vhalf,vnegthree,
                   svmla_f64_x(pg, phi0, vh,  k3p), svmla_f64_x(pg, pi0, vh,  k3i), k4p, k4i);

      svfloat64_t sump = svadd_f64_x(pg, svadd_f64_x(pg, k1p, k4p), svmul_f64_x(pg, vtwo, svadd_f64_x(pg, k2p, k3p)));
      svfloat64_t sumi = svadd_f64_x(pg, svadd_f64_x(pg, k1i, k4i), svmul_f64_x(pg, vtwo, svadd_f64_x(pg, k2i, k3i)));
      phi0 = svmla_f64_x(pg, phi0, vh6, sump);
      pi0  = svmla_f64_x(pg, pi0,  vh6, sumi);
    }

    svst2_f64(pg, &out[i][0], svcreate2_f64(phi0, pi0));
  }

  scalar_rk4_drift_tail(phievol, out, nVec, n, ndivLocal, dNsubLocal);
}

#else
// generic (x86, Mac etc.): blocks of points, inner loop over points for auto-vectorisation

inline int simd_width() { return 1; }

constexpr int RK4_BLOCK = 16;

// one RK4 stage per loop (simple loops vectorise also with old GCC);
// k1 of the next substep is computed in the update loop
inline void simd_rk4_drift_kernel(const state_type* phievol, state_type* out, int n,
                                   int ndivLocal, double dNsubLocal) {
  const int nBlock = n / RK4_BLOCK;
  const double h = dNsubLocal;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int c = 0; c < nBlock; c++) {
    constexpr int B = RK4_BLOCK;
    const int i0 = c*B;
    double ph[B], pp[B], k1p[B], k1i[B], k2p[B], k2i[B], k3p[B], k3i[B], k4p[B], k4i[B];
    for (int b = 0; b < B; b++) {
      ph[b] = phievol[i0+b][0]; pp[b] = phievol[i0+b][1];
      scalar_rk4_rhs(ph[b], pp[b], k1p[b], k1i[b]);
    }
    for (int dn = 0; dn < ndivLocal; dn++) {
#pragma omp simd
      for (int b = 0; b < B; b++) scalar_rk4_rhs(ph[b]+0.5*h*k1p[b], pp[b]+0.5*h*k1i[b], k2p[b], k2i[b]);
#pragma omp simd
      for (int b = 0; b < B; b++) scalar_rk4_rhs(ph[b]+0.5*h*k2p[b], pp[b]+0.5*h*k2i[b], k3p[b], k3i[b]);
#pragma omp simd
      for (int b = 0; b < B; b++) scalar_rk4_rhs(ph[b]+h*k3p[b], pp[b]+h*k3i[b], k4p[b], k4i[b]);
      if (dn+1 < ndivLocal) {
#pragma omp simd
        for (int b = 0; b < B; b++) {
          double p = ph[b] + h/6.0*(k1p[b]+2*k2p[b]+2*k3p[b]+k4p[b]);
          double q = pp[b] + h/6.0*(k1i[b]+2*k2i[b]+2*k3i[b]+k4i[b]);
          ph[b] = p; pp[b] = q;
          scalar_rk4_rhs(p, q, k1p[b], k1i[b]);
        }
      } else {
#pragma omp simd
        for (int b = 0; b < B; b++) {
          ph[b] += h/6.0*(k1p[b]+2*k2p[b]+2*k3p[b]+k4p[b]);
          pp[b] += h/6.0*(k1i[b]+2*k2i[b]+2*k3i[b]+k4i[b]);
        }
      }
    }
    for (int b = 0; b < B; b++) { out[i0+b][0] = ph[b]; out[i0+b][1] = pp[b]; }
  }
  scalar_rk4_drift_tail(phievol, out, nBlock*RK4_BLOCK, n, ndivLocal, dNsubLocal);
}

#endif

// slocal: the evolved points are gathered into a contiguous buffer
inline void simd_rk4_drift_batch(const std::array<state_type,NLnoiseAll>& phievol,
                                 std::array<state_type,NLnoiseAll>& out,
                                 int ndivLocal, double dNsubLocal) {
  if (!slocal) {
    simd_rk4_drift_kernel(phievol.data(), out.data(), NLnoiseAll, ndivLocal, dNsubLocal);
    return;
  }
  static std::vector<state_type> bufin, bufout;
  const int n = evolveIdx.size();
  bufin.resize(n); bufout.resize(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int s = 0; s < n; s++) bufin[s] = phievol[evolveIdx[s]];
  simd_rk4_drift_kernel(bufin.data(), bufout.data(), n, ndivLocal, dNsubLocal);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int s = 0; s < n; s++) out[evolveIdx[s]] = bufout[s];
}

#endif
