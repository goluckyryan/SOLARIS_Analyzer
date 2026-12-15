#ifndef TRACE_FIT_H
#define TRACE_FIT_H

/// Trace fit for SolBuilder --trace fit (greatPlan Phase 3), GSL nonlinear least squares.
///
/// Model = GeneralSort.h's fitFunc, x in samples:
///   x <  t0 : base + slope (x - t0)
///   x >= t0 : base + A (1 - exp(-(x - t0)/rise)) exp(-(x - t0)/decay)
///
/// Unlike GeneralSort (fixed t0 in 85..125, rise 10, decay 100), the start values come from the trace:
/// baseline = mean of the first samples, A and the polarity from the largest excursion, t0 and rise
/// from its 10 % and 90 % crossings, decay from the tail. The bounds are built into the parameters
/// (t0 inside the trace, rise and decay > 0), so the unbounded GSL solver cannot leave them.
/// chi2 is per degree of freedom with unit weights: the residual variance in ADC^2.
/// Thread-safe: one workspace per call, and SolBuilder turns GSL's abort-on-error handler off.

#include <cmath>
#include <cstdint>
#include <algorithm>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_multifit_nlinear.h>

namespace tracefit {

const int kNPar = 6;      /// A, t0, rise, base, decay, slope
const int kMinLen = 16;   /// shorter traces are not fitted

struct Result {
  double A = NAN, t0 = NAN, rise = NAN, base = NAN, decay = NAN, slope = NAN, chi2 = NAN;
  bool fitted = false;      /// a fit ran and gave finite numbers
  bool converged = false;   /// ... and GSL reported convergence
};

inline double Model(double x, const double p[kNPar]){
  const double dt = x - p[1];
  if( dt < 0 ) return p[3] + p[5] * dt;
  return p[3] + p[0] * (1 - std::exp(-dt / p[2])) * std::exp(-dt / p[4]);
}

struct Data {
  const int32_t * y;
  int n;
  double tlo, thi;
};

/// solver variables -> physical parameters (t0 logistic in [tlo, thi], rise and decay exp)
inline void Unpack(const gsl_vector * x, const Data & d, double p[kNPar]){
  p[0] = gsl_vector_get(x, 0);
  p[1] = d.tlo + (d.thi - d.tlo) / (1 + std::exp(-gsl_vector_get(x, 1)));
  p[2] = std::exp(std::min(std::max(gsl_vector_get(x, 2), -10.0), 15.0));
  p[3] = gsl_vector_get(x, 3);
  p[4] = std::exp(std::min(std::max(gsl_vector_get(x, 4), -10.0), 25.0));
  p[5] = gsl_vector_get(x, 5);
}

inline int Residual(const gsl_vector * x, void * data, gsl_vector * f){
  const Data & d = *(const Data *) data;
  double p[kNPar];
  Unpack(x, d, p);
  for( int i = 0; i < d.n; i++ ) gsl_vector_set(f, i, Model(i, p) - d.y[i]);
  return GSL_SUCCESS;
}

/// Start values from the trace itself.
inline void Guess(const int32_t * y, int n, double p[kNPar]){
  const int nb = std::max(4, std::min(n / 10, 32));
  double base = 0;
  for( int i = 0; i < nb; i++ ) base += y[i];
  base /= nb;

  int iMax = 0;
  double dMax = 0;
  for( int i = 0; i < n; i++ ){
    double dev = y[i] - base;
    if( std::fabs(dev) > std::fabs(dMax) ){ dMax = dev; iMax = i; }
  }
  const double A = dMax;

  /// walking back from the peak: last sample below 90 % and below 10 % of A
  int i90 = iMax, i10 = iMax;
  while( i90 > 0 && (y[i90] - base) / A >= 0.9 ) i90--;
  i10 = i90;
  while( i10 > 0 && (y[i10] - base) / A >= 0.1 ) i10--;

  double rise = std::max(0.5, (i90 - i10) / 2.2);
  double t0 = std::max(0.0, i10 - 0.1 * rise);

  double decay = 10.0 * n;
  const double tail = (y[n-1] - base) / A;
  const int dt = n - 1 - iMax;
  if( tail > 0.05 && tail < 0.95 && dt > 0 ) decay = dt / -std::log(tail);
  decay = std::max(decay, 3 * rise);

  p[0] = A; p[1] = t0; p[2] = rise; p[3] = base; p[4] = decay; p[5] = 0;
}

inline Result Fit(const int32_t * y, int n, int maxIter = 200){
  Result r;
  if( n < kMinLen ) return r;

  double p0[kNPar];
  Guess(y, n, p0);
  if( p0[0] == 0 ) return r;           /// a flat trace

  Data d{y, n, 0.0, (double) (n - 1)};
  const double span = d.thi - d.tlo;
  const double t0 = std::min(std::max(p0[1], d.tlo + 1e-3 * span), d.thi - 1e-3 * span);
  double x0[kNPar] = { p0[0], std::log((t0 - d.tlo) / (d.thi - t0)), std::log(p0[2]), p0[3], std::log(p0[4]), p0[5] };

  gsl_multifit_nlinear_parameters fp = gsl_multifit_nlinear_default_parameters();
  gsl_multifit_nlinear_workspace * w = gsl_multifit_nlinear_alloc(gsl_multifit_nlinear_trust, &fp, n, kNPar);
  if( w == nullptr ) return r;

  gsl_multifit_nlinear_fdf fdf;
  fdf.f = Residual;
  fdf.df = nullptr;      /// finite differences
  fdf.fvv = nullptr;
  fdf.n = n;
  fdf.p = kNPar;
  fdf.params = &d;

  gsl_vector_view xv = gsl_vector_view_array(x0, kNPar);
  int info = 0;
  int status = gsl_multifit_nlinear_init(&xv.vector, &fdf, w);
  if( status == GSL_SUCCESS ) status = gsl_multifit_nlinear_driver(maxIter, 1e-8, 1e-8, 0.0, nullptr, nullptr, &info, w);

  double p[kNPar];
  Unpack(w->x, d, p);
  double chisq = 0;
  gsl_blas_ddot(w->f, w->f, &chisq);
  gsl_multifit_nlinear_free(w);

  bool finite = true;
  for( double v : p ) finite &= std::isfinite(v);
  if( !finite || !std::isfinite(chisq) ) return r;

  r.A = p[0]; r.t0 = p[1]; r.rise = p[2]; r.base = p[3]; r.decay = p[4]; r.slope = p[5];
  r.chi2 = chisq / (n - kNPar);
  r.fitted = true;
  r.converged = (status == GSL_SUCCESS);
  return r;
}

}  // namespace tracefit

#endif
