// ==============================================================================
// experiments/optimizers/filter_ad.cpp -- EXPERIMENTAL (not used by the pipeline).
//
// The likelihood of engine/fast_filter.cpp, written differently in two ways:
//
//   1. Two states instead of four. The phase states are reset at every beat, so between beats only
//      (x_p, x_s) carry information. The recursion below keeps that 2 x 2 covariance and is
//      algebraically the same filter.
//   2. Exact derivatives. The code is a template over the number type: with `double` it returns the
//      likelihood, with `Dual` (forward-mode automatic differentiation) also its gradient.
//
// It also accepts blocks of `m` beats: the phase then advances by m between observations. m = 1 is
// production. With m > 1 the m possible offsets are averaged (used by experiments/robust_fit).
// ==============================================================================
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

// ---- Dual numbers: a value and its derivatives with respect to three coordinates ---------------------------
struct Dual {
  double v, d[3];
  Dual(double x = 0) : v(x) { d[0] = d[1] = d[2] = 0; }
};

static inline Dual chain(double value, double slope, const Dual& a) {
  Dual r(value);
  for (int i = 0; i < 3; ++i) r.d[i] = slope * a.d[i];
  return r;
}

static inline Dual operator+(const Dual& a, const Dual& b) {
  Dual r(a.v + b.v);
  for (int i = 0; i < 3; ++i) r.d[i] = a.d[i] + b.d[i];
  return r;
}

static inline Dual operator-(const Dual& a, const Dual& b) {
  Dual r(a.v - b.v);
  for (int i = 0; i < 3; ++i) r.d[i] = a.d[i] - b.d[i];
  return r;
}

static inline Dual operator*(const Dual& a, const Dual& b) {
  Dual r(a.v * b.v);
  for (int i = 0; i < 3; ++i) r.d[i] = a.d[i] * b.v + a.v * b.d[i];
  return r;
}

static inline Dual operator/(const Dual& a, const Dual& b) {
  Dual r(a.v / b.v);
  for (int i = 0; i < 3; ++i) r.d[i] = (a.d[i] - r.v * b.d[i]) / b.v;
  return r;
}

static inline Dual exp_(const Dual& a) { const double e = std::exp(a.v); return chain(e, e, a); }
static inline Dual log_(const Dual& a) { return chain(std::log(a.v), 1.0 / a.v, a); }
static inline double exp_(double a) { return std::exp(a); }
static inline double log_(double a) { return std::log(a); }

static inline double value(double a) { return a; }
static inline double value(const Dual& a) { return a.v; }
static inline double slope(double, int) { return NA_REAL; }
static inline double slope(const Dual& a, int i) { return a.d[i]; }

// ---- Exact OU integrals over one interval (same formulas and Taylor branch as the engine) --------------------
template <class T> struct OU { T a, phi, q11, q13, q33; };

template <class T> static inline OU<T> ou(const T& k, double dt, const T& V) {
  OU<T> b;
  const T x = k * T(dt);
  b.a = exp_(T(0) - x);
  if (value(x) < 1e-3) {
    const T s2 = T(2) * k * V;
    b.phi = T(dt) - k * T(dt * dt / 2) + k * k * T(dt * dt * dt / 6);
    b.q11 = s2 * (T(dt) - k * T(dt * dt) + k * k * T(2 * std::pow(dt, 3) / 3));
    b.q13 = s2 * (T(dt * dt / 2) - k * T(std::pow(dt, 3) / 2) + k * k * T(7 * std::pow(dt, 4) / 24));
    b.q33 = s2 * (T(std::pow(dt, 3) / 3) - k * T(std::pow(dt, 4) / 4) + k * k * T(7 * std::pow(dt, 5) / 60));
  } else {
    const T gone = T(1) - b.a;
    b.phi = gone / k;
    b.q11 = V * (T(1) - b.a * b.a);
    b.q13 = V * gone * b.phi;
    b.q33 = V * (T(2) * x - T(3) + T(4) * b.a - b.a * b.a) / (k * k);
  }
  return b;
}

// ---- The filter over one series of intervals ---------------------------------------------------------------
// v0 and vv: innovation = v0 - nu0 * vv (the baseline rate nu0 is estimated afterwards); S: its variance / sig2.
template <class T> struct Innovations { std::vector<T> S, v0, vv; };

template <class T>
static Innovations<T> run_filter(const std::vector<double>& dt, const std::vector<double>& gate, double beats,
                                 const T& kp, const T& ks, const T& lp, const T& lR) {
  const int n = dt.size();
  Innovations<T> out;
  out.S.resize(n); out.v0.resize(n); out.vv.resize(n);

  T pp = lp, ps = T(0), ss = T(1);                                // covariance of (x_p, x_s)
  T p0 = T(0), s0 = T(0), pv = T(0), sv = T(0);                   // states without nu0, and their loading on nu0

  for (int k = 0; k < n; ++k) {
    const OU<T> P = ou(kp, dt[k], lp), Z = ou(ks, dt[k], T(1));
    const double noise_time = std::min(gate[k], 1e12) * dt[k];

    // Covariance of the observed phase, y = -integral(x_p) + integral(x_s), with the states at the next beat
    const T cp = T(0) - P.a * (P.phi * pp - Z.phi * ps) - P.q13;
    const T cs = Z.a * (Z.phi * ss - P.phi * ps) + Z.q13;
    const T S  = P.phi * P.phi * pp + Z.phi * Z.phi * ss - T(2) * P.phi * Z.phi * ps + P.q33 + Z.q33 + lR * T(noise_time);
    const T gp = cp / S, gs = cs / S;

    const T v0 = T(beats) + P.phi * p0 - Z.phi * s0;
    const T vv = T(dt[k]) + P.phi * pv - Z.phi * sv;

    p0 = P.a * p0 + gp * v0;  s0 = Z.a * s0 + gs * v0;
    pv = P.a * pv + gp * vv;  sv = Z.a * sv + gs * vv;

    pp = P.a * P.a * pp + P.q11 - gp * cp;
    ps = P.a * Z.a * ps - gp * cs;
    ss = Z.a * Z.a * ss + Z.q11 - gs * cs;

    out.S[k] = S; out.v0[k] = v0; out.vv[k] = vv;
  }
  return out;
}

// ---- Blocks of m beats starting at beat `offset` -------------------------------------------------------------
struct Blocks { std::vector<double> dt, gate, weight; std::vector<int> last; };

static Blocks make_blocks(const NumericVector& dy, const NumericVector& gate, const NumericVector& weight, int m, int offset) {
  Blocks b;
  for (int start = offset; start + m <= dy.size(); start += m) {
    double dt = 0, noise = 0, w = 0; bool usable = true;
    for (int j = start; j < start + m; ++j) {
      dt += dy[j]; noise += gate[j] * dy[j]; w += weight[j] / m;
      if (weight[j] <= 0) usable = false;                          // a block holding an artifact is left out of the likelihood
    }
    b.dt.push_back(dt); b.gate.push_back(noise / dt); b.weight.push_back(usable ? w : 0.0); b.last.push_back(start + m - 1);
  }
  return b;
}

template <class T>
static List likelihood(const NumericVector& dy, const NumericVector& gate, const NumericVector& weight, int m,
                       const T& kp, const T& ks, const T& lp, const T& lR, bool by_beat) {
  std::vector<Blocks> blocks(m);
  std::vector<Innovations<T> > runs(m);
  T num = T(0), den = T(0);

  for (int o = 0; o < m; ++o) {
    blocks[o] = make_blocks(dy, gate, weight, m, o);
    runs[o] = run_filter(blocks[o].dt, blocks[o].gate, double(m), kp, ks, lp, lR);
    for (size_t k = 0; k < blocks[o].dt.size(); ++k) {             // as in production, artifacts enter nu0 with their inflated variance
      const double w = blocks[o].weight[k] > 0 ? blocks[o].weight[k] : 1.0;
      const T u = T(w) * runs[o].vv[k] / runs[o].S[k];
      num = num + u * runs[o].v0[k];
      den = den + u * runs[o].vv[k];
    }
  }
  const T nu0 = num / den;

  T squares = T(0), logs = T(0); double n = 0;
  for (int o = 0; o < m; ++o) for (size_t k = 0; k < blocks[o].dt.size(); ++k) {
    const double w = blocks[o].weight[k];
    if (w <= 0) continue;
    const T v = runs[o].v0[k] - nu0 * runs[o].vv[k];
    squares = squares + T(w) * v * v / runs[o].S[k];
    logs = logs + T(w) * log_(runs[o].S[k]);
    n += w;
  }
  const T sig2 = squares / T(n);
  const T LL = (T(-0.5) * logs - T(0.5 * n) * log_(sig2)) / T(m);   // m offsets of the same data count once

  NumericVector gLL(3), gnu(3), gsig(3);
  for (int i = 0; i < 3; ++i) { gLL[i] = slope(LL, i); gnu[i] = slope(nu0, i); gsig[i] = slope(sig2, i); }
  List out = List::create(_["LL_star"] = value(LL), _["nu0"] = value(nu0), _["sig2"] = value(sig2), _["n"] = n / m,
                          _["d_LL"] = gLL, _["d_nu0"] = gnu, _["d_sig2"] = gsig);

  if (by_beat) {                                                    // contribution of each beat to the score, nu0 and sig2 profiled
    NumericMatrix scores(dy.size(), 3);
    for (int o = 0; o < m; ++o) for (size_t k = 0; k < blocks[o].dt.size(); ++k) {
      const double w = blocks[o].weight[k];
      if (w <= 0) continue;
      const T v = runs[o].v0[k] - nu0 * runs[o].vv[k];
      const T l = T(-0.5 * w / m) * (log_(runs[o].S[k]) + log_(sig2) + v * v / (runs[o].S[k] * sig2));
      for (int i = 0; i < 3; ++i) scores(blocks[o].last[k], i) += slope(l, i);
    }
    out["scores"] = scores;
  }
  return out;
}

//' Profile log-likelihood. `gate`: artifact multiplier of each beat; `weight`: its weight in the likelihood (0 = left out).
// [[Rcpp::export]]
List loglik_cpp(NumericVector dy, NumericVector gate, NumericVector weight, int m, double kp, double ks, double lp, double lR) {
  return likelihood<double>(dy, gate, weight, m, kp, ks, lp, lR, false);
}

//' The same with exact derivatives. `seeds`: 3 x 3 matrix, d(kp, ks, lR) / d(coordinates), one parameter per row.
// [[Rcpp::export]]
List loglik_grad_cpp(NumericVector dy, NumericVector gate, NumericVector weight, int m, double kp, double ks, double lp, double lR,
                     NumericMatrix seeds, bool by_beat = false) {
  Dual p(kp), s(ks), r(lR);
  for (int i = 0; i < 3; ++i) { p.d[i] = seeds(0, i); s.d[i] = seeds(1, i); r.d[i] = seeds(2, i); }
  return likelihood<Dual>(dy, gate, weight, m, p, s, Dual(lp), r, by_beat);
}

//' Innovation parts of the series of m-beat blocks starting at `offset`: innovation = v0 - nu0 * vv, variance = sig2 * S.
// [[Rcpp::export]]
List innovations_cpp(NumericVector dy, NumericVector gate, NumericVector weight, int m, int offset, double kp, double ks, double lp, double lR) {
  const Blocks b = make_blocks(dy, gate, weight, m, offset);
  const Innovations<double> r = run_filter<double>(b.dt, b.gate, double(m), kp, ks, lp, lR);
  return List::create(_["S"] = r.S, _["v0"] = r.v0, _["vv"] = r.vv, _["weight"] = b.weight, _["last"] = b.last);
}
