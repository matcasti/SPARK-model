// EXPERIMENTAL (README.md). One filter for every candidate model, so that all of them are scored in exactly the same way.
//
// State [x_p, x_s, z1, z2, I]: the two OU drives of M3, an optional damped respiratory oscillator in the vagal pathway, and the net phase
// accumulated since the last beat. The model may switch between G modes. Mode j has
//   amp(j)      a factor on the variance of the fast noise (x_p and the oscillator);
//   target(j,)  the values towards which x_p and x_s are pulled.
// The modes follow a Markov chain whose transition matrix may depend on the beat. With G = 1, amp = 1 and target = 0 this is M3.
// Interacting-multiple-model (IMM) recursion: exact for G = 1, moment-matched otherwise.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <complex>
#include <vector>
using namespace Rcpp;
typedef Eigen::Matrix<double, 5, 5> M5;
typedef Eigen::Matrix<double, 5, 1> V5;

// ---- Exact moments over one beat of length h (state and integral), for variance V -------------------------------
struct Drive { double decay, phi, q_state, q_cross, q_integral; };

static Drive drive_moments(double k, double h, double V) {
  const double x = k * h, s2 = 2.0 * k * V;
  Drive d; d.decay = std::exp(-x);
  if (x < 1e-3) {
    d.phi        = h - k * h * h / 2.0 + k * k * h * h * h / 6.0;
    d.q_state    = s2 * (h - k * h * h + 2.0 * k * k * h * h * h / 3.0);
    d.q_cross    = s2 * (h * h / 2.0 - k * h * h * h / 2.0 + 7.0 * k * k * std::pow(h, 4) / 24.0);
    d.q_integral = s2 * (h * h * h / 3.0 - k * std::pow(h, 4) / 4.0 + 7.0 * k * k * std::pow(h, 5) / 60.0);
  } else {
    const double e1 = std::exp(-x), e2 = std::exp(-2.0 * x);
    d.phi        = (1.0 - e1) / k;
    d.q_state    = s2 * (1.0 - e2) / (2.0 * k);
    d.q_cross    = s2 * (1.0 - 2.0 * e1 + e2) / (2.0 * k * k);
    d.q_integral = s2 * (2.0 * x - 3.0 + 4.0 * e1 - e2) / (2.0 * k * k * k);
  }
  return d;
}

static void add_oscillator(M5& F, M5& Q, double alpha, double omega, double h, double V) {
  typedef std::complex<double> cd;
  const cd lambda(-alpha, omega), g = (std::exp(lambda * h) - 1.0) / lambda;
  const double decay = std::exp(-alpha * h), c = std::cos(omega * h), s = std::sin(omega * h);
  const double base = (1.0 - std::exp(-2.0 * alpha * h)) / (2.0 * alpha), s2 = 4.0 * alpha * V;
  const cd cross = s2 / std::conj(lambda) * (base - g);
  F(2, 2) = F(3, 3) = decay * c; F(2, 3) = -decay * s; F(3, 2) = decay * s;
  F(4, 2) = -g.real(); F(4, 3) = g.imag();
  Q(2, 2) += s2 * base / 2; Q(3, 3) += s2 * base / 2;
  Q(2, 4) -= cross.real() / 2; Q(4, 2) = Q(2, 4);
  Q(3, 4) -= cross.imag() / 2; Q(4, 3) = Q(3, 4);
  Q(4, 4) += s2 / std::norm(lambda) * (base - 2.0 * g.real() + h) / 2;
}

//' @param rr, gate, scale  RR (s), artifact multiplier and process-noise factors of each beat (columns: vagal drive and oscillator, sympathetic drive)
//' @param par              kp, ks, lp, lR, sig2, nu0, and the oscillator's alpha, omega, lo (lo = 0: none)
//' @param amp, target      the modes
//' @param transition       G x G x U array of transition matrices; `which` (from 1) picks the one of each beat
// [[Rcpp::export]]
List modes_filter(NumericVector rr, NumericVector gate, NumericMatrix scale, NumericVector par, NumericVector amp, NumericMatrix target,
                  NumericVector transition, IntegerVector which, NumericVector initial, double lik_gate_max, bool full) {
  const int N = rr.size(), G = amp.size();
  const double kp = par[0], ks = par[1], sig2 = par[4], nu0 = par[5], Vp = par[2] * sig2, Vs = sig2, lR = par[3] * sig2;
  const double alpha = par[6], omega = par[7], Vo = par[8] * sig2;
  const bool oscillator = par[8] > 0;

  std::vector<V5> m(G, V5::Zero()), m0(G); std::vector<M5> P(G, M5::Zero()), P0(G);
  std::vector<double> prob(initial.begin(), initial.end()), prior(G), loglik(G), pred(G), var_pred(G);
  for (int j = 0; j < G; ++j) { P[j](0, 0) = amp[j] * Vp; P[j](1, 1) = Vs; P[j](2, 2) = P[j](3, 3) = amp[j] * Vo; }

  double LL = 0;
  NumericVector logdens(N), pit(N), error(N), x_p(N), x_s(N), v_p(N), v_s(N);
  for (int k = 0; k < N; ++k) {
    const double h = rr[k], y = 1.0 - nu0 * h, noise = std::min(lR * gate[k], 1e12) * h;
    const double* T = &transition[(size_t)(which[k] - 1) * G * G];   // column-major: T[i + G j] = P(i -> j)

    // Mixing: prior probability, mean and covariance of each mode
    if (G == 1) { prior[0] = 1; m0[0] = m[0]; P0[0] = P[0]; }
    else for (int j = 0; j < G; ++j) {
      prior[j] = 0; for (int i = 0; i < G; ++i) prior[j] += T[i + G * j] * prob[i];
      m0[j].setZero(); P0[j].setZero();
      double kept = 0;
      for (int i = 0; i < G; ++i) { const double w = T[i + G * j] * prob[i]; if (w > 1e-6 * prior[j]) { m0[j] += w * m[i]; kept += w; } }
      if (kept <= 0) { m0[j] = m[j]; P0[j] = P[j]; continue; }
      m0[j] /= kept;
      for (int i = 0; i < G; ++i) { const double w = T[i + G * j] * prob[i]; if (w > 1e-6 * prior[j]) { const V5 d = m[i] - m0[j]; P0[j].noalias() += (w / kept) * (P[i] + d * d.transpose()); } }
    }

    // Moments of the beat: slow part and fast part of the noise
    const Drive p = drive_moments(kp, h, Vp * scale(k, 0)), s = drive_moments(ks, h, Vs * scale(k, 1));
    M5 F = M5::Zero(), Q_fast = M5::Zero(), Q_slow = M5::Zero();
    F(0, 0) = p.decay; F(4, 0) = -p.phi; F(1, 1) = s.decay; F(4, 1) = s.phi;
    Q_fast(0, 0) = p.q_state; Q_fast(0, 4) = Q_fast(4, 0) = -p.q_cross; Q_fast(4, 4) = p.q_integral;
    Q_slow(1, 1) = s.q_state; Q_slow(1, 4) = Q_slow(4, 1) = s.q_cross;  Q_slow(4, 4) = s.q_integral;
    if (oscillator) add_oscillator(F, Q_fast, alpha, omega, h, Vo * scale(k, 0));

    // Prediction and update of each mode
    double rate = 0, best = R_NegInf, below = 0, mean = 0, square = 0;
    for (int j = 0; j < G; ++j) {
      V5 a = F * m0[j];
      a(0) += (1.0 - p.decay) * target(j, 0); a(1) += (1.0 - s.decay) * target(j, 1);
      a(4) += (h - s.phi) * target(j, 1) - (h - p.phi) * target(j, 0);
      const M5 A = F * P0[j] * F.transpose() + amp[j] * Q_fast + Q_slow;
      const double S = std::max(A(4, 4) + noise, 1e-300), v = y - a(4);
      const V5 gain = A.col(4) / S;
      m[j] = a + gain * v; P[j] = A - gain * gain.transpose() * S;
      loglik[j] = std::log(std::max(prior[j], 1e-300)) - 0.5 * (std::log(2.0 * M_PI * S) + v * v / S);
      best = std::max(best, loglik[j]);
      rate += prior[j] * (nu0 - a(0) - a(2) + a(1));
      mean += prior[j] * a(4); square += prior[j] * (S + a(4) * a(4));
      below += prior[j] * R::pnorm(v / std::sqrt(A(4, 4) + lR * h), 0, 1, 1, 0);
    }
    double sum = 0; for (int j = 0; j < G; ++j) sum += std::exp(loglik[j] - best);
    const double beat = best + std::log(sum);
    for (int j = 0; j < G; ++j) prob[j] = std::exp(loglik[j] - beat);
    if (gate[k] < lik_gate_max) LL += beat;
    if (!full) continue;

    // Density of the RR interval itself: the phase density times the predicted rate at the end of the beat
    logdens[k] = beat + std::log(std::max(rate, 0.05)); pit[k] = 1.0 - below;
    error[k] = (y - mean) / std::sqrt(square - mean * mean);
    double mp = 0, ms = 0, mp2 = 0, ms2 = 0;
    for (int j = 0; j < G; ++j) {
      const double xv = m[j](0) + m[j](2), xs = m[j](1);
      mp += prob[j] * xv; mp2 += prob[j] * (xv * xv + P[j](0, 0) + P[j](2, 2) + 2.0 * P[j](0, 2));
      ms += prob[j] * xs; ms2 += prob[j] * (xs * xs + P[j](1, 1));
    }
    x_p[k] = mp; x_s[k] = ms; v_p[k] = std::max(mp2 - mp * mp, 0.0); v_s[k] = std::max(ms2 - ms * ms, 0.0);
  }
  if (!full) return List::create(_["LL"] = LL);
  return List::create(_["LL"] = LL, _["logdens"] = logdens, _["pit"] = pit, _["error"] = error, _["x_p"] = x_p, _["x_s"] = x_s, _["v_p"] = v_p, _["v_s"] = v_s);
}
