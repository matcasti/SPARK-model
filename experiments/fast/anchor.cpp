// EXPERIMENTAL (README.md). Power of a Morlet wavelet at a few scales, averaged over time inside the cone of influence.
// Same method as biwavelet::wt(); only the scales asked for are computed, and their time courses are not kept.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <unsupported/Eigen/FFT>
#include <complex>
#include <vector>

//' @param x       evenly sampled series, mean 0
//' @param h       sampling interval (s)
//' @param scales  wavelet scales (s)
// [[Rcpp::export]]
Rcpp::NumericVector wavelet_power(Rcpp::NumericVector x, double h, Rcpp::NumericVector scales) {
  typedef std::complex<double> cd;
  const double k0 = 6, period = 4 * M_PI / (k0 + std::sqrt(2 + k0 * k0));    // period of a wave whose scale is 1
  const int n = x.size(); int N = 1; while (N < n) N *= 2;
  std::vector<cd> signal(N), spectrum(N), product(N), course(N);
  for (int i = 0; i < n; ++i) signal[i] = x[i];
  Eigen::FFT<double> fft; fft.fwd(spectrum, signal);

  const double step = 2 * M_PI / (N * h), cone = period / std::sqrt(2.0) * h;
  Rcpp::NumericVector power(scales.size());
  for (int j = 0; j < scales.size(); ++j) {
    const double a = scales[j];
    for (int k = 0; k < N; ++k) {
      const double d = a * step * k - k0;
      product[k] = (k > 0 && k <= N / 2 && std::abs(d) < 9) ? spectrum[k] * std::exp(-d * d / 2) : cd(0, 0);
    }
    fft.inv(course, product);
    double sum = 0; int inside = 0;
    for (int i = 0; i < n; ++i) if (period * a <= cone * std::min(i, n - 1 - i)) { sum += std::norm(course[i]); ++inside; }
    power[j] = a * sum / inside;
  }
  return power;
}
