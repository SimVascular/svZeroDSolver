// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause

#include <cmath>
#include <limits>
#include <stdexcept>

#include "ActivationFunction.h"

namespace {
// Snap only floating-point roundoff at an integer cycle to phase zero.
// This convention is shared by both new activation functions.
double phase(double t, double period) {
  const double cycles = t / period, nearest = std::round(cycles);
  if (std::abs(cycles - nearest) <= 8 * std::numeric_limits<double>::epsilon() *
                                        std::max(1.0, std::abs(cycles)))
    return 0;
  double x = std::fmod(t, period);
  return x < 0 ? x + period : x;
}
}  // namespace
void GenBCFourierActivation::finalize() {
  const double ts = params_.at("Tsvs"), cutoff = params_.at("cutoff");
  const auto& re = params_vec_.at("real_coefficients");
  const auto& im = params_vec_.at("imag_coefficients");
  if (!std::isfinite(params_.at("pi")) || params_.at("pi") <= 0 ||
      !std::isfinite(cardiac_period_) || cardiac_period_ <= 0 ||
      !std::isfinite(ts) || ts <= 0 || !std::isfinite(cutoff) || cutoff <= 0 ||
      !std::isfinite(params_.at("phase_shift")) || re.empty() ||
      re.size() != im.size())
    throw std::runtime_error(
        "genbc_fourier requires positive period/Tsvs/cutoff and equal nonempty "
        "coefficient arrays");
  for (size_t k = 0; k < re.size(); ++k)
    if (!std::isfinite(re[k]) || !std::isfinite(im[k]))
      throw std::runtime_error("genbc_fourier coefficients must be finite");
}
double GenBCFourierActivation::compute(double t) {
  const double tau = phase(t - params_.at("phase_shift"), cardiac_period_);
  if (tau / params_.at("Tsvs") > params_.at("cutoff")) return 0;
  const double angle = 2 * params_.at("pi") * 0.3 * tau / params_.at("Tsvs");
  const auto& re = params_vec_.at("real_coefficients");
  const auto& im = params_vec_.at("imag_coefficients");
  double a = 0;
  for (size_t k = 0; k < re.size(); ++k)
    a += re[k] * std::cos(k * angle) - im[k] * std::sin(k * angle);
  return a;
}
void GenBCAtrialActivation::finalize() {
  const double ts = params_.at("Tsas"), t1 = params_.at("T1");
  if (!std::isfinite(params_.at("pi")) || params_.at("pi") <= 0 ||
      !std::isfinite(cardiac_period_) || cardiac_period_ <= 0 ||
      !std::isfinite(ts) || ts <= 0 || ts > cardiac_period_ ||
      !std::isfinite(t1) || t1 < 0 || t1 > ts)
    throw std::runtime_error(
        "genbc_atrial requires 0<=T1<=Tsas<=period, Tsas>0");
}
double GenBCAtrialActivation::compute(double t) {
  const double tau = phase(t, cardiac_period_), ts = params_.at("Tsas"),
               t1 = params_.at("T1");
  const double td = cardiac_period_ - ts;
  if (tau <= t1)
    return 0.5 * (1 - std::cos(2 * params_.at("pi") * (tau - t1 + ts) / ts));
  if (tau >= t1 + td)
    return 0.5 * (1 - std::cos(2 * params_.at("pi") * (tau - t1 - td) / ts));
  return 0;
}
