// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause
#include "ValveDiode.h"

#include "Model.h"

double ValveDiode::get_beta(const std::vector<double>& parameters) const {
  double r_fwd = parameters[global_param_ids[ParamId::R_FORWARD]];
  double r_rev = parameters[global_param_ids[ParamId::R_REVERSE]];
  // R_reverse defaults to infinity, an ideal closed valve. IEEE-754 gives
  // finite/infinity as exactly +0, so that valve does not leak at all
  return r_fwd / r_rev;
}

void ValveDiode::setup_model_dependent_params() {
  double r_fwd =
      model->get_parameter_value(global_param_ids[ParamId::R_FORWARD]);
  double r_rev =
      model->get_parameter_value(global_param_ids[ParamId::R_REVERSE]);
  double eps = model->get_parameter_value(global_param_ids[ParamId::EPS]);
  if (r_fwd <= 0.0) {
    throw std::runtime_error("ValveDiode '" + get_name() +
                             "': R_forward must be positive, got " +
                             std::to_string(r_fwd) + ".");
  }
  // R_reverse defaults to infinity, so this also rejects a negative or zero
  // one instead of silently turning it into a valve that does not leak
  if (r_rev <= r_fwd) {
    throw std::runtime_error(
        "ValveDiode '" + get_name() +
        "': R_reverse must exceed R_forward, got R_reverse = " +
        std::to_string(r_rev) + " and R_forward = " + std::to_string(r_fwd) +
        ". Leave R_reverse out for a valve that does not leak.");
  }
  if (eps < 0.0) {
    throw std::runtime_error("ValveDiode '" + get_name() +
                             "': eps must not be negative, got " +
                             std::to_string(eps) + ".");
  }
}

void ValveDiode::setup_dofs(DOFHandler& dofhandler) {
  // 2 eqns, one for pressure and one for flow. The valve status feeds back
  // into nothing, so it is a post-processing variable rather than an unknown
  Block::setup_dofs_(dofhandler, 2, {}, {"valve_status"});
}

void ValveDiode::update_constant(SparseSystem& system,
                                 std::vector<double>& parameters) {
  double r_fwd = parameters[global_param_ids[ParamId::R_FORWARD]];
  double beta = get_beta(parameters);

  // Eqn 0: R_forward*q_in - 0.5*(1+beta)*dp - 0.5*(1-beta)*sqrt(dp^2 + 4 eps^2)
  system.F.coeffRef(global_eqn_ids[0], global_var_ids[0]) = -0.5 * (1.0 + beta);
  system.F.coeffRef(global_eqn_ids[0], global_var_ids[2]) = 0.5 * (1.0 + beta);
  system.F.coeffRef(global_eqn_ids[0], global_var_ids[1]) = r_fwd;

  // Eqn 1: q_in - q_out = 0
  system.F.coeffRef(global_eqn_ids[1], global_var_ids[1]) = 1.0;
  system.F.coeffRef(global_eqn_ids[1], global_var_ids[3]) = -1.0;
}

void ValveDiode::update_outputs(
    Eigen::Matrix<double, Eigen::Dynamic, 1>& y,
    const Eigen::Matrix<double, Eigen::Dynamic, 1>& ydot) {
  double dp = y[global_var_ids[0]] - y[global_var_ids[2]];
  double eps = model->get_parameter_value(global_param_ids[ParamId::EPS]);
  double root = sqrt(dp * dp + 4.0 * eps * eps);
  y[global_var_ids[4]] = root > 0.0 ? 0.5 * (1.0 - dp / root) : 1.0;
}

void ValveDiode::update_solution(
    SparseSystem& system, std::vector<double>& parameters,
    const Eigen::Matrix<double, Eigen::Dynamic, 1>& y,
    const Eigen::Matrix<double, Eigen::Dynamic, 1>& dy) {
  // Get states
  double p_in = y[global_var_ids[0]];
  double p_out = y[global_var_ids[2]];
  double dp = p_in - p_out;

  // Get parameters
  double eps = parameters[global_param_ids[ParamId::EPS]];
  double beta = get_beta(parameters);

  double root = sqrt(dp * dp + 4.0 * eps * eps);
  // Slope of the smoothed maximum, in [0, 1]. At eps = dp = 0 this picks the
  // closed branch of the subdifferential
  double s = root > 0.0 ? 0.5 * (1.0 + dp / root) : 0.0;

  // Nonlinear term
  system.C(global_eqn_ids[0]) = -0.5 * (1.0 - beta) * root;

  // Derivative of the non-linear term, d(0.5*root)/d(dp) = s - 0.5
  double droot = (1.0 - beta) * (s - 0.5);
  system.dC_dy.coeffRef(global_eqn_ids[0], global_var_ids[0]) = -droot;
  system.dC_dy.coeffRef(global_eqn_ids[0], global_var_ids[2]) = droot;
}
