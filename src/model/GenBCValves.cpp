// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause

#include "GenBCValves.h"

#include <cmath>
#include <stdexcept>

#include "Model.h"

void GenBCAorticValve::setup_dofs(DOFHandler& h) {
  if (inlet_nodes.size() != 1 || outlet_nodes.size() != 1)
    throw std::runtime_error(
        "GenBCAorticValve requires one inlet and one outlet");
  Block::setup_dofs_(h, 2, {});
}
void GenBCAorticValve::update_constant(SparseSystem& s,
                                       std::vector<double>& p) {
  const double r = p[global_param_ids[0]], k = p[global_param_ids[1]];
  if (!std::isfinite(r) || !std::isfinite(k) || r < 0 || k < 0 || r + k <= 0)
    throw std::runtime_error(
        "GenBCAorticValve requires nonnegative finite Rmyo/Kao, at least one "
        "positive");
  s.F.coeffRef(global_eqn_ids[1], global_var_ids[1]) = 1;
  s.F.coeffRef(global_eqn_ids[1], global_var_ids[3]) = -1;
}
void GenBCAorticValve::update_solution(SparseSystem& s, std::vector<double>& p,
                                       const Eigen::VectorXd& y,
                                       const Eigen::VectorXd&) {
  const double r = p[global_param_ids[0]], k = p[global_param_ids[1]];
  const double dp = y[global_var_ids[0]] - y[global_var_ids[2]];
  // Stable positive root avoids cancellation and works for Rmyo=0 or Kao=0.
  const bool open = dp > 0;
  const double root = open ? std::sqrt(r * r + 4 * k * dp) : 1.;
  const double flow = open ? 2 * dp / (r + root) : 0.;
  const double slope = open ? 1 / root : 0.;
  s.F.coeffRef(global_eqn_ids[0], global_var_ids[1]) = 1;
  s.C(global_eqn_ids[0]) = -flow;
  s.dC_dy.coeffRef(global_eqn_ids[0], global_var_ids[0]) = -slope;
  s.dC_dy.coeffRef(global_eqn_ids[0], global_var_ids[2]) = slope;
}
void GenBCAVValve::setup_dofs(DOFHandler& h) {
  if (inlet_nodes.size() != 1 || outlet_nodes.size() != 1)
    throw std::runtime_error("GenBCAVValve requires one inlet and one outlet");
  Block::setup_dofs_(h, 2, {});
}
void GenBCAVValve::setup_model_dependent_params() {
  auto* vent = outlet_nodes[0]->outlet_eles.at(0);
  if (vent->block_type != BlockType::linear_elastance_chamber ||
      vent->outlet_nodes.size() != 1)
    throw std::runtime_error(
        "GenBCAVValve must feed a LinearElastanceChamber with one outlet");
  auto* ao = vent->outlet_nodes[0]->outlet_eles.at(0);
  if (ao->block_type != BlockType::genbc_aortic_valve)
    throw std::runtime_error(
        "GenBCAVValve requires GenBCAorticValve directly after the ventricle");
  aortic_flow_id_ = ao->global_var_ids[1];
  rmyo_param_id_ = ao->global_param_ids[0];
}
void GenBCAVValve::update_constant(SparseSystem& s, std::vector<double>& p) {
  const double l = p[global_param_ids[0]], k = p[global_param_ids[1]];
  if (!std::isfinite(l) || !std::isfinite(k) || l <= 0 || k < 0)
    throw std::runtime_error("GenBCAVValve requires finite Lav>0 and Kav>=0");
  s.F.coeffRef(global_eqn_ids[1], global_var_ids[1]) = 1;
  s.F.coeffRef(global_eqn_ids[1], global_var_ids[3]) = -1;
}
void GenBCAVValve::update_solution(SparseSystem& s, std::vector<double>& p,
                                   const Eigen::VectorXd& y,
                                   const Eigen::VectorXd&) {
  if (aortic_flow_id_ < 0)
    throw std::runtime_error("GenBCAVValve topology has not been finalized");
  const double q = y[global_var_ids[1]], pin = y[global_var_ids[0]],
               pout = y[global_var_ids[2]];
  const double l = p[global_param_ids[0]], k = p[global_param_ids[1]];
  const bool closed =
      q < 0 || (q == 0 && pin < pout - p[rmyo_param_id_] * y[aortic_flow_id_]);
  s.F.coeffRef(global_eqn_ids[0], global_var_ids[0]) = closed ? 0 : 1;
  s.F.coeffRef(global_eqn_ids[0], global_var_ids[2]) = closed ? 0 : -1;
  s.F.coeffRef(global_eqn_ids[0], global_var_ids[1]) = closed ? 1 : 0;
  s.E.coeffRef(global_eqn_ids[0], global_var_ids[1]) = closed ? 0 : -l;
  s.C(global_eqn_ids[0]) = closed ? 0 : -k * q * q;
  s.dC_dy.coeffRef(global_eqn_ids[0], global_var_ids[1]) =
      closed ? 0 : -2 * k * q;
}
