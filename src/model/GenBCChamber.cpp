// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause

#include "GenBCChamber.h"

#include <cmath>
#include <stdexcept>

#include "Model.h"

void GenBCChamber::setup_dofs(DOFHandler& h) {
  if (inlet_nodes.size() != 1 || outlet_nodes.size() != 1)
    throw std::runtime_error("GenBCChamber requires one inlet and one outlet");
  Block::setup_dofs_(h, 3, {"Vc"});
}
void GenBCChamber::update_constant(SparseSystem& s, std::vector<double>& p) {
  const double cc = p[global_param_ids[1]], c = p[global_param_ids[2]],
               d = p[global_param_ids[3]];
  if (!std::isfinite(p[global_param_ids[0]]) || !std::isfinite(cc) || cc <= 0 ||
      !std::isfinite(c) || c < 0 || !std::isfinite(d) || d < 0)
    throw std::runtime_error(
        "GenBCChamber requires finite V0, CC>0, c>=0, d>=0");
  s.F.coeffRef(global_eqn_ids[0], global_var_ids[0]) = 1;
  s.F.coeffRef(global_eqn_ids[1], global_var_ids[0]) = 1;
  s.F.coeffRef(global_eqn_ids[1], global_var_ids[2]) = -1;
  s.F.coeffRef(global_eqn_ids[2], global_var_ids[1]) = 1;
  s.F.coeffRef(global_eqn_ids[2], global_var_ids[3]) = -1;
  s.E.coeffRef(global_eqn_ids[2], global_var_ids[4]) = -1;
}
void GenBCChamber::update_solution(SparseSystem& s, std::vector<double>& p,
                                   const Eigen::VectorXd& y,
                                   const Eigen::VectorXd&) {
  if (!activation_)
    throw std::runtime_error("GenBCChamber requires activation");
  const double v = y[global_var_ids[4]] - p[global_param_ids[0]];
  const double active =
      activation_->compute(model->time) / p[global_param_ids[1]];
  const double c = p[global_param_ids[2]], d = p[global_param_ids[3]];
  const double passive = c * std::expm1(d * v);
  if (!std::isfinite(passive))
    throw std::runtime_error("GenBCChamber passive pressure overflow");
  s.C(global_eqn_ids[0]) = -active * v - passive;
  s.dC_dy.coeffRef(global_eqn_ids[0], global_var_ids[4]) =
      -active - c * d * std::exp(d * v);
}
