// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause

#ifndef SVZERODSOLVER_GENBCVALVES_HPP_
#define SVZERODSOLVER_GENBCVALVES_HPP_
#include "Block.h"

/** Forward aortic valve: deltaP=Rmyo*Q+Kao*Q^2 for deltaP>0;
 * Q=0 otherwise. Rmyo: pressure/flow; Kao: pressure/flow^2.
 */
class GenBCAorticValve : public Block {
 public:
  /**
   * @brief Construct the genBC quadratic aortic valve
   * @param id Unique block identifier
   * @param model Owning model
   */
  GenBCAorticValve(int id, Model* model)
      : Block(id, model, BlockType::genbc_aortic_valve, BlockClass::valve,
              {{"Rmyo", InputParameter()},
               {"Kao", InputParameter()},
               {"upstream_block", InputParameter(false, false, false)},
               {"downstream_block", InputParameter(false, false, false)}}) {}
  /**
   * @brief Save the accepted pressure drop and flow for endpoint assembly
   * @param y Accepted solution at the start of the time step
   * @param af Generalized-alpha state interpolation weight
   */
  void begin_timestep(const Eigen::VectorXd& y, double af) override;
  void setup_dofs(DOFHandler&) override;
  void update_constant(SparseSystem&, std::vector<double>&) override;
  /**
   * @brief Assemble the open or closed aortic-valve residual and Jacobian
   * @param s Sparse system receiving contributions
   * @param p Current model parameter values
   * @param y Current solution at the integration stage
   * @param dy Current solution time derivative at the integration stage
   */
  void update_solution(SparseSystem& s, std::vector<double>& p,
                       const Eigen::VectorXd& y,
                       const Eigen::VectorXd& dy) override;

 private:
  double af_ = 1., old_dp_ = 0., old_q_ = 0.;
};

/** Inertial AV valve from genBC USER.f, issue #269.
 * Open: Lav*dQ/dt=Pin-Pout-Kav*Q^2. Closed source predicate:
 * Q==0 && Pin<Pout-Rmyo*Qao. Negative trial flows select Q=0.
 * The closed active set enforces Q=0; it does not add a leakage resistance.
 * Must connect directly to a GenBCVentricle (or legacy
 * LinearElastanceChamber) whose sole outlet
 * connects directly to GenBCAorticValve, making Qao/Rmyo unambiguous.
 * Lav: pressure*time/flow; Kav: pressure/flow^2.
 */
class GenBCAVValve : public Block {
 public:
  /**
   * @brief Construct the genBC inertial atrioventricular valve
   * @param id Unique block identifier
   * @param model Owning model
   */
  GenBCAVValve(int id, Model* model)
      : Block(id, model, BlockType::genbc_av_valve, BlockClass::valve,
              {{"Lav", InputParameter()},
               {"Kav", InputParameter()},
               {"upstream_block", InputParameter(false, false, false)},
               {"downstream_block", InputParameter(false, false, false)}}) {}
  /**
   * @brief Save the accepted AV flow for endpoint assembly
   * @param y Accepted solution at the start of the time step
   * @param af Generalized-alpha state interpolation weight
   */
  void begin_timestep(const Eigen::VectorXd& y, double af) override;
  void setup_dofs(DOFHandler&) override;
  void setup_model_dependent_params() override;
  void update_constant(SparseSystem&, std::vector<double>&) override;
  /**
   * @brief Assemble the open or closed AV-valve residual and Jacobian
   * @param s Sparse system receiving contributions
   * @param p Current model parameter values
   * @param y Current solution at the integration stage
   * @param dy Current solution time derivative at the integration stage
   */
  void update_solution(SparseSystem& s, std::vector<double>& p,
                       const Eigen::VectorXd& y,
                       const Eigen::VectorXd& dy) override;

 private:
  int aortic_flow_id_ = -1, rmyo_param_id_ = -1;
  double af_ = 1., old_q_ = 0.;
};
#endif
