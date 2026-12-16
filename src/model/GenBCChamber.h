// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause

#ifndef SVZERODSOLVER_GENBCCHAMBER_HPP_
#define SVZERODSOLVER_GENBCCHAMBER_HPP_
#include "ActivationFunction.h"
#include "Block.h"

/** Additive atrial law from the supplied genBC USER.f (issue #269).
 * P = A(t)(V-V0)/CC + c[exp(d(V-V0))-1], Pin=Pout,
 * dV/dt=Qin-Qout. CC: volume/pressure; c: pressure; d: 1/volume.
 * No passive-term gating and no atrial outlet inertance.
 */
class GenBCChamber : public Block {
 public:
  /**
   * @brief Construct the genBC active/passive atrial chamber
   * @param id Unique block identifier
   * @param model Owning model
   */
  GenBCChamber(int id, Model* model)
      : Block(id, model, BlockType::genbc_chamber, BlockClass::chamber,
              {{"V0", InputParameter()},
               {"CC", InputParameter()},
               {"c", InputParameter()},
               {"d", InputParameter()}}) {
    num_triplets = {5, 1, 1};
  }
  void setup_dofs(DOFHandler&) override;
  void update_constant(SparseSystem&, std::vector<double>&) override;
  /**
   * @brief Assemble the atrial pressure-volume residual and Jacobian
   * @param s Sparse system receiving contributions
   * @param p Current model parameter values
   * @param y Current solution at the integration stage
   * @param dy Current solution time derivative at the integration stage
   */
  void update_solution(SparseSystem& s, std::vector<double>& p,
                       const Eigen::VectorXd& y,
                       const Eigen::VectorXd& dy) override;
  void set_activation_function(std::unique_ptr<ActivationFunction> a) override {
    activation_ = std::move(a);
  }

 private:
  std::unique_ptr<ActivationFunction> activation_;
};

/** genBC ventricular PV law with endpoint-consistent algebraic pressure.
 * P=E(t)(Vc-Vrest), E=Epass+Emax*activation(t). Parameters and Vc have
 * the same meaning as LinearElastanceChamber. Only the time discretization
 * of the algebraic PV and pressure-equality rows differs; volume continuity
 * retains the usual generalized-alpha time levels.
 *
 * For alpha_f=a, assemble a times the endpoint equation in stage coordinates:
 * P_af-E_end*V_af+(1-a)*(E_end*V_old-P_old)+a*E_end*Vrest=0.
 * This enforces the PV law inside Newton and the connected valve solve,
 * including at a discontinuous Fourier cycle wrap. It is not an output fix.
 */
class GenBCVentricle : public Block {
 public:
  /**
   * @brief Construct the endpoint-consistent genBC ventricular chamber
   * @param id Unique block identifier
   * @param model Owning model
   */
  GenBCVentricle(int id, Model* model)
      : Block(id, model, BlockType::genbc_ventricle, BlockClass::chamber,
              {{"Emax", InputParameter()},
               {"Epass", InputParameter()},
               {"Vrest", InputParameter()}}) {
    num_triplets = {6, 1, 0};
  }
  void setup_dofs(DOFHandler&) override;
  /**
   * @brief Save the accepted pressures and volume for endpoint assembly
   * @param y Accepted solution at the start of the time step
   * @param alpha_f Generalized-alpha state interpolation weight
   */
  void begin_timestep(const Eigen::VectorXd& y, double alpha_f) override;
  void update_constant(SparseSystem&, std::vector<double>&) override;
  void update_time(SparseSystem&, std::vector<double>&) override;
  void set_activation_function(std::unique_ptr<ActivationFunction> a) override {
    activation_ = std::move(a);
  }

 private:
  double alpha_f_ = 1., old_pressure_ = 0., old_out_pressure_ = 0.,
         old_volume_ = 0.;
  std::unique_ptr<ActivationFunction> activation_;
};
#endif
