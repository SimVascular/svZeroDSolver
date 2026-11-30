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
  void update_solution(SparseSystem&, std::vector<double>&,
                       const Eigen::VectorXd&, const Eigen::VectorXd&) override;
  void set_activation_function(std::unique_ptr<ActivationFunction> a) override {
    activation_ = std::move(a);
  }

 private:
  std::unique_ptr<ActivationFunction> activation_;
};
#endif
