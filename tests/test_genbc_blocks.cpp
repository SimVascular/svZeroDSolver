// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "Model.h"

void close(double got, double expected, double tol = 1e-9) {
  if (!std::isfinite(got) ||
      std::abs(got - expected) > tol * std::max(1., std::abs(expected)))
    throw std::runtime_error("Mismatch: " + std::to_string(got) + " expected " +
                             std::to_string(expected));
}
// Finite-difference the actual assembled block residual against its analytic
// state and derivative Jacobians, away from switching surfaces.
void jacobian(Block& b, SparseSystem& s, std::vector<double>& p,
              Eigen::VectorXd y, Eigen::VectorXd dy) {
  b.update_solution(s, p, y, dy);
  Eigen::MatrixXd jy = s.F + s.dC_dy, jd = s.E + s.dC_dydot;
  for (int derivative = 0; derivative < 2; ++derivative)
    for (int j = 0; j < y.size(); ++j) {
      const double eps = 1e-5;
      auto yp = y, ym = y, dp = dy, dm = dy;
      (derivative ? dp[j] : yp[j]) += eps;
      (derivative ? dm[j] : ym[j]) -= eps;
      b.update_solution(s, p, yp, dp);
      Eigen::VectorXd rp = s.E * dp + s.F * yp + s.C;
      b.update_solution(s, p, ym, dm);
      Eigen::VectorXd rm = s.E * dm + s.F * ym + s.C;
      for (int i : b.global_eqn_ids)
        close((rp[i] - rm[i]) / (2 * eps), (derivative ? jd : jy)(i, j), 1e-7);
    }
}
int main() {
  try {
    GenBCFourierActivation f(1.);
    f.set_param("Tsvs", .2);
    f.set_param_vector("real_coefficients", {.2, .3, -.1});
    f.set_param_vector("imag_coefficients", {0., -.4, .05});
    f.finalize();
    for (double t : {0., .1, .2, .65}) {
      double a = 2 * std::acos(-1.) * .3 * t / .2;
      close(f.compute(t), .2 + .3 * std::cos(a) + .4 * std::sin(a) -
                              .1 * std::cos(2 * a) - .05 * std::sin(2 * a));
    }
    close(f.compute(.7), 0);
    close(f.compute(10.), f.compute(0.));
    close(f.compute(std::nextafter(10., 0.)), f.compute(0.));
    f.set_param("phase_shift", .1);
    close(f.compute(.1), .4);
    f.set_param_vector("imag_coefficients", {0.});
    bool rejected = false;
    try {
      f.finalize();
    } catch (const std::runtime_error&) {
      rejected = true;
    }
    if (!rejected)
      throw std::runtime_error("Accepted mismatched Fourier arrays");
    Model m;
    GenBCChamber at(0, &m);
    at.global_var_ids = {0, 1, 2, 3, 4};
    at.global_eqn_ids = {0, 1, 2};
    at.setup_params_({0, 1, 2, 3});
    auto aa = std::make_unique<GenBCAtrialActivation>(1.);
    aa->set_param("Tsas", .2);
    aa->set_param("T1", .05);
    aa->finalize();
    close(aa->compute(.95), 1.);
    close(aa->compute(.5), 0.);
    close(aa->compute(0), .5);
    at.set_activation_function(std::move(aa));
    std::vector<double> ap{5., 8., .5, .04};
    SparseSystem as(5);
    Eigen::VectorXd ay(5), ad(5);
    ay << 3, 2, 3, 1, 20;
    ad << 0, 0, 0, 0, 1;
    at.update_constant(as, ap);
    for (double t : {.5, .95}) {
      m.time = t;
      at.update_solution(as, ap, ay, ad);
      close(as.C[0], -(t == .95 ? 15. / 8 : 0) - .5 * std::expm1(.6));
      jacobian(at, as, ap, ay, ad);
    }
    // A discontinuous source waveform: phi=0 just before T, phi=.2 at T.
    // The PV relation must hold at the accepted endpoint even though the
    // generalized-alpha stage is still on the left side of that jump.
    Model cm;
    cm.set_time_step_size(.03);
    GenBCVentricle vt(0, &cm);
    vt.global_var_ids = {0, 1, 2, 3, 4};
    vt.global_eqn_ids = {0, 1, 2};
    vt.setup_params_({0, 1, 2});
    auto va = std::make_unique<GenBCFourierActivation>(1.);
    va->set_param("Tsvs", .2);
    va->set_param_vector("real_coefficients", {.6, -.4});
    va->set_param_vector("imag_coefficients", {0., 0.});
    va->finalize();
    vt.set_activation_function(std::move(va));
    std::vector<double> cp{1.5, .05, 10.};
    SparseSystem cs(5);
    Eigen::VectorXd old_v(5), new_v(5), stage_v(5), stage_d(5);
    old_v << 1.5, 2, 1.5, 1, 40;
    new_v << 11.2, 2, 11.2, 1, 42;
    stage_d << 0, 0, 0, 0, 1;
    vt.update_constant(cs, cp);
    for (double af : {1., 2. / 3.}) {
      vt.begin_timestep(old_v, af);
      cm.time = 1. - (1 - af) * cm.get_time_step_size();
      vt.update_time(cs, cp);
      stage_v = (1 - af) * old_v + af * new_v;
      auto residual = (cs.E * stage_d + cs.F * stage_v + cs.C).eval();
      for (int i : vt.global_eqn_ids) close(residual[i], 0.);
      jacobian(vt, cs, cp, stage_v, stage_d);
    }

    Model vm;
    vm.add_block("FLOW", {}, "IN");
    vm.add_block("GenBCAVValve", {0, 1}, "AV");
    vm.add_block("LinearElastanceChamber", {}, "VT");
    vm.add_block("GenBCAorticValve", {2, 3}, "AO");
    vm.add_block("PRESSURE", {}, "OUT");
    for (auto pair :
         {std::pair{"IN", "AV"}, {"AV", "VT"}, {"VT", "AO"}, {"AO", "OUT"}})
      vm.add_node({vm.get_block(pair.first)}, {vm.get_block(pair.second)},
                  std::string(pair.first) + ":" + pair.second);
    vm.finalize();
    auto* av = vm.get_block("AV");
    auto* ao = vm.get_block("AO");
    std::vector<double> vp{.01, .002, .02, .003};
    SparseSystem vs(vm.dofhandler.get_num_variables());
    auto vy = Eigen::VectorXd::Zero(vm.dofhandler.get_num_variables()).eval(),
         vd = vy;
    av->update_constant(vs, vp);
    ao->update_constant(vs, vp);
    vy[av->global_var_ids[0]] = 10;
    vy[av->global_var_ids[2]] = 5;
    vy[av->global_var_ids[1]] = 3;
    vd[av->global_var_ids[1]] = 4;
    av->update_solution(vs, vp, vy, vd);
    close((vs.E * vd + vs.F * vy + vs.C)[av->global_eqn_ids[0]],
          5 - .002 * 9 - .01 * 4);
    jacobian(*av, vs, vp, vy, vd);
    vy[av->global_var_ids[1]] = 0;
    vy[av->global_var_ids[0]] = 1;
    vy[av->global_var_ids[2]] = 5;
    av->update_solution(vs, vp, vy, vd);
    close(vs.E.coeff(av->global_eqn_ids[0], av->global_var_ids[1]), 0);
    // Source-specific closure offset: at zero AV flow this keeps the source
    // differential branch when Pin is above Pvent-Rmyo*Qao, even if Pin<Pvent.
    vy[ao->global_var_ids[1]] = 300;
    av->update_solution(vs, vp, vy, vd);
    close(vs.E.coeff(av->global_eqn_ids[0], av->global_var_ids[1]), -.01);
    vy[av->global_var_ids[1]] = -1;
    av->update_solution(vs, vp, vy, vd);
    close(vs.F.coeff(av->global_eqn_ids[0], av->global_var_ids[1]), 1);
    jacobian(*av, vs, vp, vy, vd);
    for (double delta : {-2., 0., 8.}) {
      vy[ao->global_var_ids[0]] = 10 + delta;
      vy[ao->global_var_ids[2]] = 10;
      double q = delta > 0 ? 2 * delta /
                                 (.02 + std::sqrt(.02 * .02 + 4 * .003 * delta))
                           : 0;
      vy[ao->global_var_ids[1]] = q;
      vy[ao->global_var_ids[3]] = q;
      ao->update_solution(vs, vp, vy, vd);
      close((vs.E * vd + vs.F * vy + vs.C)[ao->global_eqn_ids[0]], 0);
      if (delta != 0) jacobian(*ao, vs, vp, vy, vd);
    }
    for (auto rk : {std::pair{.02, 0.}, std::pair{0., .003}}) {
      vp[2] = rk.first;
      vp[3] = rk.second;
      ao->update_constant(vs, vp);
      vy[ao->global_var_ids[0]] = 18;
      vy[ao->global_var_ids[2]] = 10;
      vy[ao->global_var_ids[1]] =
          rk.second == 0 ? 8 / rk.first : std::sqrt(8 / rk.second);
      ao->update_solution(vs, vp, vy, vd);
      close((vs.E * vd + vs.F * vy + vs.C)[ao->global_eqn_ids[0]], 0);
    }
    // At rho=.5, alpha_f=2/3. Closing the alpha-stage flow to zero would
    // produce a NEGATIVE endpoint flow when the old flow was positive.
    // Instead constrain q_stage=(1-alpha_f)*q_old inside the coupled solve.
    vp = {.01, .002, .02, .003};
    auto old = vy;
    old[av->global_var_ids[1]] = 3.;
    av->begin_timestep(old, 2. / 3.);
    vy[av->global_var_ids[0]] = 1.;
    vy[av->global_var_ids[2]] = 5.;
    vy[av->global_var_ids[1]] = 1.;
    vy[ao->global_var_ids[1]] = 0.;
    av->update_solution(vs, vp, vy, vd);
    close((vs.E * vd + vs.F * vy + vs.C)[av->global_eqn_ids[0]], 0.);
    close(vs.E.coeff(av->global_eqn_ids[0], av->global_var_ids[1]), 0.);
    // The aortic valve must likewise use the endpoint pressure difference.
    old[ao->global_var_ids[0]] = 18.;
    old[ao->global_var_ids[2]] = 10.;
    old[ao->global_var_ids[1]] = 3.;
    ao->begin_timestep(old, 2. / 3.);
    vy[ao->global_var_ids[0]] = 12.;  // stage dp=2, endpoint dp=-1
    vy[ao->global_var_ids[2]] = 10.;
    vy[ao->global_var_ids[1]] = 1.;
    ao->update_solution(vs, vp, vy, vd);
    close((vs.E * vd + vs.F * vy + vs.C)[ao->global_eqn_ids[0]], 0.);
    jacobian(*ao, vs, vp, vy, vd);
    vy[ao->global_var_ids[0]] = 10. + 8. / 3. + 4. * 2. / 3.;
    jacobian(*ao, vs, vp, vy, vd);
    std::cout << "GenBC equations, activation boundaries, valve branches, "
                 "input validation and Jacobians passed\n";
  } catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
