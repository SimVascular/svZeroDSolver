// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "LPNSolverInterface.h"
int main(int argc, char** argv) {
  if (argc != 4) return 2;
  LPNSolverInterface l;
  l.load_library(argv[1]);
  l.initialize(argv[2]);
  const double dt = std::stod(argv[3]);
  l.set_external_step_size(dt);
  std::vector<double> y(l.system_size_), d(l.system_size_);
  l.return_y(y);
  l.return_ydot(d);
  for (const auto& name : {"BC_IVC", "BC_CON", "BC_LPA", "BC_RPA"}) {
    std::vector<int> ids;
    l.get_block_node_IDs(name, ids);
    std::cout << name << " nodes";
    for (int v : ids) std::cout << " " << v;
    std::cout << "\n";
    std::vector<double> p{2., 0., dt, 0., 0.};
    l.update_block_params(name, p);
  }
  std::vector<double> times(l.num_output_steps_),
      out(l.num_output_steps_ * l.system_size_), first;
  int error = 0;
  l.run_simulation(0., times, out, error);
  if (error) throw std::runtime_error("Interface returned error");
  first = out;
  l.update_state(y, d);
  l.run_simulation(0., times, out, error);
  if (error)
    throw std::runtime_error("Repeated interface trial returned error");
  double diff = 0;
  for (size_t i = 0; i < out.size(); ++i) {
    if (!std::isfinite(out[i])) throw std::runtime_error("Nonfinite state");
    diff = std::max(diff, std::abs(out[i] - first[i]));
  }
  if (diff > 1e-8) throw std::runtime_error("Repeated coupling trial differs");
  std::cout << std::setprecision(17) << "rollback_max_absolute=" << diff
            << "\n";
  for (const auto& name : {"Vc:AT", "Vc:VT"}) {
    auto it =
        std::find(l.variable_names_.begin(), l.variable_names_.end(), name);
    if (it == l.variable_names_.end())
      throw std::runtime_error("Missing chamber");
    int i = it - l.variable_names_.begin();
    double minv = 1e100;
    for (int n = 0; n < l.num_output_steps_; ++n)
      minv = std::min(minv, out[n * l.system_size_ + i]);
    if (minv <= 0) throw std::runtime_error("Nonpositive chamber volume");
    std::cout << name << " minimum=" << minv << "\n";
  }
  std::cout << "INTERFACE_PROBE_PASS\n";
}
