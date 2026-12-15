# genBC component validation

All inputs in this directory are synthetic. No external source archive,
case-specific parameter set, mesh, recorded flow, or cluster access is needed.

## Included files

- `synthetic_closed_loop.json`: two CRL vessels, an atrium, a ventricle, and two
  valves with synthetic parameters and Fourier coefficients.
- `../../test_genbc.py`: 16 parametrized Python integration checks. The independent
  RK4 implementation of the genBC-form ODEs is in this file; it does not invoke an
  original genBC executable.
- `../../test_genbc_blocks.cpp`: one CTest executable containing equation and
  analytic-Jacobian checks.
- `../../../docs/pages/genbc.md`: equations, units, topology restrictions, and
  the differences between source clipping and implicit endpoint constraints.

## Python coverage

| Test | Instances | What is checked |
|---|---:|---|
| `test_closed_loop_storage_and_periodicity` | 1 | Represented storage and its derivative, cycle endpoints, positive chamber volumes, forward valve flow, and continuity at the correct generalized-alpha time levels. |
| `test_waveforms_against_genbc_formulas_under_refinement` | 2 | `rho_infty=0` and `0.5`; 2,000/4,000-step solutions against a 16,000-step independent RK4 cycle, with decreasing scaled waveform error. |
| `test_invalid_inputs` | 5 | Mismatched Fourier arrays, nonpositive timing/compliance/inertance, and an unsupported valve connection; each must raise its intended error message. The topology test uses a valid registered `ValveDiode` to reach the AV dependency check. |
| `test_default_generalized_alpha_switching` | 2 | Forward flow, storage, positive volumes and periodicity for ordinary and nearly ideal aortic-valve resistance at `rho_infty=0.5`. |
| `test_pressure_unit_conversion_preserves_waveforms` | 1 | Equivalent synthetic waveforms after converting pressure-dependent parameters and initial pressures from mmHg to cgs. |
| `test_discontinuous_activation_endpoint_pressure_and_conservation` | 4 | Both `rho_infty` values at 1,000/2,000 steps; endpoint PV equations, storage, positive volumes and forward flow across cutoff and heartbeat discontinuities. |
| `test_endpoint_ventricle_unchanged_parameter_restart` | 1 | State/derivative transfer reproduces the entire first restarted cycle. |

The synthetic represented storage is 240 mL. Its absolute tolerance is 2e-8 mL;
the discontinuous ventricular PV test uses 2e-8 mmHg. The refinement test divides
its five variables by characteristic scales `[70, 40, 90, 30, 10]` in their
respective volume/flow/pressure units, requires maximum error below 1e-4, and
requires the refined RMS below 5e-6 and below the coarse RMS. These are numerical
test tolerances for this fixture, not clinical acceptance criteria.

## C++ coverage

CTest `genbc_blocks` checks Fourier coefficients, cutoff, phase shift and cycle
wrapping; atrial activation and additive pressure; ventricular endpoint pressure
and continuity; AV open/closed branches and its aortic-flow pressure correction;
aortic forward/reverse pressure and zero-coefficient limits; and endpoint valve
constraints. Assembled state/derivative Jacobians are compared with centered
finite differences away from switching surfaces. Failure raises an exception and
returns a nonzero process exit status, including in Release builds.

## Reproduction

From the repository root, with the repository's Python dependencies installed:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BLOCK_TESTS=ON
cmake --build build -j 4
ctest --test-dir build --output-on-failure
PYTHONPATH=build/python python -m pytest tests/test_genbc.py -v
PYTHONPATH=build/python python -m pytest tests -q -rx
```

The Python command above uses POSIX environment-variable syntax. On PowerShell,
set `$env:PYTHONPATH="build/python"` before invoking Python. Build layouts may
differ with the chosen CMake generator. The normal Python CI suite discovers
`test_genbc.py`; the POSIX CMake CI job enables `BUILD_BLOCK_TESTS` and runs CTest.

## Validation snapshot and existing expected failures

Local macOS/Python 3.14 validation on 2026-12-14: **137 Python tests passed,
2 XFAILs, no unexpected failures; CTest 1/1 passed**. The Python total includes
all 16 genBC checks, with no genBC XFAILs or skips. This records a local run,
not a claim that every platform's CI has completed.

The two existing XFAIL node IDs are:

```text
tests/test_solver.py::test_solver[closedLoopHeart_singleVessel_mistmatchPeriod.json]
tests/test_solver.py::test_solver[pulsatileFlow_R_RCR_mismatchPeriod.json]
```

The spelling `mistmatchPeriod` is the existing fixture filename. Both fixtures
and their XFAIL entries were introduced upstream in commit `85ccad59` (PR #127),
which added the simulation-level cardiac-period option.

| Fixture | Simulation period | Conflicting model input |
|---|---:|---|
| `closedLoopHeart_singleVessel_mistmatchPeriod.json` | 0.67 s | Heart block period: 1.0169 s |
| `pulsatileFlow_R_RCR_mismatchPeriod.json` | 1.2 s | Prescribed inflow period: 1.0 s |

The resolver rejects a simulation period that differs from the period established
by model inputs. Direct calls to `svzerod.simulate` for both fixtures were checked
separately from pytest and raised the intended error:

```text
Inconsistent cardiac cycle period defined in parameters
```

The existing `tests/test_solver.py` calls `pytest.xfail` before executing these
solver/reference comparisons. Thus the suite's two XFAILs do not themselves
verify rejection. They are intentionally inconsistent-input fixtures, not
evidence that the new genBC equations failed.

For future test maintenance, move these fixtures from the successful-solution
comparison parametrization into invalid-input tests and assert the exception:

```python
with pytest.raises(RuntimeError, match="Inconsistent cardiac cycle period defined in parameters"):
    svzerod.simulate(config)
```

In this repository, the `load_error_message` helper in `test_input_errors.py`
also supports the coverage-instrumented CLI path. After adding executable error
checks, remove the corresponding XFAIL exemptions. The intended rejection then
counts as a passing test; do not generate successful-solution baselines for these
invalid inputs. This contribution leaves the upstream XFAIL mechanism unchanged.

For valid simulations, use mutually consistent periods or omit the redundant
simulation-level period so it can be inferred. Setting `cardiac_period` is not
an instruction to retime a prescribed waveform or override a heart block's
activation schedule. To change heart rate, update the relevant model timing and
time-dependent inputs consistently.

This suite validates the included component equations and synthetic circulation.
It does not establish universal genBC compatibility, physiological validity, or
converged 3D–0D coupled equivalence.
