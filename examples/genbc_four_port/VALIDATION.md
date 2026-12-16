# genBC equivalence and coupling comparisons

- Purpose: distinguish implementation agreement under identical inputs from agreement of independently evolving 3D–0D systems.
- Historical numerical results below used svZeroDSolver `4c117c2b`. They are retained evidence, not a claim that the full CFD suite has been rerun after upstream integration or benchmark packaging.
- Physiological parameters were held fixed within each backend comparison. Mesh scale, units, initial conditions, forcing, timestep, and output phase must also match.
- Thresholds below are numerical verification criteria, not clinical validation criteria. The included idealized model is not a patient-specific validated model.

## Local packaging verification (2026-12-14)

- Full Python suite: **143 passed, 2 existing XFAILs**, including 16 genBC checks and six example checks. No unexpected failures.
- CTest: **1/1 passed** (`genbc_blocks`).
- Compiled Fortran file-interface smoke: passed; four finite pressures, repeatable uncommitted trial, positive saved chamber volumes, and one committed time step.
- Compiled svZeroD shared-library probe: passed for the 428-state model; restored-state trial difference was zero in the recorded output, with positive chamber volumes.
- The example checks cover actual mesh scale/caps, matched CFD settings, parameter/state preservation at both timestep levels, and overwrite protection. They do not launch MPI CFD.
- These local checks were rerun for packaging. GitHub CI, maintainer review, and a full coupled rerun on the updated branch remain separate.

## Equation, waveform, and conservation tests

- `tests/test_genbc_blocks.cpp` checks the atrial active/passive pressure law, Fourier activation, ventricular pressure, AV and aortic valve branches, and finite-difference Jacobians.
- Jacobian checks use relative/absolute tolerances documented in the tests, including `1e-7` away from switching surfaces. Nonsmooth valve transitions are checked by branch behavior rather than a derivative across the switch.
- `tests/test_genbc.py` has 16 checks covering independent RK4 comparison, refinement, source unit conversion, storage, heartbeat boundaries, invalid inputs, and restart.
- The synthetic closed loop conserves its 240 mL represented storage within `2e-8` mL; ventricular endpoint PV consistency is checked within `2e-8` mmHg.
- Solver runs at 2,000 and 4,000 steps/cycle, with generalized-alpha spectral radii 0 and 0.5, are compared with a 16,000-step RK4 reference. Scaled RMS error must decrease and be below `5e-6`; maximum scaled error must be below `1e-4`.
- The 1334 pressure conversion and first-cycle restart comparisons use `2e-7` absolute/relative tolerances. These automated synthetic tests are distinct from the historical full-network replay.
- A separate genBC executable versus Fortran 3/8-RK wrapper check at 10,000 steps found a maximum state difference of `1.57e-11` in mixed native state units. This verifies implementation reproducibility, not a physiological error norm.

## Heartbeat-boundary correction

- The supplied Fourier waveform has a discontinuity at the period boundary. Evaluating activation on different sides of that boundary can create an isolated pressure discrepancy even with almost identical volume.
- The `GenBCVentricle` implementation enforces pressure–volume consistency at the selected phase. The endpoint PV residual decreased from approximately **1.978 mmHg to 9.66e-13 mmHg**.
- Maximum common-phase ventricular-pressure differences decreased with refinement:

| Steps/cycle | Maximum pressure difference (mmHg) |
|---|---:|
| 1,000 | 0.00304159 |
| 2,000 | 0.00100352 |
| 4,000 | 0.000304897 |

- Raw genBC boundary samples can still differ by approximately 1.978 mmHg because of the original wrap convention. Common-phase comparison and raw-sample comparison are not interchangeable.
- The correction does not replace Fourier activation with a different waveform or guarantee bitwise identity between integrators.
- In that ten-cycle prescribed-flow check, finest-resolution integrated CO was **2.00710338 versus 2.00711710 L/min**. The open-system balance was checked as `dM/dt = sum(Q_ports)`, positive from CFD into the LPN; integrated balance error in the source calculation was approximately **1.27e-11 mL**. Open replay storage need not be constant, and represented storage is not measured physical blood volume.

## Identical-flow 0D replay

- Both implementations received the same four-port flow histories, parameters, and initial conditions for 11 cycles.
- External timestep: 0.000455996352029184 s. Differences below are maximum absolute waveform differences across the replay, except integrated CO, which uses the last cycle.
- Derived genBC quantities were reevaluated from accepted endpoint states at common sample times. This is an open four-port replay, not a standalone closed-loop test.

| Quantity | 100 internal substeps | 200 internal substeps | 400 internal substeps |
|---|---:|---:|---:|
| Aortic pressure (mmHg) | 2.57e-5 | 6.12e-6 | 2.40e-6 |
| Ventricular volume (mL) | 2.01e-5 | 9.68e-6 | 4.38e-6 |
| Aortic valve flow (mL/s) | 0.09723 | 0.01322 | 0.008439 |

- At 400 substeps, maximum ventricular-pressure difference was **8.32e-7 mmHg**, maximum four-port pressure difference **1.11e-6 mmHg**, and maximum AV-flow difference **0.001635 mL/s**.
- Last-cycle integrated CO: **2.01323805 versus 2.01323792 L/min**, a difference of **1.21e-7 L/min**.
- These comparisons strongly support equation/parameter equivalence under common forcing. They do not establish identical independently coupled trajectories.

## Coupling rollback and pressure sensitivities

- Twelve baseline repeat evaluations across six saved states reproduced the recorded pressure values exactly, including reversed perturbation order. This checks that trial calls do not silently commit state.
- Maximum difference between genBC and svZeroD diagonal pressure–flow sensitivities was **1.65e-7 mmHg/(mL/s)**.
- At initialization, a `1e-7 mL/s` perturbation produced up to **0.035% relative sensitivity difference**. Increasing the perturbation tenfold removed that difference at recorded precision in the local check; it is not a demonstrated explanation of the full coupled discrepancy.
- Both coupling paths committed a 0D state before the final 3D correction. At finite nonlinear tolerance, committed LPN flow and final CFD flow can therefore differ. This is a coupling-stage distinction, not evidence of different cardiac equations.
- The included interface probe repeats an uncommitted trial after restoring both state and derivative vectors. It is a startup smoke check, separate from the historical multi-state sensitivity comparison.

## Tighter CFD nonlinear convergence

- Compared the same seventh cycle with nonlinear tolerance/iteration cap changed from `1e-4`/6 to `1e-6`/12; physiology remained unchanged.

| Maximum backend difference | Original settings | Tighter settings |
|---|---:|---:|
| Aortic pressure (mmHg) | 0.009850 | 0.000437 |
| Ventricular volume (mL) | 0.047980 | 0.001660 |
| Aortic valve flow (mL/s) | 2.205480 | 0.013998 |
| IVC cap flow (mL/s) | 0.799258 | 0.152185 |
| SVC cap flow (mL/s) | 1.356259 | 0.266845 |

- Worst committed-versus-final flow mismatch decreased from **0.039054 to 0.000496 mL/s** for genBC and **0.044473 to 0.000633 mL/s** for svZeroD.
- Tight-run integrated CO differed by **0.000194%** at cycle seven. SVC cycle-to-cycle changes were still approximately **12–13%**, so that early comparison did not establish periodic equivalence.

## Initial coupled execution

- Before the extended comparisons, both backends completed a 100-step CFD smoke test and a 1,000-step, one-cycle pilot using matched mesh, units, parameters, and initial conditions.
- One-cycle maximum differences were approximately **0.00452 mmHg** in four-port pressure, **0.02331 mL/s** in port flow, and **0.000070 mL** in ventricular volume.
- Saved states were finite and chamber volumes positive. This established actual shared-library CFD execution and close startup agreement, not periodic convergence.

## Twenty-cycle comparison and timestep refinement

- Four runs: two backends at 1,000 CFD steps/cycle and two at 2,000, all with `1e-6` nonlinear tolerance, maximum 12 iterations, and 100 internal 0D substeps per CFD step.
- Cycle means use time integration. Values below describe cycle 20, not a guaranteed periodic limit.

| Backend / timestep | Integrated CO (L/min) | Aortic BP (mmHg) |
|---|---:|---:|
| genBC / original | 1.999828 | 85.658 / 62.115 |
| svZeroD / original | 2.019956 | 86.031 / 62.283 |
| genBC / half | 2.009750 | 85.831 / 62.172 |
| svZeroD / half | 2.017784 | 85.874 / 62.140 |

- Backend CO difference decreased from **1.006% to 0.400%** at cycle 20; the last-five-cycle mean CO difference decreased from **0.944% to 0.050%**.
- Half-step maximum aortic-pressure difference: **0.0454 mmHg**. Maximum ventricular-volume difference: **0.2394 mL**.
- Half-step cap-flow differences remained substantial:

| Cap | Maximum absolute difference (mL/s) |
|---|---:|
| IVC | 3.2794 |
| SVC | 2.4906 |
| LPA | 2.4497 |
| RPA | 2.4082 |

- These are approximately **9.06–11.31% of genBC peak flow**, versus **2.69–5.47%** at the original timestep. Thus average agreement improved without uniform waveform agreement.
- Within-backend refinement changed SVC flow by up to **3.5554 mL/s (12.94%)** for genBC and **3.1404 mL/s (11.68%)** for svZeroD.
- None of the four runs met the project **0.1% periodicity criterion** over the final three cycle transitions. Worst SVC changes were **3.05%, 15.59%, 13.98%, and 17.59%**, in the table's order.
- Saved states were finite and chamber volumes positive. Final nonlinear residuals met `1e-6`. Cycle-20 maximum net cap-flow imbalances were **0.000624, 0.000345, 0.000194, and 0.000163 mL/s**, respectively.
- Tight convergence and small mass imbalance therefore do not by themselves establish periodicity or identical port waveforms.

## What matches, what remains open

- **Supported:** block equations, derivatives away from switches, Fourier/PV phase consistency, units, synthetic storage and restart, common-input 0D replay, and rollback behavior.
- **Close but not definitive:** coupled mean pressure/CO and chamber-volume trajectories.
- **Unresolved:** fully periodic coupled port waveforms, same-backend reproducibility under identical numerical settings, and spatial CFD-field equivalence.
- The larger coupled discrepancy is not reproduced when the 0D solvers receive identical flows. This directs further investigation toward coupled feedback and numerical sensitivity; it does **not** prove the discrepancy originates exclusively in the 3D solver.
- Future work should keep physiology fixed, establish repeatability and periodicity, and refine CFD timestep, internal 0D timestep, nonlinear tolerance, and commit-stage consistency separately where possible.
- No claim is made about wall-shear stress or full velocity-field agreement from cap and LPN histories alone.

## Existing expected failures

- The two upstream XFAIL fixtures deliberately have incompatible periods: `0.67` versus `1.0169` s for a heart model, and `1.2` versus `1.0` s for an inflow waveform.
- Direct simulation correctly rejects both with `Inconsistent cardiac cycle period defined in parameters`. The upstream test harness marks them XFAIL before invoking that rejection.
- These are expected invalid inputs, not new genBC failures. They should eventually become explicit negative tests using `pytest.raises(...)`, with the XFAIL exemptions removed.
- Valid users must synchronize the configured periods; setting the simulation period does not automatically retime other model inputs.
