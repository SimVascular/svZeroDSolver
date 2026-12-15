# Four-port genBC / svZeroDSolver benchmark

- Contains the actual idealized four-port mesh, cardiac/peripheral parameters, initial conditions, and CFD settings used for the comparisons in [VALIDATION.md](VALIDATION.md).
- Identifying case labels, contact emails, personal paths, and cluster configuration have been removed. The mesh and numerical physiology have not been changed.
- This is a numerical benchmark, not patient-specific validated physiology. The synthetic automated fixture remains in `tests/cases/genbc/`.
- genBC source attribution is retained. The historical coupled results used svZeroDSolver commit `4c117c2b`; packaging and local interface checks do not constitute a new coupled run on the current branch.

## Contents

- `mesh/`: volume mesh, wall, and four cap surfaces. Coordinates are in millimetres.
- `genbc/`: Fortran source and parameter/initial-state includes; build instructions below.
- `svzerod/model.json`: equivalent cgs model with explicit initial state and derivatives.
- `solver_*.xml`: matched CFD settings, differing only in the coupling backend.
- `manifest.json`: input hashes, physical cap geometry, port mapping, and historical provenance.
- `prepare.py`: verifies inputs and stages a fresh run; refuses to overwrite an existing directory.
- `run.sh`: portable MPI launch helper. Scheduler allocation and executable selection are supplied by the user.

## Units, interfaces, and ownership

| CFD cap | LPN coupling block | LPN boundary location | CFD outward flow | Flow passed into LPN block |
|---|---|---|---|---|
| IVC | `BC_IVC` | outlet | Negative for inflow to CFD | Negative of CFD outward flow |
| SVC | `BC_CON` | outlet | Negative for inflow to CFD | Negative of CFD outward flow |
| LPA | `BC_LPA` | inlet | Positive for outflow from CFD | CFD outward flow |
| RPA | `BC_RPA` | inlet | Positive for outflow from CFD | CFD outward flow |

- The ordering above is also the zero-based coupled face order in `svZeroD_interface.dat`.
- XML `Mesh_scale_factor=0.1` converts mesh coordinates to centimetres once. Do not additionally rescale the mesh files.
- The IVC plane is at **z = -7 cm**, with equivalent diameter **1.156806 cm** after scaling. `prepare.py --check` validates all cap areas and locations against the manifest.
- Fluid density is 1.06 g/cm³ and viscosity is 0.04 g/(cm·s). LPN flow is mL/s; source pressure is mmHg, converted using the original **1334 dyn/cm² per mmHg** convention. That convention is deliberately preserved in both implementations.
- Coupling type `SI` means **semi-implicit**, not SI physical units.
- `Cthivc` belongs to the IVC pressure node (source state 13); `Ccon` belongs to the SVC/confluence pressure node (source state 48). These are separate port pressures in the coupled model.
- The 24 pulmonary pathways are grouped into 12 branches per PA. The parameter includes and JSON retain the corresponding proximal/distal resistances and storage outside the CFD domain.
- The CFD domain replaces the four-port connection between these cut planes. There is no standalone zero-loss bypass in parallel with it. A resistance is not removed merely because it is called proximal; the retained source branch losses represent the downstream lumped pulmonary pathway.

## Build and check

Run commands from the repository root. Requirements: Python 3, CMake, C++17, GNU Fortran, and a compatible svMultiPhysics build supporting both coupling interfaces.

```sh
cmake -S . -B build
cmake --build build -j 4
cmake -S examples/genbc_four_port -B examples/genbc_four_port/build \
  -DCMAKE_Fortran_COMPILER=gfortran
cmake --build examples/genbc_four_port/build -j 4
python3 examples/genbc_four_port/prepare.py --check
python3 examples/genbc_four_port/smoke_genbc.py \
  examples/genbc_four_port/build/genBC.exe
examples/genbc_four_port/build/interface_probe \
  "$PWD/build/src/interface/libsvzero_interface.so" \
  "$PWD/examples/genbc_four_port/svzerod/model.json" 0.000455996352029184
```

- On macOS use the `.dylib` library suffix. If GNU Fortran cannot locate `libSystem`, pass `-DCMAKE_Fortran_FLAGS="-isysroot $(xcrun --show-sdk-path)"` when configuring the example.
- The two interface smoke checks use zero external flows for one short interface trial. They check initialization, trial repeatability, finite output, and positive chamber volumes; they are **not** closed-loop simulations or CFD validation.
- `smoke_genbc.py` reads GNU Fortran little-endian sequential records and is intended for that build convention.

## Stage and run the matched pair

```sh
python3 examples/genbc_four_port/prepare.py --backend genbc \
  --output examples/genbc_four_port/runs/genbc_dt \
  --genbc-exe "$PWD/examples/genbc_four_port/build/genBC.exe"
python3 examples/genbc_four_port/prepare.py --backend svzerod \
  --output examples/genbc_four_port/runs/svzerod_dt \
  --library "$PWD/build/src/interface/libsvzero_interface.so"

# Run inside an appropriate compute allocation; set a compatible executable.
export SVMP_BIN=/path/to/svMultiPhysics
export MPI_RANKS=24
bash examples/genbc_four_port/run.sh examples/genbc_four_port/runs/genbc_dt
bash examples/genbc_four_port/run.sh examples/genbc_four_port/runs/svzerod_dt
```

- Stage two additional directories with `--refinement 2` for the half-timestep comparison. Use the same options and physiology for each backend.
- Default duration: 20 nominal cardiac cycles. Original CFD timestep: 0.000455996352029184 s (1,000 steps/cycle); refined timestep: half that value (2,000 steps/cycle).
- Both use 100 internal 0D subintervals per CFD step. Halving the CFD timestep therefore also halves the internal 0D timestep.
- Nonlinear tolerance is `1e-6`, with at most 12 nonlinear iterations. The nominal step-count period has the original rounding relative to the source cardiac constants; neither implementation is unilaterally retimed.
- `--cycles 1` can stage a startup pilot. It does not establish periodic convergence.
- Staging changes only run length, output cadence, external timestep, and runtime paths. It does not change physiological parameters or initial states. The svZeroD boundary interpolation placeholders are overwritten by the CFD coupling interface at runtime.
- genBC writes `AllData` in the prepared run directory; svZeroD writes `svZeroD_data`. svMultiPhysics places its cap histories and field results in its process-count output directory. Launch logs are `solver.stdout` and `solver.stderr` in the prepared directory.
- Always use fresh directories for this benchmark. No coupled-restart equivalence is claimed by this example.
- Full waveform/result archives are not committed. Historical comparisons and their limitations are documented separately below.

## Validation status

- [VALIDATION.md](VALIDATION.md) distinguishes equation tests, identical-input 0D replay, coupling-state checks, and independent coupled comparisons.
- Automated packaging tests verify mesh scaling, cap mapping, matched XML settings, unchanged staged physiology/initial conditions, both timestep levels, and overwrite protection.
- The historical four coupled runs were not sufficiently periodic to establish fully converged waveform equivalence. Agreement of cycle-averaged output alone is not an acceptance test for port waveforms or spatial CFD fields.
