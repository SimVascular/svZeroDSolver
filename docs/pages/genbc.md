@page genbc GenBC cardiac components (experimental)

These opt-in components implement the equations described in
[issue #269](https://github.com/SimVascular/svZeroDSolver/issues/269). The
mathematical specification comes from the supplied genBC `USER.f` cardiac and
valve equations; the C++ implementation is independently written. See also the
Fontan modeling context in [Schwarz et al. (2021)](https://doi.org/10.1038/s41536-021-00148-w).
No private source files, clinical parameters, or patient waveforms are distributed
with this contribution. The example and automated integration fixture use
synthetic parameters and Fourier coefficients.

## Components

- `GenBCChamber`: additive atrial pressure law
  `P=A(t)*(V-V0)/CC+c*(exp(d*(V-V0))-1)`; equal inlet/outlet pressure and
  `dV/dt=Qin-Qout`. Its `Vc` is physical chamber volume. The passive pressure
  remains active throughout the cycle.
- `genbc_atrial`: source wrapping cosine activation with `Tsas` and `T1`
  specified in seconds, requiring `0<=T1<=Tsas<=cardiac_period`.
- `genbc_fourier`: arbitrary equal-length arrays `real_coefficients` and
  `imag_coefficients`, including the zero-frequency coefficient. Computes
  `sum(re[k]*cos(2*pi*k*0.3*tau/Tsvs)-im[k]*sin(...))` without normalization.
  `tau=mod(t-phase_shift,cardiac_period)`. `phase_shift` defaults to zero seconds;
  `cutoff` defaults to the literal source ratio 3.33333. Activation is zero when
  `tau/Tsvs>cutoff`. Cycle boundaries within floating-point roundoff map to phase
  zero. The supplied 20-coefficient array can be passed unchanged. Both new activation
  functions accept optional `pi` (default full-precision pi) to reproduce a
  source's literal constant. When transferring Fortran parameters, respect the
  compiler's default-real rounding of literals lacking a `D` exponent.
- `LinearElastanceChamber` is reused for the ventricle with `Emax=a`,
  `Epass=Eoffset`, `Vrest=Vsv0`, and `genbc_fourier` activation. `Emax` is the
  waveform multiplier, not necessarily the resulting peak elastance.
- `GenBCAorticValve`: for `Pin>Pout`, returns the positive root of
  `Rmyo*Q+Kao*Q^2=Pin-Pout`; otherwise `Q=0`. The stable formula
  `2*deltaP/(Rmyo+sqrt(Rmyo^2+4*Kao*deltaP))` supports either coefficient being
  zero, but not both. Flow continuity is enforced.
- `GenBCAVValve`: open equation `Lav*dQ/dt=Pin-Pout-Kav*Q^2` with flow continuity.
  It resolves the connected ventricular and aortic blocks at model finalization
  to obtain `Qao` and the aortic valve's `Rmyo`, without duplicating that parameter.

Required topology for the current AV implementation is
`atrium -> GenBCAVValve -> LinearElastanceChamber -> GenBCAorticValve -> aorta`.
The ventricle and valves must have one inlet and one outlet with direct
connections. Unsupported wiring raises an error instead of silently omitting the
closure-pressure correction. Other vascular wiring remains configurable.

## Units and storage

Use one coherent unit system. The synthetic example uses mmHg, mL, and seconds;
these are illustrative, not the cgs pressure units of a CFD configuration.
`CC` is volume/pressure; `c` is pressure; `d` is inverse volume; `Lav` is
pressure*time/flow; `Kav` and `Kao` are pressure/flow squared; `Rmyo` is
pressure/flow; elastances are pressure/volume. No automatic unit conversion is
performed. Check exponent arguments and valve coefficients when converting.

For the synthetic loop, the conserved quantity is
`Vc:AT + Vc:VT + C_ART*P_ART,in + C_VEN*P_VEN,in`.
It is 240 mL from the provided initial state. Each CRL capacitor stores volume
at its inlet pressure. Chamber intercepts enter the pressure law; changing an
intercept does not justify silently changing conserved storage. This expression
must be re-derived for another topology and is not measured total blood volume.

## AV closure: equation versus numerical implementation

The supplied genBC code clips negative AV flow during source evaluation and sets
its derivative to zero for `Q==0 && Pin<Pout-Rmyo*Qao`. This implementation retains
that pressure predicate. In the implicit solver a negative trial flow, or a zero
flow satisfying the predicate, activates the algebraic constraint `Q=0`; otherwise
the inertial equation is assembled. All affected residual and Jacobian entries
are reset on every iteration. This is an active-set representation of forward
flow, not a literal port of the Fortran integrator's state mutation.

The unusual interval `Pout-Rmyo*Qao <= Pin < Pout` can give a negative derivative
at zero flow in the original source. This interval is tested at the equation
level and has not been silently replaced with a standard `Pin<Pout` switch.
The generalized-alpha solver evaluates state terms at an intermediate stage.
Closing only the stage flow permits a negative endpoint flow when `alpha_f<1`.
The new `begin_timestep` hook supplies the accepted old state and `alpha_f`.
For a closed AV valve the assembled equation is
`Q_alpha=(1-alpha_f)*Q_old`, enforcing `Q_new=0` inside the coupled solve
rather than clipping it after convergence. The open inertial equation remains
at its normal generalized-alpha time levels. The source closure pressure
predicate is retained, with a floating-point roundoff tolerance for zero flow.

The aortic valve's algebraic root is evaluated at the reconstructed endpoint
pressure difference, with its residual transformed back to stage coordinates.
A safeguarded Newton backtracking step is enabled only for models containing
these genBC valve blocks. This handles the steep root at opening without adding
leakage resistance or modifying physiological parameters. Other models retain
the existing full-Newton path. Tests cover both `rho_infty=0` and the default
`0.5`, including a nearly ideal aortic valve and timestep refinement.

This is not bitwise equivalence to genBC's RK integrator. Its stage-local clipping
can retain a small negative raw AV state between calls; the implicit valve
instead enforces a forward endpoint flow. Source activation may also jump at
cycle wrap. Compare phase conventions explicitly, retain raw endpoint differences,
and do not hide a discontinuity by reporting only cycle means. Passing these
numerical tests does not establish physiological validity.

## Running and testing

`tests/cases/genbc/synthetic_closed_loop.json` is a runnable standalone example.
It uses a two-mode synthetic Fourier waveform, two CRL vessels, an atrium, a
ventricle, and the two valves. Run it with the CLI or Python `svzerod.simulate`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BLOCK_TESTS=ON
cmake --build build -j 4
ctest --test-dir build --output-on-failure
PYTHONPATH=build/python python -m pytest tests/test_genbc.py
```

The C++ tests check activation/timing, source valve branches, limiting aortic
coefficients, and finite-difference checks of the assembled analytic Jacobians.
Python tests check input validation, the complete loop's conservation and
periodicity, and compare a restarted cycle to an independent projected RK4
integration of the genBC-form ODEs with 16,000 steps per cycle. The svZeroD tests
use 2,000 and 4,000 steps and require decreasing waveform error. The synthetic
waveform error thresholds are numerical test assumptions, not clinical criteria.
The generalized-alpha scheme enforces state and derivative terms at different
time levels; the continuity test accounts for this rather than interpreting an
endpoint `ydot` discrepancy as a conservation failure.

## Remaining equivalence gates

Before replacing a genBC research model: run its complete topology and permitted
source parameters, compare full waveforms under refinement, review activation
cutoff and valve transitions, and verify consistent restart/storage. Then test the
shared-library interface and the actual four-port 3D coupling with matching cut
planes and units. No clinical calibration or production case is modified by this
contribution. The synthetic tests alone do not close issue #269.
