# Changelog

Every release of Yuzen, newest first. The manual's *Revision history*
appendix is the authoritative record and carries the same entries; the rule
for writing one (one line per user-visible change, and for any change that
moved a number, the case and the size of the difference) is set out there.

The section of a release is used as the text of its GitHub release, so it is
written for someone deciding whether to download it.

## [1.1.0]

A minor release for films on a spinning substrate and for films that are not
Newtonian:
- a frozen arm for a small patch far from the axis;
- a rotation rate that changes in time, with the Euler force;
- the Coriolis force of the rotating frame;
- Ellis and Carreau viscosities;
- the full curvature of the free surface.

It also corrects the `FreshInlet`, whose inflow grew with time in 1.0.x.

Every input file of 1.0 runs unchanged. `SolverName` may stay `"Yuzen-1.0"`;
`"Yuzen-1.1"` is accepted too. Every new block is off by default, and the
shipped cases give bit-identical output, compared file by file. The runs
that differ from 1.0.2 are:
- runs with a `FreshInlet`, an `Outlet` or a `Pinning` edge (Fixed);
- a fixed-step run continued from its state file after a shortened step
  (Fixed);
- a run on which AMGCL's BiCGStab broke down (Changed).

A state file written by 1.0.2 continues in 1.1.

### Added

- **The centrifugal term with a frozen arm: a small patch far from the
  axis.** `Physics.Centrifugal.Arm` = r0 (m) freezes the arm of the
  centrifugal force at the radius r0, the local model of a patch much
  smaller than r0 (one pitch of a pattern on a wafer, say): a uniform body
  force rho w^2 r0 along e_r and the spin-off sink 2 rho w^2 h^3/(3 mu) of
  Emslie, Bonner and Peck, in 1-D and 2-D; `ArmDirection` (rad) sets e_r in
  2-D. The term is then translation invariant, so `Periodic` edges are
  allowed with it. The sink takes the liquid at the cell's concentration
  and is counted in `OutflowedVol` and `OutflowedResin`, so `VolErr` and
  `ResinVolErr` balance. `Arm = 0`, the default, is the arm from
  `RotationAxis` as before; a negative `Arm` and an `ArmDirection` in 1-D or
  without `Arm` are refused. The CZ model takes it too: each column loses
  the spin-off with its own velocity profile, in 2-D that of its four faces
  together (verified against the same
  thinning, under a schedule, by the balance, against the well-mixed model
  at second order in dx, by manufactured solutions `cz_arm_1d`, `cz_arm_2d`
  and restart chains); as CZ takes the body forces explicitly and centered,
  their Courant number rho w^2 r0 h^2 dt/(mu dx) should stay well below one.
  Verified against the closed-form thinning of a uniform film (second
  order in dt, 1-D and 2-D), against the ODE of a drying uniform film with
  mu(c), by the volume and solute balance on a patterned periodic substrate
  (4e-15), by new manufactured solutions with every term (`wm_arm_1d`,
  `wm_arm_2d`, `wm_arm_slip_1d`: second order in dx and dt), by the
  Jacobian against finite differences, and by restart chains, bit for bit.

- **A rotation rate that changes in time.** `[Physics.Centrifugal.Schedule]`
  gives the rate as a piecewise-linear function, `Rates` (rad/s) at `Times`
  (s), for recipes that spread at one rate and cast at another. The
  centrifugal force follows w(t)^2 (Sp is printed for the largest |rate|),
  and while the rate changes the Euler force −rho (dw/dt) e_z × r acts
  along e_theta (2-D; in 1-D it has no component along the strip). Both
  halves of a Crank–Nicolson step take the rate of the middle of the step,
  and steps land on every time listed. Works with the frozen arm and in
  both models. Verified against the closed-form thinning of a uniform film
  under a ramp (second order in dt, 1-D and 2-D), against the ODE of a
  drying film, by ConcZ's order in dt, by manufactured solutions with the
  Euler force (`wm_sched_*`, `cz_sched_2d`; leaving the force out drops the
  2-D orders to 1.15–1.66), by restart chains restarted mid-ramp, and by a
  unit test that steps land on the times.

- **The Coriolis force of the rotating frame** (`Physics.Centrifugal.Coriolis`,
  well-mixed model, 1-D and 2-D). Where the film is about an Ekman depth
  delta = sqrt(mu/(rho |w|)) thick or more the lubrication flux no longer
  holds: the profile across the film is the Ekman spiral. The mobilities
  then carry the Ekman factors of h/delta, and the flux along a forcing
  saturates at the Ekman transport (h^3 Re phi -> 3 delta^3/4) instead of
  growing as h^3; a part turns across the forcing. In 2-D that part acts
  for every term: the body forces (centrifugal, Euler, in-plane gravity)
  as body forces of their own, upwinded on their sign; the capillary
  pressure, vertical gravity, disjoining pressure and Marangoni flux as a
  flux across their gradient (rows of 21 points, conservative form). In
  1-D only the Euler force of a schedule has a turned part along the
  strip. The rate is that of the moment. Refused with CZ, with slip and
  with a viscosity that follows the concentration. Verified against the
  ODE of a uniform film on a frozen arm (second order in dt, with and
  without a schedule reversed through rest), against the steady radial
  film fed near the axis in 1-D and 2-D (exact under the nozzle), by
  manufactured solutions (`wm_cor_*`; without the turned parts the orders
  fall to 0.15 or below), by the Jacobian of every term against finite differences for
  both senses of rotation, and by a restart chain, bit for bit.
  `History.dat` writes the largest h/delta of the film as a last column
  (`maxHdelta`, only with the Coriolis force); `Warnings.txt` reports once
  the step on which it first passes 1, and the largest over the run goes to
  the run log and `JobInfo.txt`.

- **A generalized Newtonian viscosity** (`[Fluid.Rheology]`, well-mixed
  model, 1-D and 2-D): Ellis (`HalfStress`, `Alpha`) or Carreau
  (`TimeConstant`, `PowerIndex`, `InfiniteViscosity`) about the zero-shear
  viscosity mu0(c) of `Fluid.Viscosity`. The stress across the film is
  linear, tau = T + G zeta, and the flux is exactly
  h^3 f_G G/(3 mu0) + h^2 f_T T/(2 mu0): each term keeps its flux and has
  its viscosity divided by the factor of its face's stress state (all the
  terms together, the Marangoni stress included, along and in 2-D across
  the face), by Gauss-Legendre quadrature split where the stress is
  smallest, the nodes graded toward it; the side sink of the centrifugal term takes the tangent of the
  flux with a frozen arm. The Jacobian carries the change of the factors
  exactly (the derivatives of the same quadrature, written out). Each state
  is worked out once per cell and face; a 2-D run costs about twice the
  Newtonian one with either law. Not with CZ, slip or the Coriolis factors; without
  the block every result is bit-identical. Verified against the ODE of a
  uniform film on a frozen arm (Ellis in closed form, Carreau integrated
  apart; with and without a schedule; second order in dt, 1-D and 2-D), by
  manufactured solutions with every term (`wm_ellis_*`, `wm_carreau_*`;
  without the factors in the solver the error is 3.3 times the amplitude),
  by the Jacobian of every term together against finite differences, by the
  factor integrals against references computed apart, and by restart chains,
  bit for bit.

- **The full curvature of the free surface** (`Physics.LaplacePressure.Curvature
  = "full"`, well-mixed model, 1-D and 2-D). The capillary pressure takes the
  curvature of the surface itself, div(grad f / sqrt(1 + |grad f|^2)),
  f = h + s, in place of lap f, for slopes that are not small: a drop at
  rest is a circular (spherical) cap at the contact angle, and the
  disjoining pressure is calibrated with 1 − cos(theta) in place of
  theta^2/2. The mobility stays that of the thin film. The curvature of a
  cell comes from its 3 x 3 block, so the face fluxes stay conservative;
  the Jacobian carries the derivative of the face weights (rows of 21
  points, 25 with the Coriolis factors in 2-D). The Coriolis flux across the
  gradient, the factors of a generalized Newtonian viscosity,
  `WritePotential` and `Output.Energy` take the same curvature. Refused with
  CZ; `"linear"`, the default, is bit-identical to before. Verified against
  the exact equilibrium ridge of the disjoining pressure at 60 degrees (apex
  and half-width to 2e-4, steepest slope to 4e-6; the linear curvature's
  drop of that area would be 19 % less steep), by manufactured solutions on
  films with slopes up to 1 (`wm_curv_*`, with the Coriolis factors and with
  Ellis: second order in dx and dt; with the linear curvature in the source,
  in the Coriolis flux or in the factors the order falls to 0.15 or below),
  by the energy balance (second order in dt, the energy never rising), by
  the Jacobian against finite differences on such films, and by restart
  chains, bit for bit.

- **A shipped example of a pattern on a spinning wafer**, `cases/spin_patch_1d.toml`:
  one 100 µm pitch of 2 µm lines 50 mm from the axis with the arm frozen and
  periodic edges, a 500 → 3000 rpm recipe, Raoult drying with a viscosity
  that rises steeply (a hundredfold by c = 0.66), run to dry-out (about 7 s;
  5 s of computing).

- **Checks against solutions built apart from the solver**,
  `tools/independent.py` (`ctest`: `independent`, about four minutes on one thread): the
  spin-off of a uniform film about the axis with Ellis and Carreau against
  its characteristics (order 1.8 and 1.6 in dx away from the axis, 4e-3 of
  the thinning at 80 cells), a gravity current against Huppert's similarity
  solution (order 2.1) and with Carreau against the power-law similarity
  solution it tends to (4e-3); with `--long`, sessile drops at 60 and 80
  degrees under the full curvature against the axisymmetric equilibrium of
  the same model (1e-3 and 2.5e-3 at 64 cells, second order).
- **More checks of the terms of 1.1.** `tools/proptest.py` draws them
  (a viscosity law, the full curvature, a frozen arm, a schedule, the
  Coriolis factors) and checks thread counts, restart chains and the
  transpose and mirror of each input with them; `backend_agreement` runs
  four cases with them; unit tests check Carreau's inversion against a
  long-double reference over 26 decades and that the memo of the rheology
  integrals changes no bit; `tools/rheology_quadrature.py` measures the
  quadrature of the factors (with the nodes graded toward the smallest
  stress, within 2e-6 for Ellis and 1.1e-4 for Carreau at worst; 7e-5 and
  1.1e-3 ungraded).
- **A comparison with published results** (`tools/literature.py`,
  validation.md §9.3, the manual's chapter on verification). The tool
  covers three papers:
  - Carreau films spun off a disk (Jenekhe and Schuldt 1984), against the
    characteristics of the film equation: 4e-5 on uniform and Gaussian
    films, 4.6e-3 at worst on a sinusoidal one, order 1.1 to 1.9;
  - a power-law film (Acrivos, Shah and Petersen 1960), against their
    closed form: 5.4e-5 away from the axis;
  - an Ellis film down a vertical wall (Weidner and Schwartz 1994).
    Their contact-line front is reproduced by shooting. Yuzen runs from
    the travelling wave of its own precursor model and keeps it: ridge
    height to 2e-4, speed to 1.2e-4.

  Each reference is checked against the paper. The tool prints numbers
  only and does not reproduce the papers' figures.
- **A README figure of a shear-thinning film on a spinning disk**
  (`docs/figures/spin-carreau`, drawn by `make_examples.py` from
  `docs/figures/spin_carreau_2d.toml`). From the same uniform film, a
  Newtonian film stays uniform as it thins and a Carreau film of the same
  zero-shear viscosity becomes a dome.

### Changed

- **`SolverName = "Yuzen-1.1"` is accepted, and `"Yuzen-1.0"` still is**:
  1.1 reads every key of 1.0 as 1.0 did.
- **After a breakdown of AMGCL's BiCGStab the system is solved with the
  eigen backend.** In 1.0.2 such a solve counted as not converged and the
  step was cut and solved again. Now the same system goes to `eigen` from
  the same initial guess, and `amgcl` is skipped for the next 16 solves of
  that equation (doubling after each further breakdown, up to 1024; back to
  16 after an `amgcl` solve that converged), so no step is cut. Only if
  `eigen` does not converge either is the step cut as before. The back-off
  is kept in `field*.state`; a run without a breakdown writes the same state
  file as 1.0.2, and a state file of 1.0.2 still reads. The breakdown tests
  of `backend_agreement` now match the run without breakdowns to 1e-5 (0, 0
  and 2.6e-13), where they allowed 1e-2 for the steps solved again.
- The `yuzen_tests` check that an upwinded term puts no liquid through a
  wall now takes the diagonal sink of the centrifugal term off first, so it
  covers the 1-D centrifugal term too (it was skipped).
- **`ctest` takes about 17 minutes on two cores, about 8 with
  `ctest -j 2`.** The entries that run the solver run it on one thread
  (they set `OMP_NUM_THREADS=1` where they set `OMP_WAIT_POLICY=passive`,
  which cost 3 to 5 times the run on a 1-D strip), so that `-j` runs them
  side by side; `proptest`, `backend_agreement` and the three
  `yuzen_tests` entries keep testing the thread count. `mms` runs
  `tools/mms.py --quick`, every 1-D case and three of the 2-D ones (six
  minutes against twenty-three for the whole set, which `tools/mms.py`
  alone still runs).

### Fixed

- **A `FreshInlet` lets in the film it holds at its face; the flux through
  it no longer grows with the time.** The Newton iteration starts from the
  film extrapolated from the last two steps (opt `extrap`, on by default),
  whose ghost cells kept the boundary rows of an open edge only to
  rounding, and no correction takes back what they miss by: every
  lengthening of the step carried it on. The third difference across the
  inlet face grew with the time, and with it a capillary flux through the
  face that the condition sets to zero. On a film running down a wall into
  a precursor (Weidner and Schwartz 1994), with the step lengthened over
  four decades, the volume let in had grown by half by the time the front
  had run four capillary lengths, and the film behind the capillary ridge
  thickened (or, on another grid, drained) from the inlet. The ghosts of
  the extrapolated film are now put back on the boundary rows, at the
  values the film of the step before holds there, on runs with a
  `FreshInlet`, an `Outlet` or a `Pinning` edge; a film running
  down a wall from its travelling wave keeps it (ridge height to 2e-4,
  speed to 1.2e-4), and a film fed through the inlet stays at the inlet's
  thickness to 1e-11, with the extrapolated start or without it
  (`tools/analytic.py inlet_steps`; it was 2e-6 there).
  Runs with `Symmetry` and `Periodic` edges only are unchanged to the bit
  (their ghosts are copies, which the extrapolation keeps exactly). The
  open-edge checks shipped so far did not run long enough under a
  lengthening step to see it.

- **A run with a fixed step continued from its state file is the run
  straight through again after a shortened step.** The state file holds
  the steps already taken, but with `TimeStepControl.Enable = false` the
  continuation took them, too, as the input's step. After a step cut short
  to land on a listed output time (`ExactTimes`) or on a breakpoint of the
  rotation schedule, the next step started from another guess, and the
  run no longer matched the straight one to the bit (found by a random
  input of `tools/proptest.py`). The steps taken now come from the state file
  whatever the step control; the step about to be taken is still the
  input's with a fixed step. A continuation without such a cut is the same
  to the bit as in 1.0.2.

- **A restart that stops before it starts no longer empties the files of
  the run it was to continue.** A restart into the result directory of
  the earlier run that stopped on its restart file (a `field*.dat` read
  without `Restart.ASCII`, say) left `History.dat`, `CalcInfo.dat`,
  `Energy.dat`, the probe files and the `.pvd` with their header alone,
  since 1.0.0. They are now left as the earlier run wrote them. A run that
  goes on writes the same files as in 1.0.2, bit for bit.

- **`Output.FieldData.ExactTimes` with a `LogSchedule` is refused** instead
  of being ignored: the `LogSchedule`'s own `ExactTimes` (false unless
  given) took its place without a word, and the fields were written at the
  steps closest to the listed times. The message points to
  `[Output.FieldData.LogSchedule]`, where the key belongs.

## [1.0.2]

A patch release. A run with the AMGCL linear solver no longer stops when
its BiCGStab breaks down; every run that 1.0.1 completed runs unchanged, with
bit-identical output. No input file needs editing.

### Fixed

- **A breakdown of AMGCL's BiCGStab no longer ends the run.** With
  `Backend = "amgcl"`, which `"auto"` chooses for a 2-D film on a build
  with AMGCL, BiCGStab can break down: an inner product it divides by comes
  out exactly zero, and AMGCL throws (`Zero rho in BiCGStab`). 1.0.0 and
  1.0.1 ended the run there with `FATAL ERROR`, part-way through a run that
  was going well. The solve now counts as one that did not converge, and
  the step is solved again, at a shorter step if need be, as after any
  linear solve that did not converge; with a fixed step the run stops with
  that reason. The first breakdown of a run is written to `Warnings.txt`.
  Seen in 2-D well-mixed runs, a spreading drop and a spin-coated film over
  topography, after many minutes of computing.

### Added

- **`backend_agreement` makes the breakdown happen.** The environment
  variable `YUZEN_FAULT_AMGCL` (for the test suite only) makes chosen AMGCL
  solves throw as at a breakdown; in a well-mixed 2-D and a CZ 1-D case the
  runs must reach their end time, stay within 1e-2 of the run without
  breakdowns (largest 2.9e-3, the truncation error of the steps solved again)
  and keep volume and solute to 1e-11.

### Results

No result changes. A run in which no breakdown happens gives output
identical to 1.0.1 in every file (the five cases of `backend_agreement`,
with each backend: `cmp`, byte for byte).

## [1.0.1]

A patch release. Two input combinations that 1.0.0 accepted and silently
did not compute are now refused, and a run continued from a state file is
again the run that was not stopped, to the bit; every input that 1.0.0 ran
correctly runs unchanged, with bit-identical output. No input file needs
editing.

### Fixed

- **The CZ model refuses the disjoining pressure and the source.**
  `Physics.ConcField.Model = "CZ"` has neither term, but 1.0.0 accepted
  `[Physics.DisjoiningPressure]` and `[Physics.Source]` with `Enable = true`
  and ran without them. Such an input now stops at the input check with a
  message naming the key, as `Physics.Slip` already did. If you ran CZ with
  either table enabled, those results did not contain the term; re-run with
  `"WM"` for a contact line or a nozzle. No shipped case is affected.
- **A restarted run is the run that was not stopped, to the bit.** A linear
  solver whose cheaper preconditioner failed skips it for the next solves;
  1.0.0 did not keep that in `field*.state`, so a run continued from it tried
  that preconditioner again at once and could differ from the uninterrupted
  run at rounding level (1e-13 in CZ, found by `tools/proptest.py --check
  restart`, seeds 2258, 2283, 2333 and 2364). The state file now keeps it; a
  state file written by 1.0.0 is still read. Runs that were not restarted
  are unchanged.
- **The Python tools read and write UTF-8 on every platform.** On Windows
  with a non-UTF-8 code page (Japanese cp932, for example) some tools failed
  on the manual's sources and on solver output; every `open()` and
  subprocess now names the encoding, and `ctest` runs them in UTF-8 mode.

### Added

- **Ready-built binaries** for x86-64 Linux, macOS on Apple silicon and
  64-bit Windows are attached to each release, each run on the tutorial case
  before it is attached (see *Ready-built binaries* in the README).
- **`backend_agreement`**, an eighteenth `ctest` entry on builds with AMGCL:
  five cases (well-mixed and CZ, 1-D and 2-D) run with each linear-solver
  backend must agree to 1e-7 of each column's scale, and both must conserve
  volume and solute to 1e-11. The largest difference measured is 7.5e-11.
  The `amgcl` backend was compared with `eigen` before, but by hand; it is
  now checked on every commit.
- **`tools/wm_cz_evaporation.py`** runs the well-mixed and the CZ model on
  the same evaporating film at Péclet numbers 0.1, 1 and 10 (on the film
  thickness). At 0.1 they agree to 0.4 % in evaporated volume; at 10 the CZ
  skin halves the evaporated volume (0.494 of the well-mixed one). The manual gives the table, and the
  limit it found: with the solutal Marangoni stress at Pe ≥ 1, CZ shows
  waves a few cells long that do not converge on the grids tried.
- **Manual:** how the Cox–Voinov slope moves with the precursor thickness
  (each doubling of h\* lowers it by 5.93–5.95, against 9 ln 2 = 6.24).
- The Zenodo DOIs (all versions: 10.5281/zenodo.23502846) and the preprint
  describing Yuzen (10.5281/zenodo.23537972) in the README and
  `CITATION.cff`.

### Results

No result changes. The solver differs from 1.0.0 only in the input check
and the restart state above and the version number; the shipped cases give output identical to
1.0.0 in every column (`tools/compare.py`: 0.000e+00).

## [1.0.0]

The first public release.

Yuzen solves the long-wave (lubrication) equation for the height of a thin
liquid film on a substrate, coupled to a transport equation for the solute
concentration, in one and two horizontal dimensions.

### What it does

- **Models.** Well-mixed concentration in 1-D and 2-D (`Physics.ConcField.Model
  = "WM"`), and `"CZ"`, which resolves the concentration through the film
  thickness, in 1-D and 2-D.
- **Physics.** Capillary pressure, disjoining pressure (contact line and
  precursor film, calibrated to the equilibrium contact angle given in the
  input), vertical and in-plane gravity, centrifugal force (spin coating),
  soluto-capillary (Marangoni) stress, evaporation with a
  concentration-dependent viscosity, Navier slip at the substrate
  (`Physics.Slip`, well-mixed model), substrate topography, and a moving
  nozzle source that either delivers liquid at the concentration it lands on
  or at a concentration you give (`Physics.Source.ConcType`). Each term is
  switched on by its own `[Physics.*]` table; a table left out is a term
  switched off.
- **Boundaries.** `Symmetry`, `Periodic`, `Pinning`, `FreshInlet` and
  `Outlet`.
- **Time integration.** Crank–Nicolson, with the film-height equation driven to
  the implicit solution by a Newton–Kantorovich iteration with an analytic
  Jacobian for every term. The concentration is solved inside the same loop,
  so the converged state is the fully implicit coupled solution. The well-mixed
  solute balance is conservative to rounding. The capillary pressure, the
  disjoining pressure and the vertical gravity share one positive face
  mobility (Diez and Kondic), so the flux of a face is that mobility times the
  difference of the driving potential: the discrete free energy never rises,
  and a steady film is the minimum of it. The time step is optionally
  adaptive, from a local truncation-error estimate; a step whose iteration
  stalls far from convergence is cut and retried.
- **Convection schemes**, chosen per equation in `[Numerics.Convection]`:
  `UTOPIA` (default for the concentration), `Koren` (default for the film
  height), `KK`, `VanLeer`, `QUICK`, `Central4`, `Upwind1`, `Upwind2`,
  `Central2`.
- **Linear solvers.** Eigen (BiCGStab with block-Jacobi ILUT, always built)
  and AMGCL (optional, smoothed-aggregation AMG), chosen per equation. The
  concentration tries a light preconditioner first and falls back; the
  tolerance of each Newton pass follows the iteration (Eisenstat-Walker), and
  Newton starts from the film extrapolated from the last two steps.
- **Parallel.** Shared memory (OpenMP) only. With the Eigen backend the results
  are bit-identical for any thread count, and `ctest` asserts it by re-running
  the suite at 1 and 4 threads. A GCC build links LLVM's `libomp` when it is
  installed, and linear solves then run on min(T, n/500) threads
  (`YUZEN_GRAIN`): up to 56 threads no measured case got slower by more than
  7 %. A run uses at most the cores of one socket (with GCC's `libgomp`, also
  at most max(8, cells/1000)); asked for more with `OMP_NUM_THREADS`, it stops
  and says what to ask for (`YUZEN_THREAD_CAP=0` lifts the limit).
  `YUZEN_PROFILE=1` reports where the time of a run went, and `YUZEN_OPT`
  turns the algorithms above off for comparison.
- **Input and output.** TOML input; a misspelled or misplaced key stops the run
  with its full path and the likely intent, and `yuzen --check-input` checks a
  file without running it. Output in VTK (ParaView) and tab-separated text,
  with `History.dat`, `CalcInfo.dat`, probes and `JobInfo.txt`. The field is
  written every `TimeInterval` or at listed times (`Times`, or a `LogSchedule`
  spaced logarithmically), which cap only the step that would pass them, and
  with `ExactTimes` are landed on; `WritePotential` adds the driving
  potential (column `PHI`), and `Output.Energy` writes the free energy, its
  dissipation and their discrete balance (`Energy.dat`). Any field
  output is also a restart point, and a run stopped by `SIGINT`/`SIGTERM` and
  continued is bit-identical to one that was not stopped. Files are written
  under a temporary name and renamed when complete.

### Requirements

A C++17 compiler and CMake ≥ 3.16 (3.20 for `ctest --test-dir`). Eigen is
fetched at configure time if it is not installed; AMGCL is optional. The test
entries that run the solver need Python 3.

### Documentation

The manual is attached to this release in two editions built from the same
sources: `yuzen-manual.pdf` (A4) and `yuzen-manual.html` (one self-contained
file with search), each in English and in Japanese (`yuzen-manual-ja.pdf`,
`yuzen-manual-ja.html`; the English edition is the reference, and the build
checks that the two agree on every label, key, value, formula, listing and
number). The input-file reference covers every key, with its type, default
and range. `docs/theory.md`, `docs/numerics.md` and
`docs/validation.md` are shorter summaries.

### Verification

`ctest` runs 17 entries (about 25 minutes on two cores): unit tests that check
analytic solutions, conservation and every term's Jacobian against a finite
difference; the same problem posed twice in different ways (axes exchanged or
mirrored, 1-D against 2-D, other scales); problems with a closed-form answer;
manufactured solutions that converge at second order in space and time with
every term on; restart round trips; and input, error and signal handling.
The manual's *Verification* chapter gives every number with the command that
reproduces it, and its *What has not been verified* chapter lists the gaps.
The largest gaps are these:

- The contact line is verified in 1-D only.
- The order in time is measured with every term on, not for every combination
  of switches.
- The `amgcl` backend is exercised by no test, and it is not bit-reproducible
  across thread counts.
- `FreshInlet` and `Outlet` are checked against each other and against their
  balances, not against a known inflow.

### Citing

Please cite Yuzen using the metadata in `CITATION.cff`.
