# Circumlunar Free-Return / Abort Trajectory Study

MATLAB trajectory-design project: free-return targeting in the planar
Earth–Moon circular restricted three-body problem (CR3BP), a constrained
minimum-Δv optimisation of a post-pericynthion corrective burn, an
engineering-analysis mode with numerical validation, and a presentation-mode
mission animation.

## What this is, and what it is not

**It is** a self-consistent CR3BP model of the circumlunar free-return
trajectory family, plus a numerical optimisation of an abort-style corrective
burn against an entry-corridor constraint derived from the model's own
baseline.

**It is not** a reconstruction of the flown Apollo 13 trajectory. The real
mission departed on a three-dimensional hybrid *non*-free-return trajectory
targeting the Fra Mauro site, and required a descent-stage burn to return to
a free-return path. No historical trajectory data, burn parameters or
spacecraft states are used anywhere in this project. Every number reported
by the code is a model output, not a historical figure.

## Overview

The project answers two engineering questions with a common numerical model:

1. **Baseline free return.** Given a translunar-injection (TLI) burn from a
   185 km circular parking orbit, find the phase angle and speed that produce
   a free-return trajectory swinging past the Moon at a targeted pericynthion
   altitude and returning to a targeted vacuum perigee near Earth.
2. **Corrective abort burn.** Given that baseline, find the smallest
   after-pericynthion burn that shortens the return time by a required margin
   while keeping the entry flight-path angle inside a survivable corridor.

Both are shooting/optimisation problems layered on the same CR3BP
propagator, chosen because it is the right level of fidelity to expose real
free-return sensitivity (it is genuinely three-body, so the lunar swingby
does real dynamical work) while staying planar and toolbox-free.

## Technical formulation

Planar CR3BP in the rotating barycentric frame, nondimensionalised so that
`LU` = Earth–Moon separation and the mean motion `n = 1`. Earth at `(-μ, 0)`,
Moon at `(1-μ, 0)`, both fixed in the rotating frame.

```
ẍ =  2ẏ + x − (1−μ)(x+μ)/r₁³ − μ(x−1+μ)/r₂³
ÿ = −2ẋ + y − (1−μ)y/r₁³      − μy/r₂³
```

State `s = [x; y; vx; vy]`, all rotating-frame, nondimensional.

**Reference values** (conventional DE-series gravitational parameters):

| Quantity | Value |
|---|---|
| `μ_Earth` | 398600.4418 km³/s² |
| `μ_Moon` | 4902.800066 km³/s² |
| `LU` (Earth–Moon separation) | 384400 km |
| `μ = m_Moon/(m_Earth+m_Moon)` | 0.012150584 |
| `TU` (time unit, from `n=1`) | 375190.259 s |
| `VU = LU/TU` | 1.02455 km/s |

**Assumptions:** circular, coplanar primary orbit; point-mass Earth and
Moon; massless spacecraft; planar motion; no solar gravity, radiation
pressure, or non-spherical gravity terms. See [Limitations](#limitations)
for the full list and what it costs the model.

## Numerical method

- **Integrator:** `ode113` (variable-order Adams — cheaper than RK45 for a
  long, smooth, non-stiff arc), `RelTol = AbsTol = 1e-12`.
- **Events** (`event_functions.m`): pericynthion (minimum lunar range,
  non-terminal), Earth perigee (minimum geocentric range, non-terminal),
  entry-interface crossing (non-terminal), Earth impact and lunar impact
  (both terminal). Direction filters select minima, not maxima, on the
  dot-product events.
- **Baseline targeting** (`trajectory_solver.m`): two-parameter shooting.
  Design variables: TLI phase angle `θ` and TLI speed `v₀`. Residuals:
  pericynthion altitude error and return vacuum-perigee altitude error. A
  25×16 grid scan seeds a damped Newton iteration with a forward-difference
  Jacobian and a backtracking line search (halving step length up to 25
  times per iteration) and a `rcond` conditioning check that aborts on a
  near-singular Jacobian rather than producing a garbage step. The grid scan
  is load-bearing, not decoration: the residual surface is badly non-convex,
  neighbouring seeds give lunar impact or escape, and an unseeded Newton
  usually diverges.
- **Design-space sweep** (`parameter_sweep.m`): brute-force grid over
  corrective-burn (Δv, α), used to characterise the design space and to show
  quantitatively why brute force cannot resolve the corridor constraint (see
  [Corrective-burn analysis](#corrective-burn-analysis)).
- **Corrective-burn optimisation** (`optimize_corrective_burn.m`):
  Nelder–Mead (`fminsearch`, base MATLAB) on a penalised objective — no
  Optimization Toolbox required. Each evaluation is a full ODE integration
  with event detection, and the EI-reachability boundary is genuinely
  non-smooth (the event either exists or it does not), which is why a
  derivative-free method was chosen over anything gradient-based.

## Important numerical insight

The return target is a **40 km vacuum perigee**, deliberately *below* the
122 km entry-interface altitude, and this is the single most important
numerical-methods decision in the project.

If the return were instead targeted to a 122 km vacuum perigee — i.e., to
the entry-interface altitude itself — the point of closest approach to Earth
and the entry-interface crossing would be the *same point*. The radial
distance function `r₁(t) − r_EI` would touch zero at its minimum rather than
crossing it: a double root. Event detection in `ode113` locates zero
crossings by bracketing a sign change between solver steps; at a tangency
point there generally is no clean sign change, only a near-touch that can
fall on either side of zero depending on step placement and floating-point
noise. In practice this makes the EI event flicker between "detected" and
"not detected" under tiny perturbations of the targeting variables — exactly
the kind of instability that would make a shooting method or a corrective-
burn optimiser unreliable, since the residual/objective becomes discontinuous
right at the operating point of interest.

Targeting a **40 km** vacuum perigee — inside where the atmosphere would be,
which is physically why real entry trajectories have a vacuum perigee below
the interface altitude — moves the perigee to a *later, lower* point on the
trajectory than the EI crossing. The EI crossing is then a transversal
crossing with a clearly negative, well-conditioned `dr/dt`, well separated in
time from the perigee itself. This is what makes both the baseline shooting
residual and the corrective-burn objective numerically well-behaved.

## Results

Numbers below were independently reproduced by re-implementing the same
dynamics, events, and shooting method in Python (`numpy`/`scipy.integrate.
solve_ivp`, `DOP853`, `rtol=atol=1e-12` and cross-checked at `1e-13`) —
**MATLAB/Octave were not available in the environment used for this audit**,
so this is a cross-check of the model's physics and code logic, not a
literal MATLAB console run. The corrective-burn optimizer's raw output *has*
since been confirmed against an actual MATLAB run (see
[Corrective-burn analysis](#corrective-burn-analysis)) and matched this
Python cross-check to 4–5 significant figures, which is strong corroborating
evidence for the baseline numbers below too (the optimizer result is
downstream of them), but the baseline itself has not been separately
re-confirmed against fresh MATLAB console output line-by-line — anyone
publishing or citing these figures authoritatively should still re-run
`main_apollo13.m` in MATLAB once.

An FPA/velocity frame bug was found and fixed during this audit (see
[Corrections made during this audit](#corrections-made-during-this-audit));
the entry flight-path angle and entry speed below are the **corrected**
values, and differ from an earlier, buggy run of this code (γ = −6.462°/
−6.447° depending on which stale copy; v_EI = 11.0142 km/s).

| Quantity | Value | Category |
|---|---|---|
| TLI phase angle | 227.6427° | TARGETED (shooting variable) |
| TLI speed | 10.96190 km/s | TARGETED (shooting variable) |
| Pericynthion altitude | 249.98 km at MET 69.50 h | TARGETED (shooting residual) |
| Return vacuum perigee | 40.39 km | TARGETED (shooting residual) |
| Entry interface | MET 139.033 h (5.793 d) | EMERGENT |
| Entry speed | 11.0069 km/s | EMERGENT |
| **Entry flight-path angle** | **−6.394°** | **EMERGENT** |
| Targeting residual, stored baseline | ‖F‖ ≈ 1.0×10⁻⁶ (nondim) — ≈23 m / ≈388 m altitude miss | VALIDATION |
| Jacobi drift, [0, t_EI] | ~2.3×10⁻¹⁰ | VALIDATION |

**Entry flight-path angle is not a targeted quantity.** The shooting method
constrains pericynthion altitude and return vacuum perigee only — γ at the
entry interface falls out of the dynamics. That makes it the one meaningful
independent check available in this model: it lands within the historical
Apollo entry corridor of roughly −6.5°, a figure used nowhere in the
computation and not fed back into the targeting in any way. This is a
genuinely interesting result, not a tuned one.

### TLI dispersion sensitivity (why the corridor margin matters)

Computed by `engineering_analysis.m` (perturbing only the TLI speed along
the same inertial-prograde direction used to build the state, and reading
back the resulting entry γ):

| TLI speed error | Outcome |
|---|---|
| −2.0 to −0.5 m/s | no pericynthion detected (impact/escape geometry) |
| −0.1 m/s | reaches pericynthion but not the entry interface |
| +0.1 m/s | γ ≈ −23.7° (≈ −17° from nominal) |
| +0.5 m/s | γ ≈ −50.6° (≈ −44° from nominal) |
| +1.0 m/s | γ ≈ −69.9° |

A sub-1-m/s TLI dispersion can move γ by tens of degrees, or eliminate the
free-return geometry outright. This is a real, computed result, not an
assumed one — see the TLI-dispersion block in `engineering_analysis.m`.

## Corrective-burn analysis

**Variables** `z = [Δv (m/s), α (deg)]`, α measured from the rotating-frame
velocity vector at the burn point (0 prograde, 90 normal, 180 retrograde).
Burn applied at pericynthion + 2 h, modelled as impulsive.

**Objective** minimise Δv, subject to: entry flight-path angle within the
model's own corridor tolerance of the model's own baseline γ (`C.
gammaTarget_deg`, set at runtime from the current baseline's `T.gammaEI` —
see [Corridor definition](#corridor-definition-fixed-during-this-audit)
below); return time at least 6 h earlier than the uncorrected case; and the
trajectory must reach the entry interface at all.

**Why this is barely a free optimisation.** With two design variables and
two simultaneously active inequality constraints, the minimum-Δv point is,
in practice, the *intersection* of the corridor boundary and the
time-saving boundary — a constrained root, not an interior stationary point
of a rich trade-off. Δv rises roughly monotonically with α along the
corridor-feasible branch used here, so "minimise Δv subject to both
constraints" mostly reduces to "find α on that branch where the time
constraint is exactly met." `fminsearch` still does real work — locating the
feasible branch from a mediocre start and handling the non-smooth
EI-existence boundary — but the numeric result should be read as a
constrained root, not as evidence of a genuine 2-D Pareto trade-off. Freeing
the burn epoch as a third design variable would open an actual dv-vs-epoch
trade surface; that is **not implemented**, and is documented here as a
known limitation rather than silently worked around.

### Result — three distinct things, not one number

A soft quadratic penalty converges *toward* an active constraint but does
not exactly enforce it, for any finite penalty weight — that is inherent to
the method, not a bug. In this problem **both** constraints (corridor and
time-saving) are simultaneously active at the minimum-Δv point, so the raw
optimizer genuinely undershoots the time requirement by a small amount. That
result was then polished — via an exact 2×2 root-find, not a looser
tolerance — to a solution that clears the requirement for real. All three
numbers below are worth keeping separate:

**(1) Numerical optimizer result** (`fminsearch`, raw output) — ✅ **MATLAB-verified**, confirmed against an actual `RUN.optimise=true` console run:

| Quantity | Value |
|---|---|
| Δv | 179.42 m/s |
| Direction α | 302.197° |
| Entry flight-path angle γ | −6.894° (on the corridor's lower boundary) |
| Return time saved | **5.9994 h — 0.0006 h (2.1 s) short of the 6.0 h requirement** |

The time constraint, tested exactly (`saving_hr >= 6.0`, no slack), is
**violated** at this point. Earlier drafts of this project reported it as
"satisfied" using a 1×10⁻³ h check-tolerance baked into the code; that was
wrong, and the check has been changed to an exact test.

**(2) Exact-constraint-satisfaction result** (after the Newton polish in
`optimize_corrective_burn.m`) — Python/SciPy cross-check; **this is new code
in this revision and has not itself been run in MATLAB yet** (only the raw
optimizer result in (1) has been MATLAB-confirmed):

| Quantity | Value |
|---|---|
| Burn epoch | pericynthion + 2.0 h |
| Δv | 179.76 m/s (+0.34 m/s over the raw optimizer output) |
| Direction α | 302.198° (+0.001°) |
| Entry interface | MET ≈ 133.02 h (baseline ≈ 139.03 h) |
| Return time saved | **6.010 h — genuinely ≥ 6.0 h, by a deliberate 36 s margin** |
| Entry speed | ≈ 11.021 km/s |
| Entry flight-path angle γ | ≈ −6.894° (still on the corridor's lower boundary) |

The polish reuses the exact damped-Newton / finite-difference-Jacobian /
backtracking-line-search pattern already used for baseline targeting in
`trajectory_solver.m` — applied here as a final refinement of the
`fminsearch` output, not a new or different numerical method. It targets a
small positive time margin (36 s) rather than exact equality, so the result
clears the requirement with deliberate room to spare instead of landing
exactly on a boundary that floating-point residual could tip either way.

**(3) Practical/engineering interpretation:** 2.1 seconds of margin on a
multi-day mission, against a burn-execution and navigation error budget that
dwarfs it, is not operationally meaningful — (1) and (2) are indistinguishable
as flight solutions. The polish exists because the constraint was *stated*
as an exact inequality (`saving >= 6.0 h`), and silently reporting a result
that fails that exact test as "satisfied" would be dishonest regardless of
how small the shortfall is. Both results agree on the substantive findings:

1. **A speed-only burn cannot do this.** Pure prograde burns shorten the
   return but drive γ far outside the corridor as Δv rises. Corridor control
   requires solving for magnitude *and* direction together.
2. **Two corridor-feasible branches exist.** One near α ≈ 121° trivially
   satisfies the corridor (it converges to Δv ≈ 0, i.e. no burn at all) but
   never satisfies the time-saving constraint; the useful branch is near
   α ≈ 302°. A solver started carelessly can converge to the useless branch.

The minimum-Δv solution sits *on* the corridor boundary — what minimisation
against an active inequality constraint does — but operationally that
leaves no dispersion margin, and the TLI-sensitivity table above shows
concretely what that margin (or lack of it) costs.

### Why a sweep is not an optimisation

The included parameter sweep over the default (Δv, α) grid is expected to
find zero or very few corridor-feasible cases. That is not a bug: the
corridor constraint defines a thin curve in the design plane and any
practical grid steps across it. That negative result is the quantitative
justification for using a root finder / optimiser rather than brute force.

## Validation

Reported by `engineering_analysis.m`, all restricted to the mission-relevant
window `[0, t_EI]` (see [Post-entry-interface handling](#post-entry-interface-handling-fixed-during-this-audit)):

- **Solver tolerances actually used** (`RelTol`/`AbsTol`, printed directly
  from `C`, not hard-coded in a doc comment that can drift from the code).
- **Jacobi-constant drift**, an exact CR3BP invariant, so drift is pure
  integration error, not physics: ≈2.3×10⁻¹⁰ over `[0, t_EI]` (Python
  cross-check at `rtol=atol=1e-12`; ≈7×10⁻¹¹ at `1e-13`, i.e. it tightens
  with tolerance as expected of a genuine truncation-error signature).
- **Event-detection residuals**: the event function evaluated at each
  detected crossing, which should be at solver-tolerance level.
- **Targeting residual norm**: a fresh double-precision Newton solve
  (`RUN.retarget = true`) converges to ‖F‖ ≈ 3×10⁻¹³ (nondim) — the loop
  breaks once ‖F‖ < 1e-11. The `thetaTLI_deg`/`vTLI_kms` values actually
  *stored* in `constants.m` are that solution rounded to 7 significant
  figures, and this problem is sensitive enough (see the TLI-dispersion
  table above) that the rounding alone reopens a real residual: propagating
  those exact stored digits gives ‖F‖ ≈ 1.0×10⁻⁶ (nondim) — a ≈23 m
  pericynthion-altitude miss and a ≈388 m return-perigee miss. Both figures
  are genuine and worth stating: the *algorithm* converges to sub-mm
  precision, but the *shipped, rounded* baseline used by default
  (`RUN.retarget = false`) is only accurate to a few hundred metres against
  its own targets — still excellent against a quarter-million-km trip, but
  not the ~3×10⁻¹³ number a reader would naturally associate with "the
  baseline."
- **Tolerance-sensitivity table**: the baseline is re-solved at
  `RelTol ∈ {1e-9 … 1e-13}`; entry state should agree to several decimals
  across that range, which is evidence the *integration*, not the physics,
  has converged.
- **TLI-dispersion sensitivity** (see above): quantifies how much margin the
  corridor-boundary corrective-burn solution actually has.

## Limitations

- Planar model — real translunar trajectories are three-dimensional; this
  is the single most consequential restriction, and going 3-D would change
  the numbers materially (six-element state, a third targeting variable).
- Circular, coplanar primary orbits; point-mass Earth and Moon.
- Massless spacecraft.
- No solar gravity, no radiation pressure, no J2/oblateness.
- No atmospheric flight — propagation is truncated at the entry interface;
  nothing past it is a physical atmospheric-entry trajectory.
- Impulsive burns; no finite-burn duration or steering losses.
- The entry corridor is enforced only through flight-path angle at a
  geometric interface altitude; no downrange, splashdown-location, or
  atmospheric-load constraint is modelled.
- The soft-penalty optimiser does not enforce constraints exactly, and the
  reported optimum rides the corridor boundary by construction.
- Simplified Earth–Moon CR3BP throughout — **this is not a reconstruction of
  the flown Apollo 13 trajectory** (see the top of this document).

## Corrections made during this audit

For transparency, since this project was cleaned up for publication from an
earlier working state:

### FPA/velocity frame bug (fixed)

`trajectory_solver.m`'s `fpa()` and entry-speed calculation, and
`burn_model.m`'s entry-speed calculation, computed inertial velocity as
`v_rot + ω×r_barycentric` but dotted it against an **Earth-relative**
position vector. Earth itself orbits the barycentre in the inertial frame,
so `ω×r_barycentric ≠ ω×r_Earth-relative` — they differ by exactly `ω×[μ,0]
= [0,μ]` in nondimensional units (≈12.4 m/s in dimensional terms). The fix
uses `ω×r_Earth-relative` throughout, i.e. `[-y; x+μ]` instead of `[-y; x]`,
matching the (already-correct) derivation already used in
`mission_animation.m`. Net effect on the baseline: γ_EI shifts from
−6.447° (buggy) to −6.394° (fixed), and entry speed from 11.0142 km/s to
11.0069 km/s.

### Corridor definition (fixed during this audit)

`constants.m` previously hard-coded `C.gammaTarget_deg = -6.462`, a
snapshotted baseline γ from an earlier run, with a comment claiming the
corridor was "defined self-consistently by the model." It was not — it went
stale the moment the baseline changed (e.g. after the FPA fix above, or
after `RUN.retarget = true`). The corridor centre is now computed at
**runtime**, in `main_apollo13.m`, immediately after the baseline is solved:
`C.gammaTarget_deg = T.gammaEI`. This is now correct by construction for any
baseline the code actually produces, stored or retargeted.

### `burn_model('setup', ...)` stale-state bug (fixed)

`setup()` took `tPeri`/`tEI_base` from the passed baseline (`Tbase`) but
rebuilt the pre-burn state by re-solving `trajectory_solver('tli', ...)`
from `C.thetaTLI_deg`/`C.vTLI_kms` — the *stored* constants, not necessarily
the ones that produced `Tbase`. With `RUN.retarget = true` this silently
paired a freshly retargeted `tPeri`/`tEI_base` with the stale stored
outbound leg. Fixed to build the pre-burn state from `Tbase.Y(1,:)` — the
actual TLI state of the trajectory that was passed in.

### Post-entry-interface handling (fixed during this audit)

The 40 km vacuum-perigee target (see
[Important numerical insight](#important-numerical-insight)) is *above*
Earth's physical surface, so the ballistic (no-atmosphere) trajectory does
not impact and does not otherwise terminate — it would coast for the full
15-day integration horizon if left unchecked, well past the ~139 h entry
interface, producing plots that implied unmodelled post-entry flight.
`trajectory_solver.m`'s `propagate()` now truncates the primary `T.t`/`T.Y`
history to `t ≤ t_EI` (the full un-truncated history is kept separately as
`T.tFull`/`T.YFull` for debugging only, never plotted or reported by
default). Jacobi drift is now computed, and should be reported, only over
`[0, t_EI]`.

## Repository structure

```
main_apollo13.m              entry point - run this
constants.m                  constants, scaling, tunable targets
cr3bp_dynamics.m             equations of motion
event_functions.m            ode113 event definitions
trajectory_solver.m          TLI state, propagation, baseline shooting solver
burn_model.m                 impulsive burn + entry evaluation
parameter_sweep.m            (Δv, α) design-space study
optimize_corrective_burn.m   constrained minimum-Δv optimisation
engineering_analysis.m       MODE 2 plots + numerical/sensitivity validation
mission_animation.m          MODE 1 presentation animation
spacecraft_graphics.m        schematic CSM marker for the animation
```

## Reproducibility

MATLAB R2016b or later, **base installation only** — no toolboxes. Open the
folder and run `main_apollo13.m`. Default configuration solves the baseline
from the stored converged solution, plays the animation, produces the
analysis plots and validation output, and runs the corrective-burn
optimiser. Roughly one to two minutes.

Toggle the `RUN` struct at the top of `main_apollo13.m`:

| Flag | Effect |
|---|---|
| `RUN.retarget` | re-solve the baseline instead of using the stored solution (slow) |
| `RUN.animation` | MODE 1 presentation animation |
| `RUN.analysis` | MODE 2 engineering plots + validation + TLI sensitivity |
| `RUN.tolStudy` | tolerance-sensitivity table (part of MODE 2) |
| `RUN.sweep` | full (Δv, α) design-space sweep (a few minutes) |
| `RUN.optimise` | run the corrective-burn optimiser |

To reproduce just the baseline and print its console summary:
```matlab
RUN.animation = false; RUN.analysis = false; RUN.optimise = false;
main_apollo13
```

To reproduce the corrective-burn optimum and see its console-confirmed
numbers (this is the run that should be done before quoting the
[Corrective-burn analysis](#corrective-burn-analysis) numbers above
authoritatively):
```matlab
RUN.animation = false; RUN.analysis = false; RUN.optimise = true;
main_apollo13
```

Animation options in the `ANIM` struct: `nFrames`, `pause`, `trail`, `save`,
`format` (`mp4`/`gif`), `filename`, `width`, `height`. MPEG-4 export is
unavailable on some Linux MATLAB installations; the code falls back to
Motion JPEG AVI.

## Animation design

The dynamics are integrated in the rotating frame; the animation displays an
**Earth-centred inertial** frame derived exactly from the integrated state —
a rigid rotation, with no dynamics altered for the picture. With ρ the
Earth-relative rotating position:

```
r_ECI = R(t)·ρ ,   v_ECI = R(t)·(v_rot + ω×ρ) ,   R(t) = [cos t, −sin t; sin t, cos t]
```

The frame angle equals nondimensional time because the mean motion is unity.
The Moon's Earth-relative position is exactly `[1;0]`, so it traces the unit
circle. A single fixed axis cannot show both a 6378 km Earth and a
384400 km transfer, so the camera is a keyframed (focus, half-width) pair,
placed at fractions of the *computed* event times. Half-width is
interpolated geometrically (linear in log) because the zoom spans a factor
of ~35; smoothstep in time avoids abrupt axis jumps. Earth and Moon are
drawn to true physical scale. The spacecraft marker is held at constant
screen size and is therefore a **symbol, not physical scale** — labelled as
such on the figure. The ODE is solved once and resampled onto a uniform time
grid, terminating at the entry interface; the loop only updates graphics
handles via `set` and `drawnow limitrate`.

## License

No license is currently included. A permissive license such as MIT would be
a reasonable default for a portfolio project like this one, but it has not
been added — confirm the choice before it's added, since it affects
downstream terms for anyone who reuses this code.
