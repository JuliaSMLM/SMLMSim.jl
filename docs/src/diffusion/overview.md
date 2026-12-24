```@meta
CurrentModule = SMLMSim
```

# Diffusion-Interaction Simulation

## Overview

The Diffusion-Interaction module simulates dynamic molecular processes including diffusion and interactions between particles in a controlled environment. This allows you to model realistic molecular behaviors such as:

- Free diffusion of monomers
- Formation of molecular complexes (dimers)
- Dissociation of complexes
- Combined translational and rotational diffusion

The simulation operates within a defined box with customizable physical parameters, making it suitable for studying a wide range of biological phenomena at the single-molecule level.

## Simulation Model

The diffusion simulation is based on the Smoluchowski dynamics model with the following components:

1. **Particles**: Represented as point particles (monomers) or rigid structures (dimers)
2. **Diffusion**: Isotropic Brownian motion with specified diffusion coefficients
3. **Reactions**: 
   - Association: Two monomers form a dimer when their paths come within the reaction radius, or at the rate
     `k_bind` while they are within it
   - Dissociation: Dimers break with rate k_off
4. **Boundaries**: Periodic or reflecting boundary conditions

At each time step, the simulation:
- Draws where each molecule moves to, with the appropriate diffusion model
- Finds the pairs that form or break on the way, and takes them in the order of their times
- Handles boundary conditions

### Physical Units

All simulation parameters use consistent physical units:
- Spatial dimensions: microns (μm)
- Time: seconds (s)
- Diffusion coefficients: μm²/s
- Rate constants: s⁻¹

## Getting Started

### Running a Basic Simulation

The main interface for running diffusion simulations is the `simulate` function with `DiffusionSMLMConfig`:

```julia
using SMLMSim

# Set simulation parameters
params = DiffusionSMLMConfig(
    density = 0.5,        # molecules per um² in 2D, per um³ in 3D
    box_size = 10.0,      # μm
    diff_monomer = 0.1,   # μm²/s
    diff_dimer = 0.05,    # μm²/s
    k_off = 0.2,          # s⁻¹
    r_react = 0.01,       # μm
    d_dimer = 0.05,       # μm
    dt = 0.01,            # s
    t_max = 10.0          # s
)

# Run the simulation
smld, info = simulate(params)
```

The `smld` output is a `BasicSMLD` structure containing all emitters across all time points, with each emitter having frame information corresponding to the camera settings. The `info` struct contains additional simulation metadata such as `info.elapsed_s`.

`density` is molecules per um² in 2D or per um³ in 3D. The initial molecule count is
`round(Int, density * box_size^ndims)`: density 1.0 in a box of side 5 um gives 25 molecules
in 2D and 125 in 3D.

Additional keywords to `simulate` are deprecated: they are ignored with a warning naming
them, and will throw in 0.8.0. Through 0.7.3 they were ignored silently. Use `γ` for the emission
rate; `gamma` is an ignored keyword.

### How Often Molecules Pair

Two monomers pair when they come within `r_react` of each other, at any time, not only at the end of a step. A step
draws where each molecule ends. Where it was on the way is then drawn from Brownian motion between the two known ends, as
finely as needed to tell whether two paths met. Every molecule has one path, folded at the walls of a reflecting box or
wrapped in a periodic one, and all others meet that same path. So `dt` sets how often positions are recorded, and not
how many pairs form. In one step in 3D the chance that two molecules meet agrees with the exact formula within the statistical error,
0.03% to 0.3%, at steps from 0.25 to 12.6 times `r_react`. In a periodic box 1 μm wide two molecules find each other at this share of
the rate of diffusion theory (standard error in brackets):

| Step / `r_react` | 0.5 | 2 | 6.3 (the defaults) | 12.6 |
|:--|--:|--:|--:|--:|
| 2D: rate / theory | 1.00 (0.01) | 1.00 (0.002) | 1.00 (0.005) | 1.00 (0.005) |
| 3D: rate / theory | 0.99 (0.005) | 1.00 (0.005) | 0.99 (0.01) | 0.99 (0.007) |

The step is what one `dt` adds to the separation of two molecules, `sqrt(2*(D1 + D2)*dt)` on each axis (standard
deviation). A step as long as the box is wide still gives 0.99 to 1.00 of the rate of theory. Such a step is followed in shorter
parts, so it takes more time.

A pair can break and its partners meet again within one step, any number of times. When a molecule meets several others in a
step, it pairs with the first.

**Through 0.7.3** molecules paired only if a step ended with them within `r_react`. At the default settings two
molecules met at 0.08 of the rate of theory, and in a box 1 μm wide they were bound 0.14 of the time instead of 0.80. In a run
with the default settings (100 molecules) the fraction bound in the long run goes from 0.12 to 0.60. A run in which molecules
pair therefore gives different results now, and any seeded diffusion run draws its random numbers in
another order. `simulate` has no setting for the old rule.

### How Many Are Bound: Two Models

**Pairing at the first touch**, the default, is the limit of a reaction much faster than diffusion. The partners of a
broken pair start `d_dimer` apart and often meet again soon. In 2D, in a periodic box of area `S`, the mean time `T` until
they do is close to `S*log(d_dimer/r_react)/(2π*D) - (d_dimer^2 - r_react^2)/(4D)` with `D` the sum of the two diffusion
coefficients, and two molecules are bound `1/(1 + k_off*T)` of the time. The fraction bound therefore changes with the
diffusion coefficients and with `d_dimer`.

Keep `d_dimer` larger than `r_react` in this model. Otherwise the partners start again at `r_react` itself and touch at once,
so pairs hardly ever come apart, whatever `k_off` is. `simulate` warns.

**A binding rate**, `k_bind`: two molecules within `r_react` pair at the rate `k_bind`, and the partners of a broken pair start
along the bond, as far apart as two molecules placed at random within `r_react`. Each move then has its reverse, as at
chemical equilibrium (detailed balance), and in a periodic box the fraction bound does not depend on the diffusion
coefficients, `d_dimer` or `dt`, as long as at least one of two molecules moves. It follows from

`K = k_bind * A / k_off`, with `A = π*r_react^2` in 2D and `4/3*π*r_react^3` in 3D.

Two molecules in a box of area (or volume) `S` are bound `K/(K + S)` of the time. For many molecules at the density `ρ`, the
density of free ones `f` solves `f + K*f^2 = ρ`, and the fraction bound is `1 - f/ρ`. To ask for a given fraction bound,
choose `k_off` for the lifetime of a pair, and `k_bind` from `K`:

```julia
# half of the molecules bound at 1 molecule per μm²: f = 0.5, so K = (ρ - f)/f^2 = 2 μm²
r_react, k_off = 0.01, 0.2
params = DiffusionSMLMConfig(density=1.0, r_react=r_react, k_off=k_off, k_bind=2 * k_off / (π * r_react^2))
```

Walls (`boundary = "reflecting"`) change the fraction bound a little: a molecule near one has less room within `r_react`, and a
bond cannot reach through it. In a box 1 μm wide with `r_react` = 0.04 μm the first makes 0.491 of 0.500, and a bond of
0.05 μm makes that 0.485 to 0.489. Neither changes with `dt`, and both shrink as the box grows.

For molecules that never pair, set `r_react = 0`; pairs given at the start stay until they break. A tiny radius is not a way
to say never. Through 0.7.3 it worked as one, because the meetings were missed, but in 2D the rate at which molecules meet falls
only with the logarithm of the radius: at 0.1 nm it is still about half of that at 10 nm in a box 10 μm wide. `simulate` warns
when `r_react` is above 0 and below 1 nm.

## Simulation Parameters

The `DiffusionSMLMConfig` structure allows you to customize various aspects of the simulation:

```julia
# More complex simulation
params = DiffusionSMLMConfig(
    density = 2.0,           # Higher density
    box_size = 12.0,         # Larger area
    diff_monomer = 0.2,      # Faster monomer diffusion
    diff_dimer = 0.08,       # Faster dimer diffusion
    diff_dimer_rot = 1.0,    # Faster rotational diffusion
    k_off = 0.05,            # Slower dissociation (more stable dimers)
    r_react = 0.05,          # Larger reaction radius
    d_dimer = 0.08,          # Larger dimer separation
    dt = 0.005,              # Smaller time step
    t_max = 5.0,             # Shorter simulation
    ndims = 2,               # 2D simulation (default)
    boundary = "periodic",   # Periodic boundaries (default)
    camera_framerate = 20.0, # Camera frames per second
    camera_exposure = 0.04   # Camera exposure time
)
```

`dt` is the physics step and also sets the sub-steps per frame (motion blur):
`camera_exposure` and `1/camera_framerate` should be integer multiples of `dt`
(otherwise `simulate` rounds to the nearest step count and warns).
The `γ` argument of `simulate` is the emission rate in photons/s; each of the
`n_sub` records in a frame carries `γ·dt`, so a frame holds `γ·n_sub·dt` photons. That
equals `γ·camera_exposure` when `camera_exposure` is an integer multiple of `dt` and not longer
than the frame period `1/camera_framerate`; otherwise `n_sub = round(camera_exposure/dt)`
(at least 1), capped at the number of steps in the frame period, with a warning. Without `γ`, a new molecule's records carry 1000 photons each (γ = 1000/dt,
0.7's default; 0.8.0 will change the default to a fixed rate). The `photons` keyword is
deprecated (γ = photons/dt) and is removed in 0.8.0.

To continue a run, pass the end state it returned: `simulate(params; starting_conditions=info.end_state)`.
`info.end_state` is a `DiffusionState`: one emitter per molecule where the run ended (at the start of
the frame after the last), each molecule's own diffusion coefficient and mobility class, and the step `dt`
at which its photons per record were set. The continued run is the same process as one that never
stopped: with the same random stream, 2n frames give the same records as n frames continued for n more,
except that each returned run numbers its frames from 1 and its times from 0. Frame f and time t of the
continuation are frame n + f and time t_end + t of the uninterrupted run, where n and t_end are the frame
number and timestamp the state's emitters carry. Each molecule keeps its emission rate (at a new `dt` its
photons per record are scaled by the ratio of the steps; an explicit `γ` restamps every molecule to γ·dt)
and the D and class drawn for it from a mixture. A run without a mixture saves no D, and a continuation
gives its molecules what it gives a new molecule. If the continuing `monomer_mobility` no longer has a
molecule's population at its D, the molecule keeps both and `simulate` warns; its class then refers to
the mixture that drew it. The state must match the config's `ndims` and lie in its box. Editing,
filtering or joining the output records does not change the state.

Continuing from the output records, `starting_conditions=smld` or `extract_end_state(smld)`, is
deprecated (one warning per session) and removed in 0.8.0. Until then it works as before: both resume
at the exact end state of an unchanged run. Brightness: a run whose rate was set with `γ` continues at
that rate (each record carries γ·dt at the new `dt`) when every resumed molecule still carries γ·dt at
the saved `dt`, to a relative 1e-6, so a frame's brightness is unchanged as long as the effective
exposure `n_sub·dt` is unchanged; a new `dt` that changes `n_sub·dt` (an exposure that is not a whole
number of steps, or one capped at the frame period) changes the brightness with it. Otherwise (a
default or `photons` source, an SMLD with edited photons, or one of unknown provenance) each molecule
keeps its photons per record, as in 0.7.1, with a warning when a γ rate could not be kept. D: a track
keeps its saved D and mobility class (drawn from a `monomer_mobility` mixture) when the run saved one
for it, also in a filtered, time-cut or edited subset, with a warning when the new mixture differs from
the run's; every other track draws from the new mixture or uses `diff_monomer` at run time, which is
never saved, so a later change applies (such a track has no entry in `metadata["monomer_D"]`).
Continuation assumes the SMLD comes from one simulation run, or a filtered subset of one; continuing a
concatenation of different runs is unsupported, and the γ check cannot detect a molecule from another
run that happens to carry γ·dt. A concatenation or merge (SMLMData's `cat_smld` and `merge_smld` mark
it in the metadata) or, as a backstop, a last frame holding two records of one track at the same
timestamp, which no single run produces, is taken as unknown provenance: no γ, rate source or saved D
is carried, with one warning. One limitation: an SMLD that was filtered or edited resumes from each track's latest record in
its last frame, which is not the exact end state and carries no per-molecule history beyond that record
(blinking, bleaching or brightness-jitter state is not rebuilt). `extract_final_state` is deprecated.
The full continuation rule is in [Placement and Continuation Rules](rules.md).

Monomers can be given a mixture of mobility populations with
`monomer_mobility = [(0.85, 0.0), (0.05, 0.08), (0.10, 0.38)]` (entries are
`(fraction, D)`); the drawn coefficient per molecule is stored in
`smld.metadata["monomer_D"]`. `frame_dimer_truth(smld)` returns per-frame, per-molecule
dimer ground truth; its `mixed` field is `true` when exactly one of a molecule and its partner is
immobile (monomer D = 0).

A bound pair diffuses with `diff_dimer` by default (`pair_mobility = :fixed`, the 0.7 behaviour).
With `pair_mobility = :min` a pair moves at `min(D1, D2) × diff_dimer/diff_monomer`, where `D1`, `D2`
are its partners' monomer D, so two partners at `diff_monomer` move at `diff_dimer` (as under `:fixed`)
and a pair with an immobile partner (D = 0) does not move or rotate while bound: the immobile partner
keeps its position when the pair forms, and the mobile partner is placed `d_dimer` from it (in a
reflecting box, mirrored across the immobile partner on each axis it would leave, so the bond keeps its
length; if some axis fits neither way, possible only when `box_size < 2·d_dimer`, it keeps its
position). With `diff_dimer = 0` a `:min` pair does not rotate, while a `:fixed` pair still rotates
with `diff_dimer_rot`.

In a reflecting box a mobile pair (either setting) is a rigid body: when an end would leave the box at
formation, both partners move to `d_dimer/2` either side of their midpoint, shifted inward just enough
to fit, and while bound the pair's center folds off the walls moved in by each end's half-extent as
often as it crosses them, so both partners stay inside the box at `d_dimer` apart. When
`box_size < d_dimer` each partner is reflected on its own, as often as it crosses a wall. Under periodic boundaries (the
default) a bound pair moves from its partner's minimum image, so a pair straddling the boundary moves by
one step, and a pair forms from its partner's minimum image too (two monomers within `r_react` across the edge form a pair, which 0.7.1 never did), with each partner wrapped into the box on the formation step. Under the default `:fixed`, forming a pair places both partners `d_dimer` apart about their
midpoint and a bound pair moves with `diff_dimer` and rotates with `diff_dimer_rot`, even when a member
is immobile (a D = 0 population); `simulate` warns once per run when a step moves an immobile member,
recorded by the camera or not, and `pair_mobility = :min` keeps such a pair in place.

With a finite `k_bind`, the partners of a broken pair start along the bond at a random distance within `r_react`: about the pair's midpoint, or, under `:min`, from the partner that does not move. The rest of this paragraph is about `k_bind = Inf`. On dissociation the partners are placed at least `r_react` apart along the pair axis (the minimum-image distance under periodic boundaries), so a pair does not re-form at once only because `d_dimer < r_react`; a mobile partner can still diffuse back and re-form (geminate re-encounter). Under `pair_mobility = :min` an immobile partner stays put and the other is placed from it, mirrored across it on each axis it would leave a reflecting box. Otherwise, including every pair under `:fixed`, both partners move apart about their midpoint, shifted inward just enough to fit a reflecting box or wrapped under periodic boundaries; under `:fixed` this moves an immobile partner, and `simulate` counts it toward its one warning per run. Partners already `r_react` or more apart (by minimum image, computed in Float64 from their stored coordinates) keep their positions. That is every pair bound at `d_dimer` when `d_dimer` exceeds `r_react` by more than coordinate rounding and the box is at least `2·d_dimer`; in a smaller box a pair can be closer than `d_dimer` (a reflecting anchored formation that kept its separation, or a periodic bond whose minimum image is shorter), and one closer than `r_react` moves at the split.
The one exception to "an immobile partner stays put" under `:min`: when both partners are immobile, the one with the higher `track_id` is moved, because a pair closer than `r_react` must be separated to `r_react` and neither partner could otherwise ever move apart. When the placement cannot fit along the pair's axis (placed from an immobile partner, some axis fits neither way, possible only when `box_size` is under twice the separation; about their midpoint, some component of the separation along the axis exceeds `box_size`, or `box_size/2` under periodic boundaries), the partners stay where they are (the 0.7.1 behaviour), and `simulate` warns once per run. The separation is `r_react` plus a margin that survives rounding to the coordinate type. Each clause of pair placement, dissociation and continuation is stated in [Placement and Continuation Rules](rules.md).


## Microscope Image Generation

The diffusion simulation can be converted into realistic microscope images using point spread function models.

### Creating Images from Simulation Data

```julia
# simulate builds the camera, the fewest 100nm pixels that cover the box
# (pass camera=... to use your own; smld.camera is the one used)

# Set up PSF (Gaussian with 150nm width)
using MicroscopePSFs
psf = MicroscopePSFs.GaussianPSF(0.15)  # 150nm PSF width

# Photons come from the simulation, not gen_images: γ (photons/s) = 1000/dt gives 1000 photons per record
smld, info = simulate(params; γ=1000.0/params.dt)

# Generate images
image_stack, img_info = gen_images(smld, psf;
    bg=5.0,
    poisson_noise=true
)
```

## Analyzing Results

### Extracting Dimers

To focus on the behavior of dimers, you can extract only the molecules in dimer state:

```julia
# Extract dimers from the full simulation
dimer_smld = get_dimers(smld)
```

### Analyzing Dimer Formation

To quantify the formation of dimers over time:

`analyze_dimer_fraction` returns the exposure-averaged fraction of molecules bound, in [0, 1]. For
each molecule and frame, it counts the fraction of records with `state == :dimer`, then averages
over molecules. Only `frame`, `track_id`, and `state` are needed, and record order does not affect
the result. Molecules of different datasets are told apart, so several runs joined with
`merge_smld(...; adjust_datasets=true)` of SMLMData can be analyzed together, here and below. The
parts of a continued run can also be joined one after the other with `adjust_frames=true`: the
fraction is then that of the run in one piece. The lifetime needs times, which start at 0 again in
each part, so it takes only parts joined with `adjust_datasets=true`. Through 0.7.3
`analyze_dimer_fraction` counted sub-step records divided by two, making the result depend on the
number of sub-steps and allowing values above 1; with one record per molecule it returned half the
bound fraction.

```julia
# Calculate fraction of molecules in dimer state
frames, dimer_fractions = analyze_dimer_fraction(smld)

# Plot dimer formation over time
using CairoMakie
fig = Figure()
ax = Axis(fig[1, 1],
    xlabel="Frame",
    ylabel="Fraction of molecules in dimers",
    title="Dimer formation dynamics"
)
lines!(ax, frames, dimer_fractions)
fig
```

### Analyzing Dimer Lifetimes

`analyze_dimer_lifetime(smld)` returns the censored maximum-likelihood mean lifetime in seconds:
`τ̂ = total bound time (unfinished intervals included) / number of observed breaks`.
It is the lifetime of what the records show. Partners that break and meet again before the next record count as one
unbroken interval, and a break is seen only at the next record, so the result is longer than `1/k_off`: 1.2 times at the default settings with a
record in every step, 3.3 times with `r_react` = 0.04 μm.

A bound interval starts at its first `:dimer` record. It ends at the first following
`:monomer` record, counting one break, or at the track's last record if unfinished,
counting no break. Durations use timestamp differences when available; otherwise they use
frame differences divided by `camera_framerate`. No bound time returns `0.0`; positive bound
time with no observed break returns `Inf`, because the estimate diverges. When exposure is
shorter than the frame period, a break during the gap appears at the next frame's first record.

Through 0.7.3 a dimer still bound at the end counted as lifetime 0; the first 0.7.4 work
averaged only completed intervals, which is still biased low.

For simulation output, the result does not depend on record order: each track is sorted
stably by `(frame, timestamp)`. Records without timestamps are sorted by frame only, and
equal sort keys retain their input order. Through 0.7.3 sub-step records within a frame kept
their input order, so reversing or shuffling simulation output could change the lifetime.

```julia
lifetime = analyze_dimer_lifetime(smld)
```

## Emitter Types

The diffusion module introduces specialized emitter types:

- `DiffusingEmitter2D`: 2D emitter with state information (monomer/dimer)
- `DiffusingEmitter3D`: 3D emitter with state information (monomer/dimer)

These types include additional properties:
- `timestamp`: Actual simulation time
- `state`: Molecular state (`:monomer` or `:dimer`)
- `partner_id`: ID of linked molecule (for dimers)

