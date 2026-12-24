```@meta
CurrentModule = SMLMSim
```

# Diffusion in a Landscape

Molecules in a membrane do not always move freely: a structure below it can hinder them, slow them down or hold them for a while.
A [`Landscape`](@ref) gives `simulate` such a structure. It has three parts, each optional:

| Part | What a molecule feels |
|:---|:---|
| [`LineBarriers`](@ref) | lines that it crosses only now and then, by their permeability |
| [`MobilityMap`](@ref) | a diffusion coefficient that depends on the place |
| [`LineBinding`](@ref) | lines near which it binds, at one rate, and comes off, at another |

It works in 2D, for molecules that do not pair (`r_react = 0`).

```@example landscape
using SMLMSim, Random
Random.seed!(1)

# a square lattice of lines, 0.5 μm apart, in a box of 5 μm; each line is ((x1, y1), (x2, y2)) in μm
at = 0.25:0.5:5
lines = vcat([((x, 0.0), (x, 5.0)) for x in at], [((0.0, y), (5.0, y)) for y in at])

landscape = Landscape(
    barriers=LineBarriers(lines; permeability=0.2),                                        # μm/s
    mobility=MobilityMap((x, y) -> hypot(x - 2.5, y - 2.5) < 1 ? 0.5 : 1.0, 5.0),          # half the mobility near the center
    binding=LineBinding(lines; distance=0.02, k_on=20.0, k_off=5.0)                        # μm, 1/s, 1/s
)

params = DiffusionSMLMConfig(box_size=5.0, density=10.0, diff_monomer=0.1, r_react=0.0,
                             dt=0.005, t_max=1.0, camera_framerate=200.0, camera_exposure=0.005)
smld, info = simulate(params; landscape)

count(e -> e.state == :bound, smld.emitters) / length(smld.emitters)
```

The records are those of any diffusion run: true positions, by `track_id` and `frame`. A molecule held by a line has the state `:bound`,
every other one `:monomer`. The landscape is kept in `smld.metadata["landscape"]`. To continue a run, give the landscape
again with `starting_conditions=info.end_state`.

## Barriers

A barrier has a permeability ``\kappa`` in μm/s. The flow of molecules through it, per length, is ``\kappa`` times the difference of their
density between its two sides. `permeability = 0` is a wall and `Inf` is no barrier.

To choose ``\kappa``, compare it with ``D / L``, where ``L`` is the distance between barriers. Over long times and distances the
molecules diffuse with

```math
D_\text{long} = \frac{D}{1 + D / (\kappa L)}
```

exactly for a square lattice of lines; for other meshes this gives the order of magnitude. Over times much shorter than ``L^2 / D`` most
of them have not met a barrier, and they diffuse with ``D``.

The rate of crossing does not depend on `dt`. For a straight barrier the diffusion equation has an exact solution: a molecule whose free
move of the duration ``\tau`` would end beyond the barrier gets there with the probability

```math
p = 2 \sqrt{\pi}\, q\, \operatorname{erfcx}\!\left(\frac{z}{2\sqrt{D\tau}} + 2q\right), \qquad q = \kappa \sqrt{\tau / D},
```

where ``z`` is the length of the move across the barrier, and is mirrored otherwise. The simulation uses this rule, along straight
moves that can meet several barriers one after the other.

## A mobility that depends on the place

The value of the map where a molecule is multiplies its own diffusion coefficient. The density ``c`` follows

```math
\frac{\partial c}{\partial t} = \nabla \cdot \left( D(x, y)\, \nabla c \right).
```

This is the isothermal (anti-Itô) convention: at equilibrium the density is the same everywhere, also where molecules are slow, and
the average drift ``\nabla D`` is part of it. With the Itô convention, molecules would gather in slow places. If they should
gather, give the reason for it: binding.

Each move is drawn with the largest coefficient of the map, and accepted with the harmonic mean of the coefficient along its path
over that largest one. The flow across layers of different mobility is then right for moves of any length. Nobody enters a place with the
value 0, but a thin wall of such pixels leaks where they touch only at their corners: for walls, use barriers with `permeability = 0`.

## Binding

A free molecule within `distance` of a line binds at the rate `k_on`, stays where it is, and comes off at the rate `k_off`. With ``a``
the share of the area within `distance` of a line, the share of molecules bound at equilibrium is

```math
\frac{K}{1 + K}, \qquad K = a\, \frac{k_\text{on}}{k_\text{off}}.
```

A run starts with all molecules free, so the share bound takes a few times ``1 / (a\,k_\text{on} + k_\text{off})`` to settle, and longer
where barriers keep molecules from the lines.

## Accuracy

Near a structure, and everywhere on a map, a step is cut into moves of at most the size `resolution`, 0.005 μm by default (standard
deviation on each axis). The equilibrium is right at any resolution. The motion is right to the extent that `resolution` is small against
the length of the segments, the space between them, the places that differ on the map and the binding distance. Long-time diffusion
coefficients found, over the exact ones:

| Structure | `resolution` | Found / exact |
|:---|:---|:---|
| Walls 0.4 μm apart with slits of 0.05 μm every 0.2 μm, across | 0.005 | 0.996 ± 0.014 |
| | 0.01 | 0.954 ± 0.014 |
| Stripes of 0.05 μm, mobility 1 and 1/10, across | 0.01 | 1.003 ± 0.013 |
| The same, along | 0.01 | 0.906 ± 0.011 |
| Checkerboard with fields of 0.05 μm, mobility 1 and 1/10 | 0.01 | 0.862 ± 0.008 |
| | 0.005 | 0.888 ± 0.016 |
| Checkerboard with fields of 0.02 μm, mobility 1 and 1/3 | 0.005 | 0.965 ± 0.014 |

So a map with fine and strong contrasts comes out slow by up to 15%, and one with fields 10 or more times as large as `resolution` and
contrasts of 3 by 3% or less. To see what your own structure needs, run it at half the resolution.

Two more things to know:

- On a map, moves are short enough that about 20 of them are accepted in one `dt` in the slowest place, unless that takes more than 1000
  moves. Below 1/50 of the largest mobility, the displacement in one `dt` is therefore no longer normally distributed, though its
  variance is right.
- Where the mobility changes beside a barrier, closer than about twice the `resolution` but not exactly at it, the barrier is crossed at the
  wrong rate: at a contrast of 10, 0.4 to 1.8 times the right one. Put the barrier on the edge of the pixels, or use a finer resolution.

A run takes longer in proportion to ``D / \text{resolution}^2``. Segments that lie on each other count as one barrier, with the smallest
permeability. In a periodic box, a line on the edge `x = 0` and one on `x = box_size` are the same line.
