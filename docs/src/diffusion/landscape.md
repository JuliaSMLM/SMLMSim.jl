```@meta
CurrentModule = SMLMSim
```

# Diffusion in a Landscape

Molecules in a membrane do not always move freely: a structure below it can hinder them, slow them down, gather them or hold them for a while.
A [`Landscape`](@ref) gives `simulate` such a structure. It has four parts, each optional:

| Part | What a molecule feels |
|:---|:---|
| [`LineBarriers`](@ref) | lines that it crosses only now and then, by their permeability |
| [`MobilityMap`](@ref) | a diffusion coefficient that depends on the place |
| [`DensityMap`](@ref) | a relative density that it keeps to at equilibrium |
| [`LineBinding`](@ref) | lines near which it binds, at one rate, and comes off, at another |

It works in 2D. With barriers or binding, molecules must not pair (`r_react = 0`); on the two maps they can.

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
gather, say so: with a density map, or with binding.

Each move is drawn with the largest coefficient of the map, and accepted with the harmonic mean of the coefficient along its path
over that largest one. The flow across layers of different mobility is then right for moves of any length. Nobody enters a place with the
value 0, but a thin wall of such pixels leaks where they touch only at their corners: for walls, use barriers with `permeability = 0`. A run
whose molecules pair refuses a map with zeros, since a bond that forms or breaks could put a molecule where it can never leave.

## A density that lasts

A [`DensityMap`](@ref) ``\rho(x, y)`` gives the relative density of free molecules at equilibrium. Only ratios count: twice the map is the same
map. Molecules feel it as a force, that of the potential ``-kT \ln \rho``, and their density ``c`` follows the Smoluchowski equation

```math
\frac{\partial c}{\partial t} = \nabla \cdot \left( D \rho\, \nabla \frac{c}{\rho} \right)
= \nabla \cdot \left( D \left( \nabla c - c\, \nabla \ln \rho \right) \right).
```

```@example landscape
# two places that gather molecules, one of them slow
bump(x, y, x0, y0) = exp(-((x - x0)^2 + (y - y0)^2) / (2 * 0.4^2))
gathered = Landscape(
    density=DensityMap((x, y) -> 1 + 5 * bump(x, y, 1.5, 2.5) + 5 * bump(x, y, 3.5, 2.5), 5.0),
    mobility=MobilityMap((x, y) -> 1 - 0.8 * bump(x, y, 3.5, 2.5), 5.0)
)
smld, info = simulate(params; landscape=gathered)

# records per area within 0.4 μm of each of the two, over the mean of the box
near(x0) = count(e -> hypot(e.x - x0, e.y - 2.5) < 0.4, smld.emitters) / (π * 0.4^2) / (length(smld.emitters) / 25)
near(1.5), near(3.5)
```

Each molecule comes and goes, and the pattern stays. A new run starts its molecules at random places drawn from the map, so at
equilibrium. With `starting_conditions` they start where these put them, and come to the map in the time it takes them to
diffuse from one crowded place to the next, which is long where the mobility is low.

**With a mobility map.** The two are independent. The density map alone sets where molecules are at equilibrium, the mobility map how fast
they move there: the drift ``D \nabla \ln \rho + \nabla D`` holds both parts. Over times too short to notice the map, the mean squared displacement is
``4 D t`` with the ``D`` of the place. Over long times molecules diffuse more slowly than that, since each crowded place holds them for a while: across layers, with
``1 / (\langle \rho \rangle \langle 1 / (D \rho) \rangle)``.

**Jumps and zeros.** The map is constant within a pixel and jumps to the next, and the density at equilibrium does the same. A jump
is not a barrier: molecules cross it in both directions, less often toward the lower side, in the ratio of the densities. Where the map is
0 no molecule enters. One that is put there by `starting_conditions` diffuses freely until it leaves, and does not come back. As with the mobility, a
thin wall of zeros leaks where its pixels touch only at their corners.

**With barriers.** They slow the exchange and leave the equilibrium as it is. Where the density jumps exactly at a barrier, the flow is ``\kappa``
times ``\min(\rho_1, \rho_2)\,(c_1 / \rho_1 - c_2 / \rho_2)``: from the side of the lower density molecules pass as through any barrier, from the other
less often, in the ratio of the densities.

**With binding.** The free molecules keep to the map. Those held by a line come on top, so near lines there are more molecules in all than the
map says.

**Pairs.** Each molecule of a pair feels the map as it does alone, so a pair is held in crowded places twice as strongly. With a finite
`k_bind`, the density of pairs at equilibrium goes with the product of the map at the two, nearly ``\rho^2``, and the free molecules stay on the
map, whatever the rates and the mobility are. All molecules together, free and paired, are then more unevenly spread than the map. With `k_bind = Inf`,
the default, molecules pair as often as they meet, which is more often where they are fast, while pairs break equally often everywhere. That is not an equilibrium
(it lacks detailed balance): pairs collect in fast places, and free molecules in slow ones. In one example, with an even density and a mobility that differs by 10, there were 6 times as many
pairs in the fast half of a box as in the slow half, and 1.3 times as many free molecules in the slow half. So on maps, give a finite `k_bind`. A pair moves and turns with its own coefficients times the mobility at its center. Whether two molecules
pair depends on the distance between them and not on what the maps are between them, and forming or breaking a bond moves them without
regard to the map: it should change little over `r_react` and `d_dimer`.

## Binding

A free molecule within `distance` of a line binds at the rate `k_on`, stays where it is, and comes off at the rate `k_off`. With ``a``
the share of the area within `distance` of a line, the share of molecules bound at equilibrium is

```math
\frac{K}{1 + K}, \qquad K = a\, \frac{k_\text{on}}{k_\text{off}}.
```

With a density map, ``a`` is the share of the free molecules there: the sum of the map within `distance` of a line, over its sum in the box.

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
| Stripes of 0.1 μm, density 1 and 10, across | 0.02 | 0.956 ± 0.009 |
| | 0.01 | 0.989 ± 0.010 |
| The same, along | 0.02 | 0.887 ± 0.008 |
| | 0.01 | 0.942 ± 0.009 |
| Stripes of 0.1 μm, density 1 and 100, across | 0.01 | 0.972 ± 0.019 |
| The same, along | 0.01 | 0.921 ± 0.015 |
| A smooth wave of the density, period 0.4 μm, 1 to 10, across | 0.02 | 0.981 ± 0.010 |
| The same, along | 0.02 | 0.999 ± 0.009 |

So a map with fine and strong contrasts comes out slow by up to 15%, and one with fields 10 or more times as large as `resolution` and
contrasts of 3 by 3% or less. On a smooth density map, where the steps between pixels stay below a factor of 1.5, it is 2% or less. To see what your own structure needs, run it at half the resolution.

**The time step.** None of this depends on `dt`, which can be as long as the frames allow: a step is cut into moves of the size `resolution`. Only the
events of pairs are found within a step, along the path of these moves, and they do not depend on `dt` either. They depend a little on `resolution`: with
`r_react = 0.01` μm, two molecules met 3 to 4% less often than without a map at a resolution of 0.005 μm, and 4 to 7% less often at 0.02 μm.

Two more things to know:

- On a map, moves are short enough that about 20 of them are accepted in one `dt` in the slowest place, unless that takes more than 1000
  moves. Below 1/50 of the largest mobility, or 1/25 with a density map, the displacement in one `dt` is therefore no longer normally distributed, though its
  variance is right. A run takes as long as its slowest place asks for: a mobility map with a higher minimum is faster.
- Where the mobility changes beside a barrier, closer than about twice the `resolution` but not exactly at it, the barrier is crossed at the
  wrong rate: at a contrast of 10, 0.4 to 1.8 times the right one. Put the barrier on the edge of the pixels, or use a finer resolution.

A run takes longer in proportion to ``D / \text{resolution}^2``. Segments that lie on each other count as one barrier, with the smallest
permeability. In a periodic box, a line on the edge `x = 0` and one on `x = box_size` are the same line.
