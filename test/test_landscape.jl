# Diffusion in a landscape: line barriers, a mobility map, binding to lines. Against exact results, on simulated molecules only
using SMLMSim, Random, Statistics, Test
const ID = SMLMSim.InteractionDiffusion
using SMLMSim.InteractionDiffusion: erfcx

settings(; L=1.0, D=0.2, dt=0.01, kw...) = DiffusionSMLMConfig(; box_size=L, diff_monomer=D, dt, r_react=0.0,
                                                               camera_framerate=1 / dt, camera_exposure=dt, kw...)
upright(xs, L) = [((x, 0.0), (x, L)) for x in xs]

# Share of molecules beyond a straight barrier of permeability κ, a time t after they start at the distance a from it
function share_beyond(a, κ, D, t)
    h, r = κ / D, sqrt(D * t)
    v = a / 2r
    return exp(-v^2) * (erfcx(v) - erfcx(v + 2h * r)) / 2
end

# Where `n` molecules that start at x are after `steps` steps
function spread(f, p, x, steps, n)
    return map(1:n) do _
        y = x
        for _ in 1:steps; y = ID._roam(f, y, false, p.diff_monomer * f.mobility.most, p, p.dt)[1]; end
        y
    end
end

# Diffusion coefficient on the two axes, with standard errors, from the growth of the displacement between two times, for
# molecules that start anywhere
function long_time_D(f, p, T1, T2, n)
    L, growth = p.box_size, zeros(n, 2)
    for i in 1:n
        x, u, u1 = (L * rand(), L * rand()), (0.0, 0.0), (0.0, 0.0)
        for k in 1:round(Int, T2 / p.dt)
            y = ID._roam(f, x, false, p.diff_monomer * f.mobility.most, p, p.dt)[1]
            u, x = u .+ (y .- x .- L .* round.((y .- x) ./ L)), y
            k == round(Int, T1 / p.dt) && (u1 = u)
        end
        growth[i, 1], growth[i, 2] = (u .^ 2 .- u1 .^ 2) ./ (2 * (T2 - T1))
    end
    return vec(mean(growth; dims=1)), vec(std(growth; dims=1)) ./ sqrt(n)
end

@testset "landscape" begin
    @testset "one barrier: the exact share beyond it, whatever the step" begin
        Random.seed!(71)
        n = 30_000
        for (κ, D, t, a) in ((0.5, 0.1, 0.05, 0.03), (5.0, 0.1, 0.05, 0.03), (0.2, 0.5, 0.02, 0.01)),
            (steps, resolution) in ((1, 0.01), (10, 0.01), (1, 1.0))
            p = settings(; L=2.0, D, dt=t / steps)
            f = ID.LandscapeField(Landscape(; barriers=LineBarriers(upright([1.0], 2.0); permeability=κ), resolution), p)
            expected = share_beyond(a, κ, D, t)
            found = mean(y -> 1 < y[1] < 1.9, spread(f, p, (1 - a, 0.7), steps, n))
            @test abs(found - expected) < 4.5 * sqrt(expected * (1 - expected) / n)
        end
    end

    @testset "barriers on each other count as one, and one on the edge of a reflecting box does nothing" begin
        Random.seed!(77)
        n, κ, D, t, a = 20_000, 2.0, 0.2, 0.02, 0.03
        p = settings(; L=2.0, D, dt=t)
        part(y1, y2) = ((1.0, y1), (1.0, y2))
        line = part(0.0, 2.0)
        for (segments, permeability) in (([line, line, reverse(line)], κ), ([part(0.0, 1.2), part(0.5, 2.0)], κ), ([line, part(0.3, 1.9)], [κ, 50.0]),
                                         ([part(0.0, 0.7), part(0.7, 2.0)], κ))
            f = ID.LandscapeField(Landscape(barriers=LineBarriers(segments; permeability), resolution=0.01), p)
            expected = share_beyond(a, κ, D, t)
            @test abs(mean(y -> 1 < y[1] < 1.9, spread(f, p, (1 - a, 0.7), 1, n)) - expected) < 4.5 * sqrt(expected * (1 - expected) / n)
        end
        # the edges x = 0 and x = 2 of a periodic box are one line
        f = ID.LandscapeField(Landscape(barriers=LineBarriers(upright([0.0, 2.0], 2.0); permeability=κ), resolution=0.01), p)
        expected = share_beyond(a, κ, D, t)
        @test abs(mean(y -> y[1] > 1, spread(f, p, (a, 0.7), 1, n)) - expected) < 4.5 * sqrt(expected * (1 - expected) / n)
        # walls all around a reflecting box: molecules at one of them move as without it
        p = settings(; L=2.0, D, dt=t, boundary="reflecting")
        f = ID.LandscapeField(Landscape(barriers=LineBarriers([upright([0.0, 2.0], 2.0); [((0.0, y), (2.0, y)) for y in (0.0, 2.0)]]; permeability=0),
                                        resolution=0.01), p)
        ends = spread(f, p, (0.0, 1.0), 1, n)
        @test mean(y -> y[1]^2, ends) ≈ 2D * t rtol = 4.5 * sqrt(2 / n)
        @test mean(y -> (y[2] - 1)^2, ends) ≈ 2D * t rtol = 4.5 * sqrt(2 / n)
    end

    @testset "closed walls hold, at sharp corners too" begin
        Random.seed!(72)
        star = [(1.0, 1.0) .+ (isodd(i) ? 0.8 : 0.2) .* (cospi(i / 7), sinpi(i / 7)) for i in 1:14]
        inside(x) = isodd(count(1:14) do i
            a, b = star[i], star[mod1(i + 1, 14)]
            (a[2] > x[2]) != (b[2] > x[2]) && x[1] < (b[1] - a[1]) * (x[2] - a[2]) / (b[2] - a[2]) + a[1]
        end)
        barriers = LineBarriers([(star[i], star[mod1(i + 1, 14)]) for i in 1:14]; permeability=0)
        for mobility in (nothing, MobilityMap((x, y) -> 0.6 + 0.4sin(20x) * cos(17y), 2.0)), boundary in ("periodic", "reflecting")
            p = settings(; L=2.0, D=0.5, dt=0.02, boundary)
            f = ID.LandscapeField(Landscape(; barriers, mobility, resolution=0.01), p)
            for _ in 1:200
                x = (2rand(), 2rand())
                @test all(y -> inside(y) == inside(x) && all(c -> 0 <= c <= 2, y), spread(f, p, x, 20, 1))
            end
        end
    end

    @testset "layers: harmonic mean across, arithmetic mean along; barriers on their edges add" begin
        Random.seed!(73)
        w, D = 0.1, 0.2
        layers(r) = MobilityMap((x, y) -> isodd(floor(Int, x / w)) ? 1.0 : 1 / r, 1.0; pixel_size=w)
        for (r, κ) in ((4.0, Inf), (4.0, 5.0))
            f = ID.LandscapeField(Landscape(mobility=layers(r), barriers=LineBarriers(upright(0:w:0.95, 1.0); permeability=κ),
                                            resolution=0.02), settings(; D))
            (across, along), errors = long_time_D(f, settings(; D), 0.2, 0.6, 5000)
            @test abs(across - w / (w * (1 + r) / 2D + 1 / κ)) < 4.5errors[1]
            @test along ≈ D * (1 + 1 / r) / 2 rtol = 0.15       # a little low at sharp changes: at most in proportion to the resolution
            @test errors[1] / across < 0.03
        end
    end

    @testset "equilibrium: free molecules are spread evenly, and the share bound is K/(1+K)" begin
        Random.seed!(74)
        lines = [(a = (rand(), rand()); t = 2π * rand(); (a, a .+ 0.25 .* (cos(t), sin(t)))) for _ in 1:40]
        distance, k_on, k_off, n = 0.03, 30.0, 20.0, 12_000
        for mobility in (nothing, MobilityMap(rand([0.1, 0.4, 1.0], 20, 20); pixel_size=0.05)), boundary in ("periodic", "reflecting")
            p = settings(; D=0.3, dt=0.02, boundary)
            f = ID.LandscapeField(Landscape(; barriers=LineBarriers(lines; permeability=0.3), mobility, resolution=0.01,
                                            binding=LineBinding(lines; distance, k_on, k_off)), p)
            near(x) = ID._within(f.sites, x, distance)
            zone = count(near, ((i - 0.5, j - 0.5) ./ 700 for i in 1:700, j in 1:700)) / 700^2
            share = (K = zone * k_on / k_off; K / (1 + K))
            ends = map(1:n) do _        # start at equilibrium: it must stay
                bound, x = rand() < share, (rand(), rand())
                while bound && !near(x); x = (rand(), rand()); end
                for _ in 1:4; x, bound = ID._roam(f, x, bound, 0.3 * f.mobility.most, p, 0.02); end
                x, bound
            end
            free = [x for (x, bound) in ends if !bound]
            off(found, q, m) = (found - q) / sqrt(q * (1 - q) / m)
            @test abs(off(count(last, ends) / n, share, n)) < 4.5
            @test all(near(x) for (x, bound) in ends if bound)
            @test abs(off(mean(near, free), zone, length(free))) < 4.5
            mobility === nothing || for v in (0.1, 0.4, 1.0)
                @test abs(off(mean(x -> ID._share(f.mobility, x, p) == v, free), mean(==(v), mobility.values), length(free))) < 4.5
            end
            cells = [count(x -> i - 1 <= 10x[1] < i && j - 1 <= 10x[2] < j, free) for i in 1:10, j in 1:10]
            @test sum(abs2, cells .- length(free) / 100) / (length(free) / 100) < 99 + 4.5 * sqrt(2 * 99)
        end
    end

    @testset "slow and closed places of a map" begin
        Random.seed!(78)
        # a slow place diffuses and does not jump: every step moves the molecule, with the kurtosis of a normal distribution
        p = settings(; D=0.05, dt=0.002)
        f = ID.LandscapeField(Landscape(mobility=MobilityMap((x, y) -> x < 0.9 ? 0.1 : 1.0, 1.0; pixel_size=0.1)), p)
        moved = [y[1] - 0.45 for y in spread(f, p, (0.45, 0.5), 1, 20_000)]
        @test !any(iszero, moved)
        @test mean(abs2, moved) ≈ 2 * 0.005 * 0.002 rtol = 0.05
        @test mean(x -> x^4, moved) / mean(abs2, moved)^2 ≈ 3 atol = 0.4
        # nobody gets into a place with the value 0, nor out of it
        f = ID.LandscapeField(Landscape(mobility=MobilityMap((x, y) -> 0.3 < x < 0.6 ? 0.0 : 1.0, 1.0; pixel_size=0.1), resolution=0.01), settings())
        for x in (0.25, 0.45, 0.65)
            ends = spread(f, settings(), (x, 0.5), 3, 300)
            @test all(y -> (0.3 < y[1] < 0.6) == (0.3 < x < 0.6), ends)
            @test any(y -> y != (x, 0.5), ends) == !(0.3 < x < 0.6)
        end
        @test ID._between(0.7, nextfloat(0.7)) ≈ 0.7
        @test ID._between(0.2, 0.8) ≈ 0.16 * log(4) / 0.6
    end

    @testset "a run: states, continuation, and nothing changed by what has no effect" begin
        lines = upright(0.25:0.5:3, 3.0)
        p = settings(; L=3.0, dt=0.01, t_max=0.5, density=20.0, monomer_mobility=[(0.3, 0.0), (0.7, 0.2)])
        same(a, b) = all(k -> getfield.(a.emitters, k) == getfield.(b.emitters, k), (:x, :y, :state, :track_id, :frame, :timestamp, :photons))
        for boundary in ("periodic", "reflecting")
            p.boundary = boundary
            nothing_there = Landscape(barriers=LineBarriers(lines; permeability=Inf), mobility=MobilityMap(ones(30, 30); pixel_size=0.1),
                                      binding=LineBinding(lines; distance=0.1, k_on=0, k_off=1))
            free, a, b = map((nothing, Landscape(), nothing_there)) do landscape
                Random.seed!(75)
                simulate(p; landscape)[1]
            end
            @test same(free, a) && same(free, b)
        end

        landscape = Landscape(barriers=LineBarriers(lines; permeability=0.5), binding=LineBinding(lines; distance=0.1, k_on=50, k_off=20))
        Random.seed!(76)
        whole, _ = simulate(p; landscape)
        @test Set(e.state for e in whole.emitters) == Set((:monomer, :bound))
        @test whole.metadata["landscape"] === landscape
        held = [(a, b) for (a, b) in zip(whole.emitters, whole.emitters[181:end]) if a.track_id == b.track_id && a.state == b.state == :bound]
        @test mean((a.x, a.y) == (b.x, b.y) for (a, b) in held) > 0.8       # a few came off and bound again in between
        # two halves are the whole
        p.t_max = 0.25
        Random.seed!(76)
        first_half, info = simulate(p; landscape)
        second_half, _ = simulate(p; landscape, starting_conditions=info.end_state)
        @test [(e.x, e.y, e.state) for e in [first_half.emitters; second_half.emitters]] == [(e.x, e.y, e.state) for e in whole.emitters]
        @test any(e -> e.state == :bound, info.end_state.emitters)
        # what the lines held is free where nothing binds, and comes off where nothing binds any more
        for other in (nothing, Landscape(), Landscape(barriers=landscape.barriers))
            after, _ = simulate(p; landscape=other, starting_conditions=info.end_state)
            @test all(e -> e.state == :monomer, after.emitters)
        end
        _, last = simulate(p; landscape=Landscape(binding=LineBinding(lines; distance=0.1, k_on=0, k_off=40)), starting_conditions=info.end_state)
        @test count(e -> e.state == :bound, last.end_state.emitters) <= 1     # exp(-10) of them
    end

    @testset "settings" begin
        line = [((0.0, 0.0), (1.0, 1.0))]
        barriers = LineBarriers(line; permeability=1)
        @test LineBarriers([[[0, 0], [1, 1]]]; permeability=[1]).segments == barriers.segments
        @test_throws "permeability" LineBarriers(line; permeability=-1)
        @test_throws "permeability" LineBarriers(line; permeability=NaN)
        @test_throws "one for each segment" LineBarriers(line; permeability=[1.0, 2.0])
        @test_throws "(x, y)" LineBarriers([((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))]; permeability=1)
        @test_throws "finite" LineBarriers([((0.0, NaN), (1.0, 1.0))]; permeability=1)
        @test_throws "not negative" MobilityMap([1.0 -0.1]; pixel_size=0.1)
        @test_throws "pixel_size" MobilityMap(ones(2, 2); pixel_size=0)
        @test_throws "distance" LineBinding(line; distance=0, k_on=1, k_off=1)
        @test_throws "k_off" LineBinding(line; distance=0.1, k_on=1, k_off=-1)
        @test_throws "resolution" Landscape(; barriers, resolution=0)
        far = [((1000.0, 200.0), (1500.0, 900.0)); line]
        for l in (Landscape(barriers=LineBarriers(far; permeability=1)), Landscape(binding=LineBinding(far; distance=0.1, k_on=1, k_off=1)))
            @test_logs (:warn, r"1 of the 2 segments") match_mode=:any simulate(settings(t_max=0.02); landscape=l)
        end
        # the first index of a map goes along y, the second along x
        map = MobilityMap((x, y) -> x + 10y, 1.0; pixel_size=0.5)
        @test map.values == [2.75 3.25; 7.75 8.25]
        @test map.values ./ 8.25 == [ID._share(ID.MobilityCells(map, settings()), (x, y), settings()) for y in (0.1, 0.9), x in (0.1, 0.9)]
        @test repr(barriers) == "LineBarriers(1 segments)"

        @test_throws "less than the box" simulate(settings(L=2.0); landscape=Landscape(mobility=MobilityMap(ones(19, 20) .* (1:19); pixel_size=0.1)))
        landscape = Landscape(; barriers)
        @test_throws "2D" simulate(settings(ndims=3); landscape)
        @test_throws "r_react = 0" simulate(DiffusionSMLMConfig(); landscape)
        molecule(T, state, partner) = DiffusingEmitter2D{T}(0.5, 0.5, 100, 0, 1, 1, state == :dimer ? 3 - partner : 1, state, partner)
        @test_throws "pairs" simulate(settings(); landscape, starting_conditions=[molecule(Float64, :dimer, 2), molecule(Float64, :dimer, 1)])
        @test_throws "Float64" simulate(settings(); landscape, starting_conditions=[molecule(Float32, :monomer, nothing)])

        # a step has one type and allocates nothing
        p = settings()
        f = ID.LandscapeField(Landscape(; barriers, mobility=map, binding=LineBinding(line; distance=0.1, k_on=1, k_off=1)), p)
        @test @inferred(ID._roam(f, (0.5, 0.5), false, 0.1, p, 0.01)) isa Tuple{NTuple{2,Float64},Bool}
        step(f, p) = ID._roam(f, (0.5, 0.5), false, 0.1, p, 0.01)
        step(f, p)
        @test @allocated(step(f, p)) <= 64
    end
end
