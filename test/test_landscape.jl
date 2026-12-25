# Diffusion in a landscape: line barriers, a mobility map, a density map, binding to lines. Against exact results, on simulated molecules only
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
        for (a, b, cap) in ((0.2, 0.8, 0.5), (0.8, 0.2, 0.1), (0.3, 0.3, 1.0), (0.2, 0.8, 0.9))
            @test ID._between(a, b, cap) ≈ mean(min(1 / (u / a + (1 - u) / b), cap) for u in 0.0005:0.001:1) rtol = 1e-5
        end
        @test ID._between(0.0, 0.8, 0.5) == 0
    end

    # chi^2 of the counts of places in the pixels (0.1 μm, box of 1 μm) of a density map, as a number of standard deviations
    function misfit(xs, ρ)
        found, expected = zeros(10, 10), length(xs) .* ρ ./ sum(ρ)
        for x in xs; found[min(10, 1 + floor(Int, 10x[2])), min(10, 1 + floor(Int, 10x[1]))] += 1; end
        return (sum(abs2.(found .- expected) ./ expected) - 99) / sqrt(2 * 99)
    end
    crowded, slow = rand(Xoshiro(1), [0.1, 0.5, 1.0], 10, 10), rand(Xoshiro(2), [0.3, 1.0], 10, 10)

    @testset "a density map: molecules come to it from anywhere and stay, whatever the step and the mobility" begin
        Random.seed!(79)
        n = 4000
        for (mobility, boundary) in ((nothing, "reflecting"), (MobilityMap(slow; pixel_size=0.1), "periodic")), dt in (0.05, 0.2)
            p = settings(; D=0.3, dt, boundary)
            f = ID.LandscapeField(Landscape(; density=DensityMap(3 .* crowded; pixel_size=0.1), mobility, resolution=0.02), p)
            after(t, start) = map(1:n) do _
                x = start()
                for _ in 1:round(Int, t / dt); x = ID._roam(f, x, false, 0.3 * f.mobility.most, p, dt)[1]; end
                x
            end
            @test misfit([(rand(), rand()) for _ in 1:n], crowded) > 50
            @test abs(misfit(after(1.0, () -> (rand(), rand())), crowded)) < 4.5
            @test abs(misfit(after(0.0, () -> ID._random_place(f, p)), crowded)) < 4.5
            @test abs(misfit(after(0.2, () -> ID._random_place(f, p)), crowded)) < 4.5
        end
    end

    @testset "a density map: the short-time displacement is that of the local coefficient, and the drift D ∇ln ρ" begin
        Random.seed!(80)
        n, D, t, steep = 30_000, 0.2, 0.001, 4.0
        p = settings(; D, dt=t)
        ramp = DensityMap((x, y) -> exp(steep * x), 1.0; pixel_size=0.005)
        f = ID.LandscapeField(Landscape(density=ramp, mobility=MobilityMap((x, y) -> y < 0.5 ? 1.0 : 0.25, 1.0; pixel_size=0.5)), p)
        for (y, share) in ((0.25, 1.0), (0.75, 0.25))
            moved = [z .- (0.5, y) for z in spread(f, p, (0.5, y), 1, n)]
            σ = sqrt(2 * share * D * t)
            @test mean(m -> sum(abs2, m), moved) ≈ 2σ^2 rtol = 4.5 / sqrt(n) + (steep * σ)^2
            @test abs(mean(first, moved) - share * D * steep * t) < 4.5σ / sqrt(n)
            @test abs(mean(last, moved)) < 4.5σ / sqrt(n)
        end
    end

    @testset "a density map with barriers: the flow across layers that differ in both, and equilibrium" begin
        Random.seed!(81)
        w, D, q = 0.1, 0.2, 0.5
        dense(x) = isodd(floor(Int, x / w))
        for (r, κ) in ((4.0, Inf), (4.0, 5.0))
            density, mobility = DensityMap((x, y) -> dense(x) ? r : 1.0, 1.0; pixel_size=w), MobilityMap((x, y) -> dense(x) ? q : 1.0, 1.0; pixel_size=w)
            barriers = LineBarriers(upright(0:w:0.95, 1.0); permeability=κ)
            f = ID.LandscapeField(Landscape(; density, mobility, barriers, resolution=0.02), settings(; D))
            (across, _), errors = long_time_D(f, settings(; D), 0.2, 0.6, 2500)
            # layers in series: c/ρ falls by the flow times w / (D ρ) in each, and by the flow over κ, for the lower density, at each barrier
            resistance = w / D + w / (q * D * r) + 2 / κ
            @test abs(across - 2w / ((1 + r) / 2 * resistance)) < 4.5errors[1]
            @test errors[1] / across < 0.05
        end
        # barriers exactly at a strong jump: from the side of the lower density, molecules pass at the rate κ. Two halves, each mixed fast
        n, L, κ, t = 4000, 0.4, 0.2, 0.2
        for r in (10.0, 100.0)
            p = settings(; L, D=0.5, dt=t)
            f = ID.LandscapeField(Landscape(density=DensityMap([1.0 r; 1.0 r]; pixel_size=L / 2), barriers=LineBarriers(upright([0.0, L / 2], L); permeability=κ),
                                            resolution=0.02), p)
            expected = r / (1 + r) * (1 - exp(-2κ * (1 + 1 / r) / (L / 2) * t))
            crossed = count(_ -> ID._roam(f, (L / 2 * rand(), L * rand()), false, 0.5, p, t)[1][1] > L / 2, 1:n) / n
            @test abs(crossed - expected) < 4.5 * sqrt(expected * (1 - expected) / n)
        end
        lines = [(a = (rand(), rand()); t = 2π * rand(); (a, a .+ 0.25 .* (cos(t), sin(t)))) for _ in 1:30]
        p = settings(; D=0.3, dt=0.02)
        f = ID.LandscapeField(Landscape(barriers=LineBarriers(lines; permeability=0.3), density=DensityMap(crowded; pixel_size=0.1),
                                        mobility=MobilityMap(slow; pixel_size=0.1), resolution=0.01), p)
        xs = map(1:4000) do _
            x = ID._random_place(f, p)
            for _ in 1:5; x = ID._roam(f, x, false, 0.3 * f.mobility.most, p, 0.02)[1]; end
            x
        end
        @test abs(misfit(xs, crowded)) < 4.5
    end

    @testset "a density map with binding: free molecules keep to it, and the share bound is that of the free ones near the lines" begin
        Random.seed!(82)
        n, distance, k_on, k_off = 4000, 0.06, 30.0, 20.0
        lines = upright([0.25, 0.65], 1.0)
        p = settings(; D=0.3, dt=0.05)
        f = ID.LandscapeField(Landscape(density=DensityMap(crowded; pixel_size=0.1), binding=LineBinding(lines; distance, k_on, k_off), resolution=0.01), p)
        near(x) = ID._within(f.sites, x, distance)
        places = [((i - 0.5) / 500, (j - 0.5) / 500) for i in 1:500, j in 1:500]
        K = sum(x -> near(x) * ID._share(f.density, x, p), places) / sum(x -> ID._share(f.density, x, p), places) * k_on / k_off
        ends = map(1:n) do _
            x, bound = ID._random_place(f, p), false
            for _ in 1:10; x, bound = ID._roam(f, x, bound, 0.3, p, 0.05); end
            x, bound
        end
        @test abs(count(last, ends) / n - K / (1 + K)) < 4.5 * sqrt(K / (1 + K)^2 / n)
        @test abs(misfit([x for (x, bound) in ends if !bound], crowded)) < 4.5
        @test all(near(x) for (x, bound) in ends if bound)
    end

    @testset "a density map with pairs: free molecules keep to it, and pairs to the product at the two" begin
        Random.seed!(83)
        # two molecules in a box whose right half is three times as crowded and less mobile, that pair and part again
        n, r, L, dt = 1500, 3.0, 0.5, 0.02
        p = settings(; L, D=0.3, dt, d_dimer=0.04, k_bind=50.0, k_off=5.0, diff_dimer=0.2, diff_dimer_rot=5.0)
        p.r_react = 0.08
        halves(a, b) = [a b; a b]
        f = ID.LandscapeField(Landscape(density=DensityMap(halves(1.0, r); pixel_size=L / 2), mobility=MobilityMap(halves(1.0, 0.7); pixel_size=L / 2),
                                        resolution=0.02), p)
        K = p.k_bind / p.k_off * π * p.r_react^2 / L^2 * (1 + r^2) / 2 / ((1 + r) / 2)^2
        ends = map(1:n) do _
            pair = [ID._put(DiffusingEmitter2D{Float64}(0, 0, 1, 0, 1, 1, i, :monomer, nothing), ID._random_place(f, p), L) for i in 1:2]
            for _ in 1:30; pair = ID.update_system(pair, p, dt; field=f); end
            pair
        end
        paired = [e for e in ends if e[1].state == :dimer]
        @test abs(length(paired) / n - K / (1 + K)) < 4.5 * sqrt(K / (1 + K)^2 / n) + 0.02       # K leaves out pairs across an edge
        @test all(e -> hypot(ID._dispv(ID._pos(e[1]), ID._pos(e[2]), L)...) ≈ 0.04, paired)
        # away from the edges, where both are on one side
        right = [e[1].x > L / 2 for e in paired if all(a -> 0.04 < mod(a.x, L / 2) < L / 2 - 0.04, e)]
        @test abs(mean(right) - r^2 / (1 + r^2)) < 4.5 * sqrt(0.09 / length(right))
        free = [a.x > L / 2 for e in ends if e[1].state == :monomer for a in e]
        @test abs(mean(free) - r / (1 + r)) < 4.5 * sqrt(0.1875 / length(free))
    end

    @testset "pairs at the first touch: as many on a map as where its value holds everywhere" begin
        Random.seed!(85)
        n, dt = 6000, 0.005
        pair(d) = [DiffusingEmitter2D{Float64}(0.5 + (i - 1.5) * d, 0.5, 1, 0, 1, 1, i, :monomer, nothing) for i in 1:2]
        function formed(D, landscape)
            p = settings(; D, dt, d_dimer=0.05)
            p.r_react = 0.04
            f = landscape === nothing ? nothing : ID.LandscapeField(landscape, p)
            return count(1:n) do _
                e = pair(0.1)
                for _ in 1:4; e = ID.update_system(e, p, dt; field=f); end
                e[1].state == :dimer
            end / n
        end
        near(x, y) = hypot(x - 0.5, y - 0.5) < 0.4
        expected = formed(0.1, nothing)
        @test 0.2 < expected < 0.8
        for landscape in (Landscape(mobility=MobilityMap(fill(0.25, 2, 2); pixel_size=0.5)),
                          Landscape(mobility=MobilityMap((x, y) -> near(x, y) ? 0.25 : 1.0, 1.0), density=DensityMap((x, y) -> near(x, y) ? 1.0 : 0.6, 1.0)))
            @test abs(formed(0.4, landscape) - expected) < 4.5 * sqrt(2 * expected * (1 - expected) / n)
        end
        # through `simulate`: a map with one value is another diffusion coefficient
        p = settings(; D=0.4, dt=0.01, t_max=0.02, density=400.0, k_bind=1e-6)
        p.r_react = 0.01
        e = simulate(p; landscape=Landscape(mobility=MobilityMap(fill(0.25, 2, 2); pixel_size=0.5)))[1].emitters
        moved = [abs2(rem(b.x - a.x, 1.0, RoundNearest)) for (a, b) in zip(e, e[401:end])]
        @test mean(moved) ≈ 2 * 0.1 * 0.01 rtol = 4.5 * sqrt(2 / 400)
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

        # a density with one value, or a landscape of nothing, changes no pairs either
        for (pairing, landscape) in ((0.0, Landscape(density=DensityMap(fill(2.0, 30, 30); pixel_size=0.1))), (0.05, Landscape(density=DensityMap(ones(3, 3); pixel_size=1))))
            q = settings(; L=3.0, dt=0.01, t_max=0.5, density=20.0, d_dimer=0.06, k_off=5.0)
            q.r_react = pairing
            free, a = map((nothing, landscape)) do l
                Random.seed!(75)
                simulate(q; landscape=l)[1]
            end
            @test same(free, a)
            @test any(e -> e.state == :dimer, a.emitters) == (pairing > 0)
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

    @testset "a run on a density map: it starts from the map, continues, and closed places stay empty" begin
        inside = MobilityMap((x, y) -> hypot(x - 1.5, y - 1.5) < 1 ? 1.0 : 0.0, 3.0)
        for r_react in (0.0, 0.05)
            p = settings(; L=3.0, dt=0.01, t_max=0.2, density=60.0, boundary="reflecting", d_dimer=0.06, k_off=5.0)
            p.r_react = r_react
            landscape = Landscape(density=DensityMap(inside.values; pixel_size=0.02), resolution=0.01)
            Random.seed!(84)
            whole, _ = simulate(p; landscape)
            # those that pair can be put a bond's length over the edge
            @test all(e -> hypot(e.x - 1.5, e.y - 1.5) < 1.03 + r_react, whole.emitters)
            @test count(e -> e.frame == 1, whole.emitters) == length(unique(e.track_id for e in whole.emitters))
            p.t_max = 0.1
            Random.seed!(84)
            first_half, info = simulate(p; landscape)
            second_half, _ = simulate(p; landscape, starting_conditions=info.end_state)
            @test [(e.x, e.y, e.state) for e in [first_half.emitters; second_half.emitters]] == [(e.x, e.y, e.state) for e in whole.emitters]
        end
        # pairs given at the start, in a run without pairing: two halves are the whole, also when the last pair broke in the first
        p = settings(; L=3.0, dt=0.01, t_max=0.2, k_off=50.0, d_dimer=0.05)
        landscape = Landscape(density=DensityMap([1.0 2.0; 2.0 1.0]; pixel_size=1.5), resolution=0.02)
        start = [DiffusingEmitter2D{Float64}(1.0 + 0.05i, 1.0, 1, 0, 1, 1, i, :dimer, 3 - i) for i in 1:2]
        Random.seed!(86)
        whole, info = simulate(p; landscape, starting_conditions=start)
        @test whole.emitters[1].state == :dimer && info.end_state.emitters[1].state == :monomer
        p.t_max = 0.1
        Random.seed!(86)
        first_half, info = simulate(p; landscape, starting_conditions=start)
        second_half, _ = simulate(p; landscape, starting_conditions=info.end_state)
        @test [(e.x, e.y, e.state) for e in [first_half.emitters; second_half.emitters]] == [(e.x, e.y, e.state) for e in whole.emitters]
        # molecules put where the map is 0 stay where they are put at the start, and find their way out
        p = settings(; L=1.0, D=0.3, dt=0.1, t_max=3.0, boundary="reflecting")
        start = [DiffusingEmitter2D{Float64}(0.1 * rand(), rand(), 1, 0, 1, 1, i, :monomer, nothing) for i in 1:200]
        smld, info = simulate(p; landscape=Landscape(density=DensityMap([0.0 1.0; 0.0 1.0]; pixel_size=0.5), resolution=0.02), starting_conditions=start)
        @test [e.x for e in smld.emitters[1:200]] == [e.x for e in start]
        @test all(e -> e.x > 0.5, info.end_state.emitters)
        @test issorted([count(e -> e.frame == k && e.x > 0.5, smld.emitters) for k in 1:30])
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
        @test map.values ./ 8.25 == [ID._share(ID.MapCells(map, settings()), (x, y), settings()) for y in (0.1, 0.9), x in (0.1, 0.9)]
        @test repr(barriers) == "LineBarriers(1 segments)"

        @test_throws "less than the box" simulate(settings(L=2.0); landscape=Landscape(mobility=MobilityMap(ones(19, 20) .* (1:19); pixel_size=0.1)))
        @test_throws "density map covers" simulate(settings(L=2.0); landscape=Landscape(density=DensityMap(ones(19, 20) .* (1:19); pixel_size=0.1)))
        @test_throws "0 everywhere" simulate(settings(); landscape=Landscape(density=DensityMap(zeros(2, 2); pixel_size=0.5)))
        @test_throws "0 everywhere" simulate(settings(); landscape=Landscape(density=DensityMap([zeros(2, 2) ones(2)]; pixel_size=0.5)))
        @test_throws "not negative" DensityMap([1.0 -0.1]; pixel_size=0.1)
        @test_throws "not negative" DensityMap([1.0 NaN]; pixel_size=0.1)
        @test_throws "pixel_size" DensityMap(ones(2, 2); pixel_size=Inf)
        @test DensityMap((x, y) -> x + 10y, 1.0; pixel_size=0.5).values == map.values
        @test repr(DensityMap(ones(2, 3); pixel_size=0.5)) == "DensityMap(2 × 3 pixels of 0.5 μm, 1.0 to 1.0)"

        landscape = Landscape(; barriers)
        @test_throws "2D" simulate(settings(ndims=3); landscape)
        @test_throws "r_react = 0" simulate(DiffusionSMLMConfig(); landscape)
        zeros_in = Landscape(mobility=MobilityMap([0.0 1.0; 1.0 1.0]; pixel_size=0.5))
        @test_throws "density of 0" simulate(settings(r_react=0.01); landscape=zeros_in)
        molecule(T, state, partner) = DiffusingEmitter2D{T}(0.5, 0.5, 100, 0, 1, 1, state == :dimer ? 3 - partner : 1, state, partner)
        @test_throws "pairs" simulate(settings(); landscape, starting_conditions=[molecule(Float64, :dimer, 2), molecule(Float64, :dimer, 1)])
        @test_throws "Float64" simulate(settings(); landscape, starting_conditions=[molecule(Float32, :monomer, nothing)])

        # a step has one type and allocates nothing
        p = settings()
        density = DensityMap(map.values; pixel_size=0.5)
        f = ID.LandscapeField(Landscape(; barriers, mobility=map, density, binding=LineBinding(line; distance=0.1, k_on=1, k_off=1)), p)
        @test @inferred(ID._roam(f, (0.5, 0.5), false, 0.1, p, 0.01)) isa Tuple{NTuple{2,Float64},Bool}
        step(f, p) = ID._roam(f, (0.5, 0.5), false, 0.1, p, 0.01)
        step(f, p)
        @test @allocated(step(f, p)) <= 64
        two = [molecule(Float64, :monomer, nothing), ID.restamp(molecule(Float64, :dimer, 1))]
        @test (@inferred ID._advance(two[1:1], [0], [0.1], ID._pairing_rule(p), p, 0.01, nothing, (0.5, 0.5), f)) isa typeof(two)
    end
end
