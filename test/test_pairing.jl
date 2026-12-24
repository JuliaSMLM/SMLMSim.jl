# How often molecules pair, and how many are bound in the long run, against exact theory, at steps long and short against
# the reaction radius. The step must not decide either. Simulated data only. Every limit is at least 4.5 standard
# deviations of the result, measured over 24 seeds, so that another Julia version's random numbers pass too.
using SMLMSim
using Distributions: Normal, ccdf
using Random
using Statistics
using Test

const ID = SMLMSim.InteractionDiffusion
const QUIET = Base.CoreLogging.Warn

config(; dt=0.01, r_react=0.04, D=0.1, kw...) =
    DiffusionSMLMConfig(; box_size=1.0, diff_monomer=D, diff_dimer=D / 2, r_react, k_off=0.0, dt, t_max=1.0,
                        camera_framerate=1 / dt, camera_exposure=dt, kw...)

within(a, b, r, p) = ID._sep(ID._pos(a), ID._pos(b), ID._period(p)) < r

# the share of records in which a molecule is bound, over `steps` steps after a tenth as many to forget the start
function share_bound(p, n, steps; track_D=nothing)
    e, bound = ID.build_emitters(p, 1.0, n), 0
    for k in 1:steps+steps÷10
        e = ID.update_system(e, p, p.dt; track_D)
        k > steps ÷ 10 && (bound += count(q -> q.state == :dimer, e))
    end
    return bound / steps / n
end

# Exact share bound of n identical molecules that pair and part in detailed balance, an ideal gas with pairs: with
# K = k_bind * (area or volume of the reaction radius) / k_off, m pairs have the weight n! / ((n-2m)! m!) (K / 2A)^m
function share_theory(n, K; A=1.0)
    lf(m) = sum(log, 1:m; init=0.0)
    w = [exp(lf(n) - lf(n - 2m) - lf(m) + m * log(K / 2A)) for m in 0:n÷2]
    return sum(2m * w[m+1] for m in 0:n÷2) / sum(w) / n
end

emitter(p::NTuple{2}, id) = DiffusingEmitter2D{Float64}(p..., 1.0, 0.0, 1, 1, id, :monomer, nothing)
emitter(p::NTuple{3}, id) = DiffusingEmitter3D{Float64}(p..., 1.0, 0.0, 1, 1, id, :monomer, nothing)

@testset "one step: the chance to touch a sphere" begin
    erfc(x) = 2 * ccdf(Normal(), sqrt(2) * x)
    # from the distance r0, a path in 3D comes within R in the time t with the probability (R/r0) erfc((r0-R)/sqrt(4Dt)),
    # D the sum of the two molecules' own
    Random.seed!(1)
    R, n = 0.04, 40_000
    for step in (0.25, 1.0, 6.3), start in (1.1, 2.0), D in (Dict(1 => 0.1, 2 => 0.1), Dict(1 => 0.0, 2 => 0.3))
        r0, D12 = start * R, D[1] + D[2]
        t = (step * R)^2 / 2D12
        p = DiffusionSMLMConfig(box_size=10.0, ndims=3, r_react=R, k_off=0.0, dt=t)
        pair = [emitter((5.0, 5.0, 5.0), 1), emitter((5.0 + r0, 5.0, 5.0), 2)]
        touched = count(_ -> ID.update_system(pair, p, t; track_D=D)[1].state == :dimer, 1:n)
        chance = R / r0 * erfc((r0 - R) / sqrt(4 * D12 * t))
        @test abs(touched / n - chance) < 4.5 * sqrt(chance * (1 - chance) / n)
    end
end

@testset "the first to meet pair, whatever their order" begin
    # three molecules on an equilateral triangle: each two pair a third of the time
    n, side = 20_000, 0.044
    for k in (Inf, 1000.0)
        Random.seed!(9)
        p = config(; k_bind=k)
        three = [emitter((0.5, 0.5), 1), emitter((0.5 + side, 0.5), 2), emitter((0.5 + side / 2, 0.5 + side * sqrt(3) / 2), 3)]
        single = [findfirst(q -> q.state == :monomer, ID.update_system(three, p, p.dt)) for _ in 1:n]
        paired = [count(==(m), single) for m in 1:3]       # the one left over; index 1 also when none pair
        any_pair = n - count(_ -> all(q -> q.state == :monomer, ID.update_system(three, p, p.dt)), 1:n)
        @test abs(paired[2] - paired[3]) < 4.5 * sqrt(paired[2] + paired[3])
        @test paired[2] ≈ any_pair / 3 rtol = 0.06
    end
end

@testset "molecules that end a step within the radius have paired, across a wall or an edge too" begin
    for (b, x1, x2, R) in (("reflecting", 0.02, 0.08, 0.01), ("periodic", 0.2, 0.69, 0.45), ("periodic", 0.02, 0.95, 0.01)),
        still in (Dict(2 => 0.0), Dict{Int,Float64}())
        Random.seed!(10)
        p = config(; D=0.3, r_react=R, boundary=b)
        two = [emitter((x1, 0.5), 1), emitter((x2, 0.5), 2)]
        outs = [ID.update_system(two, p, p.dt; track_D=still) for _ in 1:10_000]
        @test any(o -> o[1].state == :dimer, outs)
        @test all(o -> o[1].state == :dimer || !within(o..., R, p), outs)
    end
end

@testset "a molecule that starts outside the box meets others at once" begin
    for b in ("reflecting", "periodic")
        p = config(; boundary=b, D=0.0)
        two = [emitter((b == "periodic" ? -0.5 : -0.49, 0.5), 1), emitter((0.5, 0.5), 2)]     # wrapped to 0.5, folded to 0.49
        @test all(q -> q.state == :dimer, ID.update_system(two, p, p.dt))
    end
end

@testset "a pair starts where its molecules touch" begin
    # its center, weighted by the other's D, moves as if the two were free: no drift, whatever the two D are
    Random.seed!(13)
    p = config(; pair_mobility=:fixed, d_dimer=0.04)
    p.diff_dimer = p.diff_dimer_rot = 0.0
    D = Dict(1 => 0.3, 2 => 0.02)
    two = [emitter((0.47, 0.5), 1), emitter((0.54, 0.5), 2)]
    outs = filter(o -> o[1].state == :dimer, [ID.update_system(two, p, p.dt; track_D=D) for _ in 1:20_000])
    along = [((o[1].x * 0.02 + o[2].x * 0.3) / 0.32) for o in outs]     # d_dimer = r_react: each stands where it touched
    @test mean(along) ≈ (0.47 * 0.02 + 0.54 * 0.3) / 0.32 atol = 4.5 * std(along) / sqrt(length(along))
end

@testset "a long step does what many short ones do beside a wall" begin
    n = 20_000
    paired(m) = count(1:n) do _
        p = config(; boundary="reflecting", dt=0.01 / m)
        e = [emitter((0.45, 0.02), 1), emitter((0.55, 0.02), 2)]
        for _ in 1:m
            e = ID.update_system(e, p, p.dt)
        end
        e[1].state == :dimer
    end
    Random.seed!(11)
    @test abs(paired(1) - paired(20)) < 4.5 * sqrt(2 * 0.274 * 0.726 * n)      # 0.274 of them; 0.225 without the wall
end

@testset "two molecules meet at the rate of diffusion theory at any step" begin
    # the mean time to come within R from random positions, in a periodic square or cube 1 μm wide
    square(R, D) = (log(1 / R) - 1.3105) / (2π * D)
    cube(R, D) = (1 / R - 2.8373) / (4π * D)
    # the last step is as long as the box is wide
    for (nd, R, dt, n) in ((2, 0.04, 0.001, 1500), (2, 0.01, 0.01, 2500), (3, 0.04, 0.02, 2500), (3, 0.04, 2.5, 2500))
        Random.seed!(2)
        p, theory = config(; ndims=nd, r_react=R, dt), nd == 2 ? square(R, 0.2) : cube(R, 0.2)
        times = map(1:n) do _
            e, k = ID.build_emitters(p, 1.0, 2), 0
            while e[1].state == :monomer && k * dt < 100 * theory
                e = ID.update_system(e, p, dt)
                k += 1
            end
            k
        end
        # the mean number of steps until a rare event that comes at a constant rate
        @test 1 / (1 - exp(-dt / theory)) / mean(times) ≈ 1 atol = 4.5 / sqrt(n)
    end
end

@testset "the share bound: first touch" begin
    # mean time to meet again from the bond's length d; two molecules are bound 1 / (1 + k_off T) of the time
    again(R, d, D) = log(d / R) / (2π * D) - (d^2 - R^2) / 4D
    for (R, dt, koff) in ((0.01, 0.01, 1.0), (0.04, 0.01, 5.0), (0.04, 0.01, 500.0))   # 500: many breaks in a step
        Random.seed!(3)
        p = config(; r_react=R, d_dimer=0.05, dt)
        p.k_off = koff
        theory = 1 / (1 + koff * again(R, 0.05, 0.2))
        @test share_bound(p, 2, 400_000) ≈ theory rtol = 0.13
    end
end

@testset "the share bound: a binding rate, in detailed balance" begin
    # it follows from k_bind, r_react and k_off, whatever the diffusion coefficient, the bond's length and the step
    area = π * 0.04^2
    # (pairing at the first touch, D = 0.02 and 0.5 give 0.18 and 0.85)
    for (D, d, dt, limit) in ((0.02, 0.05, 0.01, 0.11), (0.5, 0.05, 0.01, 0.03), (0.1, 0.02, 0.01, 0.05), (0.5, 0.05, 0.002, 0.06))
        Random.seed!(4)
        p = config(; D, d_dimer=d, dt, k_bind=1000.0)
        p.k_off = 5.0
        @test share_bound(p, 2, 400_000) ≈ share_theory(2, 1000 * area / 5) atol = limit
    end
    Random.seed!(5)
    p = config(; ndims=3, r_react=0.1, d_dimer=0.12, k_bind=1000.0)
    p.k_off = 5.0
    @test share_bound(p, 2, 200_000) ≈ share_theory(2, 1000 * 4 / 3 * π * 0.1^3 / 5) atol = 0.1
    # crowds; in the second one more than one other molecule is within the radius, and every molecule must have one path
    for (R, D, steps, limit) in ((0.02, 0.1, 12_000, 0.007), (0.08, 0.3, 1000, 0.012))
        p = config(; D, r_react=R, k_bind=1000.0)
        p.k_off = 1000π * R^2 / 0.03
        @test share_bound(p, 60, steps) ≈ share_theory(60, 0.03) atol = limit
    end
    # one immobile partner, held in place under :min; and walls, which lower the share by 0.015
    for (pm, b) in ((:min, "periodic"), (:fixed, "reflecting"))
        p = config(; D=0.5, k_bind=1000.0, pair_mobility=pm, boundary=b)
        p.k_off = 5.0
        @test share_bound(p, 2, 400_000; track_D=Dict(1 => 0.0)) ≈ share_theory(2, 1000 * area / 5) atol = 0.06
    end
end

@testset "molecules that do not move, and molecules that never pair" begin
    inbox(e) = all(x -> 0 <= x <= 1, ID._pos(e))    # false for NaN
    for k in (Inf, 1000.0), pm in (:fixed, :min), nd in (2, 3), b in ("periodic", "reflecting")
        Random.seed!(6)
        p = config(; r_react=0.2, k_bind=k, pair_mobility=pm, ndims=nd, boundary=b)
        p.k_off = 50.0
        e = ID.build_emitters(p, 1.0, 30)
        still = Dict(i => 0.0 for i in 1:30)
        paired = false
        for _ in 1:50
            e = ID.update_system(e, p, p.dt; track_D=still)
            paired |= any(q -> q.state == :dimer, e)
        end
        @test all(inbox, e) && (paired || nd == 3)
        # an immobile partner keeps its exact position when a mobile one binds to it
        if pm == :min
            for id in (1, 30)
                e = start = ID.build_emitters(p, 1.0, 30)
                bound = false
                for _ in 1:20
                    e = ID.update_system(e, p, p.dt; track_D=Dict(id => 0.0))
                    bound |= e[id].state == :dimer
                end
                @test (bound || nd == 3) && ID._coords(e[id]) == ID._coords(start[id])
            end
        end
        p.r_react = 0.0
        e = ID.build_emitters(p, 1.0, 30)
        push!(e, typeof(e[1])(ID._coords(e[1])..., 1.0, 0.0, 1, 1, 31, :monomer, nothing))   # two on one point
        for _ in 1:50
            e = ID.update_system(e, p, p.dt)
        end
        @test all(q -> q.state == :monomer && inbox(q), e)
    end
    # a pair given at the start breaks once and stays apart
    p = config(; r_react=0.0)
    p.k_off = 200.0
    pair = [DiffusingEmitter2D{Float64}(0.5 + 0.05i, 0.5, 1.0, 0.0, 1, 1, i, :dimer, 3 - i) for i in 1:2]
    for _ in 1:20
        pair = ID.update_system(pair, p, p.dt)
    end
    @test all(q -> q.state == :monomer, pair)
end

@testset "pairs move as rigid bodies through breaks within a step" begin
    # the center of a pair of D/2, and of two free molecules of D, moves with D/2, however often the pair breaks
    for koff in (0.0, 200.0)
        Random.seed!(7)
        p = DiffusionSMLMConfig(box_size=50.0, r_react=0.04, d_dimer=0.05, diff_monomer=0.1, diff_dimer=0.05,
                                k_off=koff, dt=0.01)
        moved = map(1:4000) do _
            e = [DiffusingEmitter2D{Float64}(25 + 0.025 * (2i - 3), 25.0, 1.0, 0.0, 1, 1, i, :dimer, 3 - i) for i in 1:2]
            for _ in 1:5
                e = ID.update_system(e, p, p.dt)
            end
            ((e[1].x + e[2].x) / 2 - 25)^2 + ((e[1].y + e[2].y) / 2 - 25)^2
        end
        @test mean(moved) / (4 * 5 * p.dt) ≈ 0.05 rtol = 0.08
    end
end

@testset "a step is inferred" begin
    for k in (Inf, 1000.0), nd in (2, 3)
        p = config(; k_bind=k, ndims=nd)
        e = ID.build_emitters(p, 1.0, 5)
        @test (@inferred ID._advance(e, zeros(Int, 5), fill(0.1, 5), ID._pairing_rule(p), p, p.dt, nothing, ID._pos(e[1]))) isa typeof(e)
    end
end

@testset "settings far out of range end" begin
    for kw in ((; k_bind=1e50), (; diff_monomer=1e300), (; k_off=1e9), (; k_off=-0.0), (; r_react=1e-300))
        Random.seed!(12)
        p = DiffusionSMLMConfig(; box_size=1.0, r_react=0.04, t_max=0.1, kw...)
        s = Base.CoreLogging.with_logger(() -> simulate(p; override_count=10)[1], Base.CoreLogging.NullLogger())
        @test all(e -> 0 <= e.x <= 1 && 0 <= e.y <= 1, s.emitters)
    end
end

@testset "settings of pairing" begin
    small(; kw...) = DiffusionSMLMConfig(; box_size=2.0, t_max=0.1, camera_exposure=0.01, camera_framerate=100.0, kw...)
    @test_logs min_level=QUIET simulate(DiffusionSMLMConfig(density=0.1))    # the defaults
    @test_logs min_level=QUIET simulate(DiffusionSMLMConfig(box_size=1.0, dt=1.0, t_max=2.0, camera_framerate=1.0, camera_exposure=1.0); override_count=2)
    # a tiny radius does not mean never; 0 does, and so does nobody moving
    tiny = (:warn, r"r_react=0.0001 μm is smaller than any molecule.*set r_react = 0 for molecules that never pair")
    @test_logs tiny min_level=QUIET simulate(small(r_react=1e-4))
    @test_logs min_level=QUIET simulate(small(r_react=0.001))
    @test_logs min_level=QUIET simulate(small(r_react=0.0))
    @test_logs min_level=QUIET simulate(small(r_react=1e-4, diff_monomer=0.0))
    # partners set down at r_react touch again at once; with a binding rate they need not
    near = (:warn, r"d_dimer=0.04 μm is not larger than r_react=0.04 μm.*or set the binding rate k_bind")
    @test_logs near min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04))
    @test_logs min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04, k_bind=100.0))
    @test_logs min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04, k_off=0.0))
    Random.seed!(8)     # so that no two molecules that stand still start within r_react
    @test_logs min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04, diff_monomer=0.0))
    @test_throws ArgumentError DiffusionSMLMConfig(r_react=-0.01)
    @test_throws ArgumentError DiffusionSMLMConfig(box_size=1.0, r_react=0.6, k_bind=100.0)     # beyond half of the box
    @test_logs min_level=QUIET simulate(small(diff_monomer=0.0, pair_mobility=:fixed);
                                        starting_conditions=[emitter((1.0, 1.0), 1), emitter((1.5, 1.5), 2)])
    for k in (0.0, -1.0, NaN)
        @test_throws ArgumentError DiffusionSMLMConfig(k_bind=k)
    end
end
