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

@testset "one step: the chance to touch a sphere" begin
    erfc(x) = 2 * ccdf(Normal(), sqrt(2) * x)
    # from the distance r0, a path in 3D comes within R in the time t with the probability (R/r0) erfc((r0-R)/sqrt(4Dt))
    Random.seed!(1)
    R, D, n = 0.04, 0.2, 100_000
    for step in (0.25, 1.0, 6.3), start in (1.1, 2.0)
        r0, t = start * R, (step * R)^2 / 2D
        touched = count(1:n) do _
            a = (r0, 0.0, 0.0)
            b = a .+ sqrt(2D * t) .* (randn(), randn(), randn())
            isfinite(ID._meet(ID.FirstTouch(), a, b, t, D, R)[1])
        end
        chance = R / r0 * erfc((r0 - R) / sqrt(4D * t))
        @test abs(touched / n - chance) < 4.5 * sqrt(chance * (1 - chance) / n) + 0.003 * chance
    end
end

@testset "two molecules meet at the rate of diffusion theory at any step" begin
    # the mean time to come within R from random positions, in a periodic square or cube 1 μm wide
    square(R, D) = (log(1 / R) - 1.3105) / (2π * D)
    cube(R, D) = (1 / R - 2.8373) / (4π * D)
    for (nd, R, dt, n) in ((2, 0.04, 0.001, 1500), (2, 0.01, 0.01, 2500), (3, 0.04, 0.02, 2500))
        Random.seed!(2)
        p, theory = config(; ndims=nd, r_react=R, dt), nd == 2 ? square(R, 0.2) : cube(R, 0.2)
        times = map(1:n) do _
            e, k = ID.build_emitters(p, 1.0, 2), 0
            while e[1].state == :monomer && k * dt < 100 * theory
                e = ID.update_system(e, p, dt)
                k += 1
            end
            (k - 0.5) * dt
        end
        @test theory / mean(times) ≈ 1 atol = 4.5 / sqrt(n)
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
    # (pairing at the first touch, D = 0.02 and 0.5 give 0.36 and 0.93)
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
    # a crowd: with only each molecule's first partner tested, 0.02 too few were bound at this step
    p = config(; r_react=0.02, k_bind=1000.0)
    p.k_off = 1000π * 0.02^2 / 0.03
    @test share_bound(p, 60, 12_000) ≈ share_theory(60, 0.03) atol = 0.007
    # one immobile partner, held in place under :min; and walls, which lower the share by 0.03 here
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

@testset "a pair test is inferred and allocates nothing" begin
    calls(rule, a, b) = (s = 0; for _ in 1:1000; s += isfinite(ID._meet(rule, a, b, 0.01, 0.2, 0.01)[1]); end; s)
    for rule in (ID.FirstTouch(), ID.BindingRate(1000.0)), (a, b) in (((0.05, 0.1), (-0.06, -0.1)), ((0.05, 0.1, 0.0), (-0.06, -0.1, 0.1)))
        @inferred ID._meet(rule, a, b, 0.01, 0.2, 0.01)
        calls(rule, a, b)
        @test (@allocated calls(rule, a, b)) < 1000     # less than a byte for each of the 1000 calls
    end
end

@testset "settings of pairing" begin
    small(; kw...) = DiffusionSMLMConfig(; box_size=2.0, t_max=0.1, camera_exposure=0.01, camera_framerate=100.0, kw...)
    @test_logs min_level=QUIET simulate(DiffusionSMLMConfig(density=0.1))    # the defaults
    # a step long against the box: more than an eighth of it on each axis
    long = (:warn, r"dt=.* is too long for box_size=.*an eighth of the box.*use dt <= 0.039 s")
    @test_logs long min_level=QUIET simulate(DiffusionSMLMConfig(box_size=1.0, dt=0.05, t_max=0.1); override_count=2)
    @test_logs min_level=QUIET simulate(DiffusionSMLMConfig(box_size=1.0, dt=0.025, t_max=0.1); override_count=2)
    @test_logs min_level=QUIET simulate(DiffusionSMLMConfig(box_size=1.0, dt=0.05, t_max=0.1); override_count=1)
    @test_logs min_level=QUIET simulate(DiffusionSMLMConfig(box_size=1.0, dt=0.05, t_max=0.1, r_react=0.0))
    # partners set down at r_react touch again at once; with a binding rate they need not
    near = (:warn, r"d_dimer=0.04 μm is not larger than r_react=0.04 μm.*or set the binding rate k_bind")
    @test_logs near min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04))
    @test_logs min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04, k_bind=100.0))
    @test_logs min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04, k_off=0.0))
    Random.seed!(8)     # so that no two molecules that stand still start within r_react
    @test_logs min_level=QUIET simulate(small(r_react=0.04, d_dimer=0.04, diff_monomer=0.0))
    @test_throws ArgumentError DiffusionSMLMConfig(r_react=-0.01)
    for k in (0.0, -1.0, NaN)
        @test_throws ArgumentError DiffusionSMLMConfig(k_bind=k)
    end
end
