# Physics of a bound pair's rotation in 3D and of reflecting walls, and inputs that do not fit the settings.
using SMLMSim, MicroscopePSFs, Random, Statistics, Test

const ID = SMLMSim.InteractionDiffusion
using SMLMSim.InteractionDiffusion: AbstractDiffusingEmitter
em2(x, y; frame=1, dataset=1, id=1) =
    DiffusingEmitter2D{Float64}(x, y, 1000.0, 0.0, frame, dataset, id, :monomer, nothing)

# n bonds from the unit vector u0, turned `steps` times by `_bound_step`: the unit vectors at the end
function turned(u0, n, steps, D_rot, dt)
    d = 0.05
    return map(1:n) do _
        h = u0
        for _ in 1:steps
            _, h = ID._bound_step((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, D_rot, d, dt, h)
        end
        h ./ (d / 2)
    end
end

@testset "a 3D bond turns as rotational diffusion does" begin
    Random.seed!(1)
    n = 40_000
    # From u0 after a time t: ⟨u⟩ = exp(-2 D t) u0 and ⟨u uᵀ⟩ = I/3 + exp(-6 D t) (u0 u0ᵀ - I/3), at any step
    # size, from the pole and from a general direction. 5 standard errors plus the split steps' own error, 0.0002.
    general = (1.0, 2.0, -2.0) ./ 3
    for u0 in ((0.0, 0.0, 1.0), general), (steps, dt) in ((20, 0.005), (1, 0.1), (1, 1.0), (4, 0.5), (1, 20.0))
        t = steps * dt
        u = turned(u0, n, steps, 1.0, dt)
        U = [v[k] for v in u, k in 1:3]
        @test maximum(abs.(vec(mean(U; dims=1)) .- exp(-2t) .* collect(u0))) < 5 / sqrt(3n) + 0.0002
        second = [k == l ? 1 / 3 : 0.0 for k in 1:3, l in 1:3]
        second = second .+ exp(-6t) .* (collect(u0) * collect(u0)' .- second)
        @test maximum(abs.(U' * U ./ n .- second)) < 5 * 0.3 / sqrt(n) + 0.0002
    end
    # the bond keeps its length, and without rotation it is exactly the half-bond along the displacement
    v = (0.025, 0.025, hypot(0.025, 0.025))
    still(D, dt=0.01) = ID._bound_step((0.0, 0.0, 0.0), v, 0.0, D, 0.05, dt, v)[2]
    @test all(D -> hypot(still(D)...) ≈ 0.025, (0.1, 3.0, 300.0, 1e6))
    @test still(0.0) == ID._half_bond(v, 0.025)
end

@testset "a step longer than a reflecting box folds back into it" begin
    fold(x) = ID.apply_boundary(em2(x, 0.5), 1.0, "reflecting").x
    @test [fold(x) for x in (0.3, -0.3, 1.3, 2.3, -1.3, 3.4)] ≈ [0.3, 0.3, 0.7, 0.3, 0.7, 0.6]
    e3 = DiffusingEmitter3D{Float32}(2.25f0, -1.25f0, 5.5f0, 1f3, 0f0, 1, 1, 1, :monomer, nothing)
    f = ID.apply_boundary(e3, 1.0, "reflecting")
    @test (f.x, f.y, f.z) == (0.25f0, 0.75f0, 0.5f0)
    # a pair too long for the box: each end folds on its own, at formation and while bound
    p = DiffusionSMLMConfig(box_size=1.0, d_dimer=3.5, r_react=0.01, boundary="reflecting")
    a, b = em2(0.499, 0.5), em2(0.501, 0.5; id=2)
    f1, f2 = ID._place_pair(a, b, nothing, (0.002, 0.0), p)
    @test [f1.x, f2.x] ≈ [0.75, 0.25]
    m1, m2 = ID._move_pair(a, b, (0.5, 0.5), (1.75, 0.0), 3.5, p)
    @test [m1.x, m2.x] ≈ [0.75, 0.25]
    Random.seed!(1)
    p = DiffusionSMLMConfig(box_size=1.0, diff_monomer=10.0, dt=0.1, r_react=1e-6,
                            boundary="reflecting", t_max=2.0)
    x = [e.x for e in simulate(p; override_count=200)[1].emitters]
    @test count(v -> v in (0.0, 1.0), x) == 0
    @test mean(x) ≈ 0.5 atol = 0.03
    @test std(x) ≈ 1 / sqrt(12) atol = 0.02   # uniform
end

@testset "one frame of a run images as that frame" begin
    smld = BasicSMLD([em2(1.6, 1.6; frame=k) for k in 1:5], IdealCamera(32, 32, 0.1), 5, 1)
    f3 = ID.get_frame(smld, 3)
    @test length(f3.emitters) == 1 && f3.n_frames == 5
    psf = GaussianPSF(0.13)
    images, _ = gen_images(f3, psf)
    all_images, _ = gen_images(smld, psf)
    @test images[:, :, 3] == all_images[:, :, 3] && sum(images[:, :, 3]) > 900
    @test all(iszero, images[:, :, [1, 2, 4, 5]])
    one_image, _ = gen_images(smld, psf; frames=[3])
    @test size(one_image, 3) == 1 && one_image[:, :, 1] == images[:, :, 3]
end

@testset "localization noise keeps a Float32 emitter's type" begin
    cam = IdealCamera(32, 32, 0.1f0)
    e2 = Emitter2DFit{Float32}(1f0, 2f0, 100f0, 0f0, 0f0, 0f0, 0f0, 0f0; σ_xy=0f0, track_id=1)
    e3 = Emitter3DFit{Float32}(1f0, 2f0, 0f0, 100f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0; track_id=1)
    n2 = apply_noise(BasicSMLD([e2], cam, 1, 1), 0.13).emitters
    n3 = apply_noise(BasicSMLD([e3], cam, 1, 1), [0.13, 0.13, 0.39]).emitters
    @test n2 isa Vector{Emitter2DFit{Float32}} && n2[1].σ_x ≈ 0.013f0
    @test n3 isa Vector{Emitter3DFit{Float32}} && n3[1].σ_z ≈ 0.039f0
    er = Emitter2DFit{Real}(1, 2, 100, 0, 0, 0, 0, 0; σ_xy=0, track_id=1)   # an abstract number type
    @test apply_noise(BasicSMLD([er], cam, 1, 1), 0.13).emitters[1].σ_x ≈ 0.013
end

@testset "plain emitters convert to diffusing ones" begin
    conv = ID.convert_to_diffusing_emitters
    out = conv([Emitter2D{Float64}(1.0, 2.0, 500.0), Emitter2D{Float64}(3.0, 4.0, 500.0)])
    @test [(e.x, e.y, e.dataset, e.track_id) for e in out] == [(1.0, 2.0, 1, 1), (3.0, 4.0, 1, 2)]
    @test conv([Emitter3D{Float64}(1.0, 2.0, 3.0, 500.0)])[1].z == 3.0
    fit = Emitter2DFit{Float64}(1.0, 2.0, 5e2, 0.0, 0.0, 0.0, 0.0, 0.0; dataset=2, track_id=7)
    out = conv(AbstractEmitter[Emitter2D{Float64}(1.0, 2.0, 500.0), fit])
    @test [(e.dataset, e.track_id) for e in out] == [(1, 8), (2, 7)]
    last = Emitter2DFit{Float64}(1.0, 2.0, 5e2, 0.0, 0.0, 0.0, 0.0, 0.0; track_id=typemax(Int) - 1)
    @test conv(AbstractEmitter[last, Emitter2D{Float64}(1.0, 2.0, 5e2)])[2].track_id == typemax(Int)
end

@testset "rate matrices: rounding, and a state never left" begin
    q = [-(1e7 + 0.1 + 0.7) 1e7 0.1 0.7; 1e7 -1e7 0 0; 1 0 -1 0; 1 0 0 -1]
    @test_logs CTMC(q, 1e-6, 1)
    @test_logs CTMC(Float32[-10.1 10 0.1; 5 -5 0; 0 0 0], 0.1, 1)
    @test_logs (:warn, r"sum to zero") CTMC([-1.0 1.001; 1.0 -1.0], 0.1, 1)
    @test_logs (:warn, r"sum to zero") CTMC([-1e7 1e7+1; 1.0 -1.0], 1e-8, 1)
    @test_logs CTMC(AbstractFloat[-10.1f0 10f0 0.1f0; 5f0 -5f0 0f0; 0f0 0f0 0f0], 0.1, 1)
    @test_logs CTMC(Rational{Int8}[-128 127 1; 0 0 0; 0 0 0], 1e-3, 1)
    @test_logs (:warn, r"sum to zero") CTMC(Float32[-10000000 10000004; 0 0], 1f-9, 1)
    unbalanced = zeros(Float16, 512, 512); unbalanced[1, 1] = -1
    @test_logs (:warn, r"sum to zero") match_mode=:any CTMC(unbalanced, 0.1, 2)
    # models with no fluorescent molecule at equilibrium: bleached, and two dark states that keep it
    quiet = Base.CoreLogging.Warn
    p = StaticSMLMConfig(density=0.2, nframes=5, ndatasets=1)
    for q in ([-10.1 10.0 0.1; 5.0 -5.0 0.0; 0.0 0.0 0.0], [-1.0 1 0; 0 -1 1; 0 1 -1], [-5.0 5; 0 0])
        dark = GenericFluor(1e4, q)
        smld, _ = @test_logs (:warn, r"no molecule is in the fluorescent") min_level=quiet simulate(p; molecule=dark)
        @test isempty(smld.emitters)
        @test_logs min_level=quiet simulate(p; molecule=dark, state1=1)
    end
    @test_logs min_level=quiet simulate(p)
end

@testset "inputs that do not fit the settings warn" begin
    @test_logs (:warn, r"pattern decides") match_mode=:any simulate(
        StaticSMLMConfig(ndims=3, density=0.2, nframes=2, ndatasets=1); pattern=Nmer2D())
    run(start; kw...) = simulate(DiffusionSMLMConfig(; t_max=0.1, camera_framerate=50.0,
                                                     camera_exposure=0.02, r_react=0.0, kw...); starting_conditions=start)
    quiet = Base.CoreLogging.Warn
    @test_logs min_level=quiet run([em2(5.0, 5.0)])
    @test_logs (:warn, r"2-dimensional .* ndims = 3") min_level=quiet run([em2(5.0, 5.0)]; ndims=3)
    @test_logs (:warn, r"1 of 2 molecules start outside") min_level=quiet run(
        [em2(5.0, 5.0), em2(35.0, 5.0; id=2)])
    _, info = @test_logs (:warn, r"override_count is ignored") min_level=quiet simulate(
        DiffusionSMLMConfig(t_max=0.1); starting_conditions=[em2(5.0, 5.0)], override_count=7)
    @test info.n_emitters == 1
    smld, _ = run([em2(5.0, 5.0; dataset=2)])
    @test smld.n_datasets == 2 && all(e -> e.dataset == 2, smld.emitters)
    # the same from an SMLD: the deprecation of that start, then the warnings
    old = BasicSMLD([em2(5.0, 5.0; dataset=3), em2(35.0, 5.0; id=2)], IdealCamera(32, 32, 0.1), 1, 3)
    from_smld = @test_logs((:warn, r"output records .* deprecated"), (:warn, r"2-dimensional .* ndims = 3"),
                           (:warn, r"1 of 2 molecules start outside"), min_level=quiet, run(old; ndims=3))
    @test from_smld[1].n_datasets == 3
    mixed = AbstractDiffusingEmitter[em2(5.0, 5.0),
        DiffusingEmitter3D{Float64}(5.0, 5.0, 5.0, 1000.0, 0.0, 1, 1, 2, :monomer, nothing)]
    @test_throws ArgumentError run(mixed)
    # a static run from given molecules: the true positions can be imaged where they are
    fit = Emitter2DFit{Float64}(1.6, 1.6, 1e3, 0.0, 0.0, 0.0, 0.0, 0.0; frame=3, dataset=2, track_id=1)
    _, info = simulate(StaticSMLMConfig(nframes=5, ndatasets=1); starting_conditions=[fit])
    @test (info.smld_true.n_frames, info.smld_true.n_datasets) == (3, 2)
end
