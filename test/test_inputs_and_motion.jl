# Physics of a bound pair's rotation in 3D and of reflecting walls, and inputs that do not fit the settings.
using SMLMSim, MicroscopePSFs, Random, Statistics, Test

const ID = SMLMSim.InteractionDiffusion
em2(x, y; frame=1, dataset=1, id=1) =
    DiffusingEmitter2D{Float64}(x, y, 1000.0, 0.0, frame, dataset, id, :monomer, nothing)

# n bonds from +z, turned `steps` times by `_bound_step`; the cosine of each to z at the end
function turned(n, steps, D_rot, dt)
    d = 0.05
    return map(1:n) do _
        h = (0.0, 0.0, d / 2)
        for _ in 1:steps
            _, h = ID._bound_step((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, D_rot, d, dt, h)
        end
        h[3] / (d / 2)
    end
end

@testset "a 3D bond turns isotropically" begin
    Random.seed!(1)
    n = 20_000
    # rotational diffusion: ⟨cos θ⟩ = exp(-2 D t), ⟨cos²θ⟩ = 1/3 + 2/3 exp(-6 D t)
    for t in (0.1, 0.5)
        c = turned(n, 50, 1.0, t / 50)
        @test mean(c) ≈ exp(-2t) atol = 5 * std(c) / sqrt(n) + 0.002
        @test mean(abs2, c) ≈ 1 / 3 + 2 / 3 * exp(-6t) atol = 5 * std(abs2.(c)) / sqrt(n) + 0.002
    end
    c = turned(n, 200, 1.0, 0.02)   # long after the start is forgotten
    @test mean(abs2, c) ≈ 1 / 3 atol = 0.012   # 5 standard errors; independent angle steps give 1/2
    @test abs(mean(c)) < 0.021
    # the bond keeps its length, and no rotation leaves it exactly as it was
    _, h = ID._bound_step((0.0, 0.0, 0.0), (0.1, 0.2, 0.3), 0.0, 3.0, 0.05, 0.01, (0.1, 0.2, 0.3))
    @test hypot(h...) ≈ 0.025
    _, h = ID._bound_step((0.0, 0.0, 0.0), (0.1, 0.2, 0.3), 0.0, 0.0, 0.05, 0.01, (0.1, 0.2, 0.3))
    @test collect(h) ≈ 0.025 .* [0.1, 0.2, 0.3] ./ hypot(0.1, 0.2, 0.3)
end

@testset "a step longer than a reflecting box folds back into it" begin
    fold(x) = ID.apply_boundary(em2(x, 0.5), 1.0, "reflecting").x
    @test [fold(x) for x in (0.3, -0.3, 1.3, 2.3, -1.3, 3.4)] ≈ [0.3, 0.3, 0.7, 0.3, 0.7, 0.6]
    e3 = DiffusingEmitter3D{Float32}(2.25f0, -1.25f0, 5.5f0, 1f3, 0f0, 1, 1, 1, :monomer, nothing)
    f = ID.apply_boundary(e3, 1.0, "reflecting")
    @test (f.x, f.y, f.z) == (0.25f0, 0.75f0, 0.5f0)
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
end

@testset "localization noise keeps a Float32 emitter's type" begin
    cam = IdealCamera(32, 32, 0.1f0)
    e2 = Emitter2DFit{Float32}(1f0, 2f0, 100f0, 0f0, 0f0, 0f0, 0f0, 0f0; σ_xy=0f0, track_id=1)
    e3 = Emitter3DFit{Float32}(1f0, 2f0, 0f0, 100f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0; track_id=1)
    n2 = apply_noise(BasicSMLD([e2], cam, 1, 1), 0.13).emitters
    n3 = apply_noise(BasicSMLD([e3], cam, 1, 1), [0.13, 0.13, 0.39]).emitters
    @test n2 isa Vector{Emitter2DFit{Float32}} && n2[1].σ_x ≈ 0.013f0
    @test n3 isa Vector{Emitter3DFit{Float32}} && n3[1].σ_z ≈ 0.039f0
end

@testset "plain emitters convert to diffusing ones" begin
    conv = ID.convert_to_diffusing_emitters
    out = conv([Emitter2D{Float64}(1.0, 2.0, 500.0), Emitter2D{Float64}(3.0, 4.0, 500.0)])
    @test [(e.x, e.y, e.dataset, e.track_id) for e in out] == [(1.0, 2.0, 1, 1), (3.0, 4.0, 1, 2)]
    @test conv([Emitter3D{Float64}(1.0, 2.0, 3.0, 500.0)])[1].z == 3.0
    fit = Emitter2DFit{Float64}(1.0, 2.0, 5e2, 0.0, 0.0, 0.0, 0.0, 0.0; dataset=2, track_id=7)
    out = conv(AbstractEmitter[Emitter2D{Float64}(1.0, 2.0, 500.0), fit])
    @test [(e.dataset, e.track_id) for e in out] == [(1, 8), (2, 7)]
end

@testset "rate matrices: rounding, and a state never left" begin
    q = [-(1e7 + 0.1 + 0.7) 1e7 0.1 0.7; 1e7 -1e7 0 0; 1 0 -1 0; 1 0 0 -1]
    @test_logs CTMC(q, 1e-6, 1)
    @test_logs CTMC(Float32[-10.1 10 0.1; 5 -5 0; 0 0 0], 0.1, 1)
    @test_logs (:warn, r"sum to zero") CTMC([-1.0 1.001; 1.0 -1.0], 0.1, 1)
    @test_logs (:warn, r"sum to zero") CTMC([-1e7 1e7+1; 1.0 -1.0], 1e-8, 1)
    bleaching = GenericFluor(1e4, [-10.1 10.0 0.1; 5.0 -5.0 0.0; 0.0 0.0 0.0])
    p = StaticSMLMConfig(density=0.2, nframes=5, ndatasets=1)
    smld, _ = @test_logs (:warn, r"never left") match_mode=:any simulate(p; molecule=bleaching)
    @test isempty(smld.emitters)
    @test_logs min_level=Base.CoreLogging.Warn simulate(p; molecule=bleaching, state1=1)
    @test_logs min_level=Base.CoreLogging.Warn simulate(p)
end

@testset "inputs that do not fit the settings warn" begin
    @test_logs (:warn, r"pattern decides") match_mode=:any simulate(
        StaticSMLMConfig(ndims=3, density=0.2, nframes=2, ndatasets=1); pattern=Nmer2D())
    run(start; kw...) = simulate(DiffusionSMLMConfig(; t_max=0.1, camera_framerate=50.0,
                                                     camera_exposure=0.02, kw...); starting_conditions=start)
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
end
