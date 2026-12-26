# Inputs that gave a wrong result without a sign through 0.7.3 and are refused or handled now, what `SimInfo` and a chain count, and
# examples of the documentation that showed something else than their text says
using SMLMSim, MicroscopePSFs, Random, Statistics, Test

@testset "checked inputs" begin
    record(x, y; photons=1.0, frame=1, track_id=1) =
        Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0; σ_xy=0.0, frame, track_id)
    ideal = IdealCamera(1:16, 1:16, 0.1)
    data(es, camera=ideal) = BasicSMLD(es, camera, 1, 1, Dict{String,Any}())

    @testset "NaN is refused" begin
        for field in (:density, :box_size, :diff_monomer, :diff_dimer, :diff_dimer_rot, :k_off, :r_react, :d_dimer, :dt, :t_max,
                      :camera_framerate, :camera_exposure, :k_bind)
            @test_throws ArgumentError DiffusionSMLMConfig(; field => NaN)
        end
        for (field, value) in (:density => NaN, :σ_psf => NaN, :framerate => NaN, :zrange => [NaN, 1.0], :zrange => [-1.0, NaN])
            @test_throws ArgumentError StaticSMLMConfig(; field => value)
        end
        @test_throws ArgumentError uniform3D(1.0, Nmer3D(), 1.0, 1.0; zrange=[NaN, 1.0])
        for f in (() -> FixedLabeling(1; efficiency=NaN), () -> PoissonLabeling(NaN), () -> PoissonLabeling(1.0; efficiency=NaN),
                  () -> BinomialLabeling(2, NaN), () -> BinomialLabeling(2, 0.5; efficiency=NaN))
            @test_throws ArgumentError f()
        end
        fluor, one = GenericFluor(photons=1e4), data([record(0.8, 0.8; photons=1000.0)])
        @test_throws ArgumentError intensity_trace(fluor, 10, NaN)
        @test_throws ArgumentError intensity_trace(fluor, 10, 10.0; burn_in=NaN)
        for kw in ((; minphotons=NaN), (; burn_in=NaN))
            @test_throws ArgumentError kinetic_model(one, fluor, 10, 10.0; kw...)
        end
        @test_throws ArgumentError kinetic_model(one, fluor, 10, NaN)
        @test_throws "γ = NaN" kinetic_model(one, GenericFluor(photons=NaN), 10, 10.0; state1=1)
        # endless light, for localizations without error, is not NaN
        bright, _ = simulate(StaticSMLMConfig(nframes=10, ndatasets=1); starting_conditions=one, molecule=GenericFluor(photons=Inf), state1=1)
        @test !isempty(bright.emitters) && all(e -> (e.x, e.y, e.σ_x) == (0.8, 0.8, 0.0), bright.emitters)
        @test_throws ArgumentError apply_noise(one, 0.13; minphotons=NaN)
        dim = data([record(0.8, 0.8; photons=NaN)])
        @test_throws "NaN" apply_noise(dim, 0.13)

        psf, scmos = GaussianPSF(0.13), SCMOSCamera(16, 16, 0.1, 1.6)
        for kw in ((;), (; poisson_noise=true), (; camera=scmos, camera_noise=true))
            @test_throws "bg is NaN" gen_images(one, psf; bg=NaN, kw...)
        end
        for kw in ((; poisson_noise=true), (; camera=scmos, camera_noise=true))
            @test_throws "image holds NaN" gen_images(dim, psf; kw...)
        end
        @test_throws "image holds NaN" poisson_noise([NaN 5.0])
        @test_throws "image holds NaN" scmos_noise([NaN 5.0], SCMOSCamera(2, 1, 0.1, 1.6))
        # limits that were allowed stay so
        @test DiffusionSMLMConfig(k_off=Inf, diff_monomer=0, r_react=0).k_off == Inf
        @test poisson_noise([-1.0 0.0]) == [0.0 0.0]
    end

    @testset "negative rates are refused" begin
        for q in ([-1.0 2.0 -1.0; 0.0 0.0 0.0; 0.0 0.0 0.0], [-1 2 -1; 0 0 0; 0 0 0], [-1.0 NaN; 1.0 -1.0], [NaN 1.0; 1.0 -1.0])
            @test_throws ArgumentError CTMC(q, 10.0, 1)
            @test_throws ArgumentError GenericFluor(photons=1e4, q=q)
        end
        @test_throws "from state 1 to state 3" GenericFluor(1e4, [-1.0 2.0 -1.0; 0.0 0.0 0.0; 0.0 0.0 0.0])
        @test_throws ArgumentError GenericFluor(photons=1e4, k_off=-5.0, k_on=1.0)
        # a rate that is 0 but for rounding is not a negative rate
        rest(k, a, b) = k * (one(k) - a - b)
        for (k, a, b) in ((1.0, 0.8, 0.2), (1e9, 0.8, 0.2), (1f0, 0.8f0, 0.2f0), (1f6, 0.8f0, 0.2f0))
            left = rest(k, a, b)
            @test left < 0
            @test CTMC([-k k left; k -k 0; 0 0 0], 10 / k, 1) isa CTMC
            @test GenericFluor(1e4, [-k k left; k -k 0; 0 0 0]) isa GenericFluor
        end
        # and a small one beside a fast one is, in numbers that are exact
        @test_throws ArgumentError CTMC([-10^9 10^9 -1; 1 -1 0; 0 0 0], 1e-9, 1)
    end

    @testset "calibration maps belong to a whole image" begin
        edges(n) = collect(0:0.1:0.1n)
        maps = SCMOSCamera(edges(2), edges(2), [100.0 200.0; 300.0 400.0], 1.0, 0.0, 1.0)
        image = zeros(2, 2)
        @test_throws DimensionMismatch scmos_noise!(view(image, 2:2, 2:2), maps)
        @test_throws DimensionMismatch scmos_noise(zeros(3, 3), maps)
        @test image == zeros(2, 2)
        @test scmos_noise(image, maps) == [100.0 200.0; 300.0 400.0]
        # a part of the sensor with its part of the map, and numbers for any size
        @test scmos_noise(zeros(1, 1), SCMOSCamera(edges(1), edges(1), [400.0;;], 1.0, 0.0, 1.0)) == [400.0;;]
        @test scmos_noise(zeros(5, 7), SCMOSCamera(edges(2), edges(2), 100.0, 1.0, 0.0, 1.0)) == fill(100.0, 5, 7)
    end

    @testset "molecules of several datasets do not pair" begin
        at(x, dataset, id; T=DiffusingEmitter2D{Float64}) = T(x, 1.0, 100.0, 0.0, 1, dataset, id, :monomer, nothing)
        two = [at(1.0, 1, 1), at(1.005, 2, 2)]
        p = DiffusionSMLMConfig(k_off=0.0, t_max=0.2)
        state = DiffusionState(two, Dict{Int,Float64}(), Dict{Int,Int}(), 0.01)
        camera = IdealCamera(1:100, 1:100, 0.1)
        for start in (two, state, BasicSMLD(two, camera, 1, 2, Dict{String,Any}()), [at(1.0, 1, 1), at(1.005, 2, 1)])
            @test_throws "several datasets" simulate(p; starting_conditions=start)
        end
        # two parts of one run, joined as datasets, are the same molecules: only the last part goes on
        part, info = simulate(p; starting_conditions=two[1:1])
        next, _ = simulate(p; starting_conditions=info.end_state)
        joined = SMLMSim.SMLMData.merge_smld([part, next]; adjust_frames=true, adjust_datasets=true)
        @test simulate(p; starting_conditions=joined)[2].n_emitters == 1
        # one dataset, whichever, still pairs, and without pairing each molecule is on its own
        smld, _ = simulate(p; starting_conditions=[at(1.0, 2, 1), at(1.005, 2, 2)])
        @test last(smld.emitters).state == :dimer && all(e -> e.dataset == 2, smld.emitters)
        smld, _ = simulate(DiffusionSMLMConfig(r_react=0.0, t_max=0.2); starting_conditions=two)
        @test sort(unique(e.dataset for e in smld.emitters)) == [1, 2]
    end

    @testset "one molecule at two heights at one time" begin
        at(z, state, partner) = DiffusingEmitter3D{Float64}(0.5, 0.5, z, 1.0, 0.0, 1, 1, 1, state, partner)
        @test_throws "two places" analyze_dimer_fraction(data([at(0.1, :monomer, nothing), at(0.9, :dimer, 2)]))
    end

    @testset "a pattern changed after it is built" begin
        sites(p) = p isa SMLMSim.Pattern3D ? (p.x, p.y, p.z) : (p.x, p.y)
        for T in (Nmer2D, Nmer3D)
            p = T(n=2, d=0.1)
            p.d = 0.2
            @test sites(p) == sites(T(n=2, d=0.2))
            p.n = 5
            @test sites(p) == sites(T(n=5, d=0.2))
        end
        for T in (Nanoruler2D, Nanoruler3D)
            p = T(n=2, spacing=0.04)
            p.spacing = 0.08
            p.n = 4
            @test sites(p) == sites(T(n=4, spacing=0.08))
        end
        # as in a run
        p = Nmer2D(n=2, d=0.1)
        p.d = 0.2
        Random.seed!(91)
        _, info = simulate(StaticSMLMConfig(density=0.5, nframes=1, ndatasets=1); pattern=p)
        a, b = Iterators.filter(ab -> ab[1].id == ab[2].id, zip(info.smld_true.emitters, info.smld_true.emitters[2:end])) |> first
        @test hypot(a.x - b.x, a.y - b.y) ≈ 0.2
        # sites placed by hand stay, whatever is set before and after them, and so do rotated ones
        x, y = [0.0, 0.1, 0.3], [0.0, 0.0, 0.1]
        for order in ((:x, :y, :n), (:n, :x, :y), (:y, :n, :x)), T in (Nmer2D, Nmer3D, Nanoruler2D)
            p = T()
            for name in order; setproperty!(p, name, (; x, y, n=3)[name]); end
            @test (p.x, p.y, p.n) == (x, y, 3)
        end
        p = Nmer2D()
        p.x .*= 0.5
        squeezed = copy(p.x)
        p.d = 0.2
        @test p.x == squeezed && p.d == 0.2
    end

    @testset "Float32 rates and frame rates" begin
        steady = GenericFluor(2500.0, [-1e-9 1e-9; 1e-9 -1e-9])
        one = data([record(0.8, 0.8)])
        for rate in (50f0, 50.0, 50)
            @test length(kinetic_model(one, steady, 1000, rate; state1=1, minphotons=50.0).emitters) == 1000      # 50 photons in every frame
        end
        @test maximum(abs, intensity_trace(steady, 20_000, 50f0) .- 50) < 1e-6
        # a slow rate beside a fast one: 1 bright, 2 dark for a short time, 3 for a long time
        q = [-(1e6 + 1e-2) 1e6 1e-2; 1e6 -1e6 0.0; 1e-3 0.0 -1e-3]
        for T in (Float32, Float64)
            @test SMLMSim.Core.compute_equilibrium_distribution(T.(q)) ≈ [1, 1, 10] ./ 12 rtol = 1e-6
        end
    end

    @testset "the frames of a trace cost no more than their numbers" begin
        # The loop over the frames must know the number type of the chain; looked up in every frame it took about 100 bytes for each
        # and 20 times as long
        bytes(f, n, rate) = @allocated intensity_trace(f, n, rate)
        for q in ([-1e-9 1e-9; 1e-9 -1e-9], Float32[-1f-9 1f-9; 1f-9 -1f-9])
            steady = GenericFluor(2500.0, q)
            bytes(steady, 10, 50.0)
            @test bytes(steady, 100_000, 50.0) < 1.5 * 8 * 100_000
        end
    end

    @testset "a dead pixel reads its offset, or 0" begin
        n = 12
        maps(value) = (g = fill(0.5, n, n); g[3, 4] = value; g)
        camera(gain) = SCMOSCamera(n, n, 0.1, 1.5; offset=100.0, gain)
        for line_noise in (nothing, LineNoise(sd=0.4), LineNoise(sd=0.4, dims=1))
            read(gain) = (Random.seed!(93); scmos_noise(fill(50.0, n, n), camera(gain); line_noise))
            live, dead, marked = read(maps(0.5)), read(maps(0.0)), read(maps(NaN))
            @test dead[3, 4] == marked[3, 4] == 100
            @test dead == marked
            @test count(dead .!= live) == 1                 # the other pixels keep their numbers
            # an offset or a read noise that is not finite: the pixel reads 0, the others as they would without the mark
            for name in (:offset, :readnoise), value in (NaN, Inf, -Inf)
                marks = fill(name == :offset ? 100.0 : 1.5, n, n); marks[3, 4] = value
                cam = SCMOSCamera(0.1 .* (0:n), 0.1 .* (0:n); (offset=100.0, readnoise=1.5, gain=0.5, (name => marks,)...)...)
                image = (Random.seed!(93); scmos_noise(fill(50.0, n, n), cam; line_noise))
                @test image[3, 4] == 0 && all(isfinite, image)
                @test minimum(image[k] for k in CartesianIndices(image) if k != CartesianIndex(3, 4)) > 120
                name == :offset && @test count(image .!= live) == 1
            end
        end
        # through the images, as a molecule sees it
        run = data([record(0.35, 0.25; photons=500.0)], camera(maps(0.0)))
        image = gen_images(run, GaussianPSF(0.13); camera_noise=true)[1]
        @test all(isfinite, image) && image[3, 4, 1] == 100 && maximum(image) > 110
    end

    @testset "a chain counts what happens before its end" begin
        Random.seed!(92)
        shown(c) = sprint(show, MIME"text/plain"(), c)
        c = CTMC([-1.0 1.0; 1.0 -1.0], 0.01, 1)
        @test length(c.states) == 2 && c.transition_times[2] > 0.01        # the entry that closes the last interval
        @test occursin("Number of transitions: 0", shown(c)) && occursin("Final state: 1", shown(c)) && !occursin("→", shown(c))
        @test occursin("unique states: 1", shown(c))
        @test occursin(" 0 transitions", sprint(show, c))
        c = CTMC([-1.0 1.0; 1.0 -1.0], 6.0, 1)
        n = count(<=(6.0), c.transition_times) - 1
        @test n > 0 && occursin("Number of transitions: $n\n", shown(c)) && occursin("Final state: $(get_state(c, 6.0))", shown(c))
        # a state that is never left: nothing is past the end
        c = CTMC([-100.0 100.0; 0.0 0.0], 10.0, 1)
        @test occursin("Number of transitions: 1\n", shown(c)) && occursin("Final state: 2", shown(c))
    end

    @testset "the number of molecules" begin
        Random.seed!(93)
        params = StaticSMLMConfig(nframes=10, ndatasets=1)
        one = [record(5.0, 5.0; frame=k) for k in 1:100]
        @test simulate(params; starting_conditions=one, state1=1)[2].n_emitters == 1
        unlinked = [record(5.0, 5.0; track_id=0) for _ in 1:3]
        @test simulate(params; starting_conditions=[one; unlinked], state1=1)[2].n_emitters == 4
        _, info = simulate(params; pattern=Nmer2D())
        @test info.n_emitters == length(info.smld_true.emitters)
        smld, info = simulate(DiffusionSMLMConfig(t_max=1.0); override_count=5)
        @test info.n_emitters == 5 && info.n_localizations == 5 * 10 * smld.metadata["n_substeps"]
    end

    # Examples of the documentation, run as they are written but for the plots
    text(parts...) = read(joinpath(pkgdir(SMLMSim), parts...), String)
    between(s, a, b) = (i = findfirst(a, s); s[first(i):prevind(s, first(findnext(b, s, last(i))))])
    run_in(m, code) = include_string(m, code)

    @testset "examples: images and the molecules in them" begin
        page = text("docs", "src", "static", "examples.md")
        m = Module()
        Random.seed!(94)
        run_in(m, "using SMLMSim, MicroscopePSFs\n" * between(between(page, "## Generating Microscope Images", "## Advanced"), "# Create camera", "# Display a single"))
        run_in(m, between(page, "frame20_emitters = ", "x = [e.x for e in frame20"))
        info = m.info
        @test all(e -> e.dataset == 1, m.frame20_emitters)
        clean, _ = gen_images(info.smld_model, GaussianPSF(0.15))
        inside(e) = 0.1 < e.x < 12.7 && 0.1 < e.y < 12.7
        for k in 1:10
            lit = filter(e -> e.frame == k && inside(e), info.smld_model.emitters)
            @test all(e -> clean[ceil(Int, e.y / 0.1), ceil(Int, e.x / 0.1), k] > 0.05 * e.photons, lit)
        end
        @test !occursin("emitters per μm²", page)
        config = StaticSMLMConfig()
        @test occursin("patterns/μm²", sprint(show, config)) && occursin("patterns/μm²", sprint(show, MIME"text/plain"(), config))

        # the passage on light from beyond the camera
        page = text("docs", "src", "images.md")
        m = Module()
        run_in(m, "using SMLMSim, MicroscopePSFs\n" * between(page, "params = StaticSMLMConfig(density=1.0, σ_psf=0.13, nframes=1000", "# Run simulation") * "psf = GaussianPSF(0.15)\n")
        run_in(m, between(page, "camera = IdealCamera(64, 64, 0.1) ", "```"))
        run_in(m, between(page, "on_image(e) =", "```"))
        @test all(e -> e.dataset == 1, m.truth) && maximum(e -> e.dataset, m.info.smld_model.emitters) == 1
        @test !isempty(m.truth) && size(m.images) == (64, 64, 1000)
    end

    @testset "examples: calibration maps, labeling, a spline that covers its molecules" begin
        page = text("docs", "src", "images.md")
        m = Module()
        Random.seed!(95)
        # the page has `info` and `psf` from its first sCMOS example
        run_in(m, """using SMLMSim, MicroscopePSFs
            psf = GaussianPSF(0.15)
            _, info = simulate(StaticSMLMConfig(nframes=2, ndatasets=1); camera=SCMOSCamera(128, 128, 0.1, 1.6))""")
        run_in(m, between(page, "# IdealCamera: Use with poisson_noise", "```"))
        run_in(m, between(page, "# Create per-pixel calibration maps", "```"))
        @test cor(vec(m.images[:, :, 1]), vec(m.offset_map)) > 0.5
        run_in(m, between(page, "noise = LineNoise(", "```"))
        @test cor(vec(m.images[:, :, 1]), vec(m.offset_map)) > 0.5

        # the README's labeling example, after its diffusion example
        m = Module()
        run_in(m, "using SMLMSim\nparams = DiffusionSMLMConfig(t_max=0.1)")
        run_in(m, between(text("README.md"), "# Default: exactly 1 fluorophore per site", "```"))
        @test m.info.n_patterns > 0

        # the overview's 3D example: every molecule within the z range of its spline
        page = text("api_overview.md")
        m = Module()
        run_in(m, "using SMLMSim")
        run_in(m, between(page, "mutable struct DoubleRing3D", "# Create camera and parameters"))
        run_in(m, between(page, "# Create camera and parameters\n", "# Generate images with a 3D"))
        run_in(m, between(page, "xy_sampling, z_sampling", "psf_spline = "))
        z = [e.z for e in m.info.smld_true.emitters]
        @test length(z) > 300 && any(>(1), z) && all(x -> first(m.z_range) <= x <= last(m.z_range), z)
    end
end
