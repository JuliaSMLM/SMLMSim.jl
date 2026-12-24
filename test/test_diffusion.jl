using SMLMSim, Test, Distributions, LinearAlgebra, Statistics, MicroscopePSFs, Random

# A reference answer only these tests use; the package's step measures with its own distance
# helpers. The Euclidean distance between two emitters of one type, in their coordinate type:
ref_distance(e1::DiffusingEmitter2D{T}, e2::DiffusingEmitter2D{T}) where {T} =
    sqrt((e1.x - e2.x)^2 + (e1.y - e2.y)^2)
ref_distance(e1::DiffusingEmitter3D{T}, e2::DiffusingEmitter3D{T}) where {T} =
    sqrt((e1.x - e2.x)^2 + (e1.y - e2.y)^2 + (e1.z - e2.z)^2)

@testset "Diffusion SMLM" begin
    # Create diffusion simulation parameters
    params = DiffusionSMLMConfig(
        density = 0.5,             # molecules per μm²
        box_size = 5.0,            # 5μm box
        diff_monomer = 0.1,        # μm²/s
        diff_dimer = 0.05,         # μm²/s 
        diff_dimer_rot = 0.1,      # rad²/s
        k_off = 1.0,               # s⁻¹
        r_react = 0.015,           # reaction radius in μm
        d_dimer = 0.03,            # monomer separation in dimer in μm
        dt = 0.001,                # time step in s
        t_max = 0.1,               # short simulation for testing
        boundary = "periodic",     # periodic boundary conditions
        ndims = 2,                 # 2D simulation
        camera_framerate = 100.0,  # frames per second
        camera_exposure = 0.01     # exposure time in s
    )
    
    # Test parameters
    @test params.density == 0.5
    @test params.box_size == 5.0
    @test params.diff_monomer == 0.1
    @test params.diff_dimer == 0.05
    @test params.diff_dimer_rot == 0.1
    @test params.k_off == 1.0
    @test params.r_react == 0.015
    @test params.d_dimer == 0.03
    @test params.dt == 0.001
    @test params.t_max == 0.1
    @test params.boundary == "periodic"
    @test params.ndims == 2
    @test params.camera_framerate == 100.0
    @test params.camera_exposure == 0.01
    
    # Test simulation (using a smaller system for faster tests)
    small_params = DiffusionSMLMConfig(
        density = 0.5,             # molecules per μm²
        box_size = 2.0,            # 2μm box for faster tests
        diff_monomer = 0.1,        # μm²/s
        diff_dimer = 0.05,         # μm²/s
        diff_dimer_rot = 0.1,      # rad²/s
        k_off = 1.0,               # s⁻¹
        r_react = 0.015,           # μm
        d_dimer = 0.03,            # μm
        dt = 0.001,                # s
        t_max = 0.1,               # s
        boundary = "periodic",     # periodic boundary conditions
        ndims = 2,                 # 2D simulation
        camera_framerate = 100.0,  # frames per second
        camera_exposure = 0.01     # s
    )
    
    # Calculate expected number of molecules based on density and box size
    expected_n_molecules = round(Int, small_params.density * small_params.box_size^2)

    # Run simulation. Seeded (2026-09-29): unseeded, this 2-molecule run forms a pair in about 1% of runs, which
    # tripped the partner lookup in "Physical Constraints" below. Seed 32 is one that forms a pair.
    Random.seed!(32)
    result, info = simulate(small_params)

    # Check SimInfo
    @test isa(info, SimInfo)
    @test info.elapsed_s > 0
    @test info.backend == :cpu
    @test info.n_emitters > 0

    # From our earlier check, we know result is a BasicSMLD, not a structure with trajectories
    # Let's test the SMLD properties instead

    # Test that we have emitters in our simulation result
    @test !isempty(result)

    # Test metadata
    @test haskey(result.metadata, "simulation_type")

    # Check that emitters have proper physical units
    if !isempty(result.emitters)
        e = result.emitters[1]
        @test e.x >= 0 && e.x <= small_params.box_size
        @test e.y >= 0 && e.y <= small_params.box_size
        if small_params.ndims == 3
            @test e.z >= 0 && e.z <= small_params.box_size
        end
    end

    # Test camera integration with diffusion results
    if !isempty(result) && result.camera !== nothing
        # Create a PSF model
        psf = GaussianPSF(0.13)  # 130 nm PSF width

        # Generate camera images
        images, img_info = gen_images(result, psf)

        # Verify we have at least one frame
        @test size(images, 3) > 0
        @test isa(img_info, ImageInfo)
    end
    
    @testset "Diffusion Analysis Functions" begin
        # Create a simple test SMLD with diffusing emitters
        camera = IdealCamera(32, 32, 0.1)
        
        # Create both monomer and dimer emitters
        emitters = Vector{DiffusingEmitter2D{Float64}}()
        
        # Monomers
        push!(emitters, DiffusingEmitter2D{Float64}(1.0, 1.0, 1000.0, 0.1, 1, 1, 1, :monomer, nothing))
        push!(emitters, DiffusingEmitter2D{Float64}(2.0, 2.0, 1000.0, 0.1, 1, 1, 2, :monomer, nothing))
        push!(emitters, DiffusingEmitter2D{Float64}(3.0, 3.0, 1000.0, 0.2, 2, 1, 3, :monomer, nothing))
        
        # Dimers (pairs that reference each other)
        push!(emitters, DiffusingEmitter2D{Float64}(4.0, 4.0, 1000.0, 0.1, 1, 1, 4, :dimer, 5))
        push!(emitters, DiffusingEmitter2D{Float64}(4.05, 4.05, 1000.0, 0.1, 1, 1, 5, :dimer, 4))
        push!(emitters, DiffusingEmitter2D{Float64}(5.0, 5.0, 1000.0, 0.2, 2, 1, 6, :dimer, 7))
        push!(emitters, DiffusingEmitter2D{Float64}(5.05, 5.05, 1000.0, 0.2, 2, 1, 7, :dimer, 6))
        
        # Create test SMLD
        test_smld = BasicSMLD(emitters, camera, 2, 1)
        
        # Test get_dimers function
        @testset "get_dimers" begin
            dimer_smld = SMLMSim.get_dimers(test_smld)
            @test isa(dimer_smld, BasicSMLD)
            @test length(dimer_smld.emitters) == 4  # Should have 4 dimer emitters
            @test all(e -> e.state == :dimer, dimer_smld.emitters)
            
            # Check that all partners are included
            dimer_ids = [e.track_id for e in dimer_smld.emitters]
            partner_ids = [e.partner_id for e in dimer_smld.emitters]
            @test all(id -> id in dimer_ids, partner_ids)
        end
        
        # Test get_monomers function
        @testset "get_monomers" begin
            monomer_smld = get_monomers(test_smld)
            @test isa(monomer_smld, BasicSMLD)
            @test length(monomer_smld.emitters) == 3  # Should have 3 monomer emitters
            @test all(e -> e.state == :monomer, monomer_smld.emitters)
            @test all(e -> e.partner_id === nothing, monomer_smld.emitters)
        end
        
        # Test analyze_dimer_fraction function
        @testset "analyze_dimer_fraction" begin
            frames, fractions = analyze_dimer_fraction(test_smld)
            @test isa(frames, Vector{Int})
            @test isa(fractions, Vector{Float64})
            @test length(frames) == length(fractions)
            @test length(frames) == 2  # Should have 2 frames
            
            # Exposure-averaged fraction of molecules bound: 2 of 4, then 2 of 3.
            @test fractions[1] == 0.5
            @test fractions[2] ≈ 2 / 3
        end
        
        # Test analyze_dimer_lifetime function
        @testset "analyze_dimer_lifetime" begin
            # Create emitters that show a dimer forming and then breaking
            emitters_timeline = Vector{DiffusingEmitter2D{Float64}}()
            
            # Monomer initially at t=0.0
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.0, 1.0, 1000.0, 0.0, 1, 1, 1, :monomer, nothing))
            
            # Dimer at t=0.1
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.0, 1.0, 1000.0, 0.1, 2, 1, 1, :dimer, 2))
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.05, 1.05, 1000.0, 0.1, 2, 1, 2, :dimer, 1))
            
            # Still dimer at t=0.2
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.1, 1.1, 1000.0, 0.2, 3, 1, 1, :dimer, 2))
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.15, 1.15, 1000.0, 0.2, 3, 1, 2, :dimer, 1))
            
            # Monomer again at t=0.3
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.2, 1.2, 1000.0, 0.3, 4, 1, 1, :monomer, nothing))
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.8, 1.8, 1000.0, 0.3, 4, 1, 2, :monomer, nothing))
            
            # Create test SMLD
            # Convert DiffusionSMLMConfig to Dict{String, Any} to match constructor signature
            metadata = Dict{String, Any}("simulation_parameters" => DiffusionSMLMConfig(camera_framerate=10.0))
            timeline_smld = BasicSMLD(emitters_timeline, camera, 4, 1, metadata)
            
            # Test lifetime calculation
            lifetime = analyze_dimer_lifetime(timeline_smld)
            @test isa(lifetime, Float64)
            @test isapprox(lifetime, 0.2)  # Dimer lasted from t=0.1 to t=0.3
        end
        
        # Test track_state_changes function
        @testset "track_state_changes" begin
            # Use the same timeline data
            emitters_timeline = Vector{DiffusingEmitter2D{Float64}}()
            
            # Monomer initially at t=0.0
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.0, 1.0, 1000.0, 0.0, 1, 1, 1, :monomer, nothing))
            
            # Dimer at t=0.1
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.0, 1.0, 1000.0, 0.1, 2, 1, 1, :dimer, 2))
            
            # Still dimer at t=0.2
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.1, 1.1, 1000.0, 0.2, 3, 1, 1, :dimer, 2))
            
            # Monomer again at t=0.3
            push!(emitters_timeline, DiffusingEmitter2D{Float64}(1.2, 1.2, 1000.0, 0.3, 4, 1, 1, :monomer, nothing))
            
            # Create test SMLD
            state_smld = BasicSMLD(emitters_timeline, camera, 4, 1)
            
            # Skip this test if track_state_changes function isn't available
            if isdefined(SMLMSim.InteractionDiffusion, :track_state_changes)
                # Use fully qualified name
                state_history = SMLMSim.InteractionDiffusion.track_state_changes(state_smld)
                @test isa(state_history, Dict{Int, Vector{Tuple{Int, Symbol}}})
                @test haskey(state_history, 1)  # Should have entry for molecule ID 1
                
                # Check state sequence
                @test length(state_history[1]) == 3  # monomer -> dimer -> monomer (3 states, 2 changes)
                @test state_history[1][1][2] == :monomer
                @test state_history[1][2][2] == :dimer
                @test state_history[1][3][2] == :monomer
            else
                @info "track_state_changes function is not available - skipping test"
            end
        end
        
        # Test physical constraints
        @testset "Physical Constraints" begin
            # Use `result` from the outer scope (already unpacked)
            smld_result = result
            if !isempty(smld_result.emitters)
                # Check that all emitters are within the box boundaries
                @test all(e -> 0 <= e.x <= small_params.box_size, smld_result.emitters)
                @test all(e -> 0 <= e.y <= small_params.box_size, smld_result.emitters)

                # Get dimers
                dimer_emitters = filter(e -> e.state == :dimer, smld_result.emitters)

                # Check that dimers reference each other correctly: a bound pair exists, and every dimer
                # record names a partner whose record at the same time exists and names it back
                @test !isempty(dimer_emitters)
                n_bad_partner = 0
                for e in dimer_emitters
                    # Find the partner's record at the same time. Since v0.7.1 this took the partner's first
                    # record anywhere in the SMLD, a monomer whenever the pair formed after t = 0.
                    partner = isnothing(e.partner_id) ? nothing :
                        findfirst(p -> p.track_id == e.partner_id && p.timestamp == e.timestamp, smld_result.emitters)
                    ok = !isnothing(partner) && smld_result.emitters[partner].partner_id == e.track_id &&
                         smld_result.emitters[partner].state == :dimer
                    ok || (n_bad_partner += 1)
                end
                @test n_bad_partner == 0
            end
        end
    end
end
@testset "Diffusion photon accounting" begin
    cam32 = IdealCamera(1:32, 1:32, 0.078)
    psf = GaussianPSF(0.0936)
    static_params(; dt, t_max=0.1, exposure=0.01, box_size=2.5, kwargs...) = DiffusionSMLMConfig(
        density=1.0, box_size=box_size, diff_monomer=0.0, diff_dimer=0.0, dt=dt, t_max=t_max,
        camera_framerate=100.0, camera_exposure=exposure; kwargs...)
    nrec(smld, f) = count(e -> e.frame == f, smld.emitters)

    @testset "(a) records per frame" begin
        for dt in (1e-3, 1.25e-3, 2.5e-3)
            Random.seed!(1)
            smld, _ = simulate(static_params(dt=dt); γ=1e4, override_count=1, camera=cam32)
            @test smld.n_frames == 10
            @test all(nrec(smld, f) == round(Int, 0.01 / dt) for f in 1:10)
            @test smld.metadata["n_substeps"] == round(Int, 0.01 / dt)
        end
        Random.seed!(1)
        smld, _ = simulate(static_params(dt=1e-3, exposure=0.005); γ=1e4, override_count=1, camera=cam32)
        @test smld.n_frames == 10
        @test all(nrec(smld, f) == 5 for f in 1:10)
        for f in 1:10
            ts = [e.timestamp for e in smld.emitters if e.frame == f]
            @test ts ≈ (f - 1) * 0.01 .+ (0:4) .* 1e-3 atol=1e-12
        end
    end

    @testset "(b) photons in records" begin
        Random.seed!(2)
        smld, _ = simulate(static_params(dt=1.25e-3); γ=1e4, override_count=3, camera=cam32)
        @test smld.metadata["γ"] == 1e4
        @test all(e -> e.photons ≈ 12.5, smld.emitters)
        for f in 1:smld.n_frames, id in 1:3
            @test sum(e.photons for e in smld.emitters if e.frame == f && e.track_id == id) ≈ 100.0 rtol=1e-12
        end
        smld, _ = simulate(static_params(dt=1e-3, exposure=0.005); γ=2e4, override_count=2, camera=cam32)
        for f in 1:smld.n_frames, id in 1:2
            @test sum(e.photons for e in smld.emitters if e.frame == f && e.track_id == id) ≈ 100.0 rtol=1e-12
        end
    end

    @testset "(c) photons in images" begin
        cam64 = IdealCamera(1:64, 1:64, 0.078)
        c = 64 * 0.078 / 2
        Random.seed!(3)
        e0 = DiffusingEmitter2D{Float64}(c, c, 100.0, 0.0, 1, 1, 1, :monomer, nothing)
        for (dt, exposure, γ) in ((1.25e-3, 0.01, 1e4), (1e-3, 0.005, 2e4))
            smld, _ = simulate(static_params(dt=dt, exposure=exposure, box_size=64 * 0.078); γ=γ,
                               starting_conditions=[e0], camera=cam64)
            imgs, _ = gen_images(smld, psf; support=Inf)
            for f in 1:smld.n_frames
                @test sum(imgs[:, :, f]) ≈ 100.0 rtol=0.01
            end
        end
    end

    @testset "(d) continuation" begin
        Random.seed!(4)
        p = static_params(dt=1.25e-3, diff_monomer=0.5, t_max=0.05)
        smld, _ = simulate(p; γ=1e4, override_count=4, camera=cam32)
        n_sub = 8
        fs = extract_end_state(smld)
        @test fs isa BasicSMLD
        @test length(fs.emitters) == 4
        @test sort([e.track_id for e in fs.emitters]) == 1:4
        @test all(e -> e.photons ≈ 12.5, fs.emitters)
        @test fs.metadata["γ"] == 1e4
        @test fs.n_frames == 1 && all(e -> e.frame == 1, fs.emitters)
        # exact end state: one step past the last record, at the next frame's start
        t_end = smld.n_frames * 8 * p.dt
        for e in fs.emitters
            last_rec = last(filter(r -> r.track_id == e.track_id, smld.emitters))
            @test e.timestamp ≈ t_end
            @test (e.x, e.y) != (last_rec.x, last_rec.y)
        end
        # fallback without metadata: latest record per track, photons unchanged
        fb = extract_end_state(BasicSMLD(smld.emitters, smld.camera, smld.n_frames, smld.n_datasets))
        @test length(fb.emitters) == 4
        for e in fb.emitters
            recs = filter(r -> r.frame == smld.n_frames && r.track_id == e.track_id, smld.emitters)
            latest = recs[argmax([r.timestamp for r in recs])]
            @test e.timestamp == latest.timestamp && e.x == latest.x && e.y == latest.y
            @test e.photons == latest.photons
        end
        # idempotent
        @test extract_end_state(fs).emitters == fs.emitters
        smld2, _ = simulate(p; starting_conditions=smld, camera=cam32)
        @test all(nrec(smld2, f) == 4 * 8 for f in 1:smld2.n_frames)
        @test all(e -> e.photons ≈ 12.5, smld2.emitters)
        @test smld2.metadata["γ"] == 1e4
        smld2b, _ = simulate(p; γ=2e4, starting_conditions=smld, camera=cam32)
        @test all(e -> e.photons ≈ 25.0, smld2b.emitters)
        @test all(e -> e.frame == 1 ? e.timestamp < 0.01 : true, smld2.emitters)
        smld3, _ = simulate(p; starting_conditions=fs.emitters, camera=cam32)
        @test all(e -> e.photons ≈ 1e4 * p.dt, smld3.emitters)
        @test fb.emitters[1].photons ≈ 12.5
        @test_throws ArgumentError simulate(p; photons=100.0, γ=1e4, override_count=1, camera=cam32)
        @test_throws ArgumentError simulate(p; γ=-1.0, override_count=1, camera=cam32)
        @test_throws ArgumentError simulate(p; γ=NaN, override_count=1, camera=cam32)
        # repeated track_id in a Vector: latest record per track, with a warning
        e1 = fs.emitters[1]
        older = DiffusingEmitter2D{Float64}(e1.x + 0.1, e1.y, e1.photons, e1.timestamp - 0.01, 1, 1, e1.track_id, :monomer, nothing)
        smldd = @test_logs (:warn, r"deduplicated to the latest record per track") match_mode=:any simulate(
            p; starting_conditions=[older, e1, fs.emitters[2]], override_count=1, camera=cam32)[1]
        @test length(unique(e.track_id for e in smldd.emitters)) == 2
        @test all(nrec(smldd, f) == 2 * 8 for f in 1:smldd.n_frames)
        # a Vector cannot carry D
        pm = static_params(dt=1.25e-3, t_max=0.02, monomer_mobility=[(0.5, 0.0), (0.5, 0.2)])
        @test_logs (:warn, r"fresh monomer_mobility") match_mode=:any simulate(pm; starting_conditions=fs.emitters, camera=cam32)
        # orphan and asymmetric dimers become monomers, with a warning
        orphan = [DiffusingEmitter2D{Float64}(1.0, 1.0, 100.0, 0.0, 1, 1, 1, :dimer, 2),
                  DiffusingEmitter2D{Float64}(1.5, 1.0, 100.0, 0.0, 1, 1, 3, :dimer, 4),
                  DiffusingEmitter2D{Float64}(1.53, 1.0, 100.0, 0.0, 1, 1, 4, :monomer, nothing)]
        smldo = @test_logs (:warn, r"without a matching dimer partner") match_mode=:any simulate(
            static_params(dt=1.25e-3, k_off=0.0, r_react=1e-6, t_max=0.02);
            starting_conditions=orphan, camera=cam32)[1]
        @test all(nrec(smldo, f) == 3 * 8 for f in 1:smldo.n_frames)
        @test all(e -> e.state == :monomer && e.partner_id === nothing, smldo.emitters)
        # shorter than one frame: one frame, with a warning
        smlds = @test_logs (:warn, r"shorter than one frame period") match_mode=:any simulate(
            static_params(dt=1e-3, t_max=0.005); override_count=1, camera=cam32)[1]
        @test smlds.n_frames == 1 && nrec(smlds, 1) == 10
    end

    @testset "(e) timing warnings" begin
        # exposure 4.4 ms with dt = 1 ms: round(4.4) = 4 sub-steps (effective exposure 4 ms)
        smld = @test_logs (:warn, r"camera_exposure=0.0044 is not an integer multiple") match_mode=:any simulate(
            static_params(dt=1e-3, exposure=0.0044); override_count=1, camera=cam32)[1]
        @test smld.n_frames == 10 && all(nrec(smld, f) == 4 for f in 1:smld.n_frames)
        # frame period 10 ms is not a multiple of 3 ms: 3 steps per frame; exposure 9 ms -> 3 sub-steps
        smld = @test_logs (:warn, r"frame period.*not an integer multiple") match_mode=:any simulate(
            static_params(dt=0.003, exposure=0.009); override_count=1, camera=cam32)[1]
        @test all(nrec(smld, f) == 3 for f in 1:smld.n_frames)
        # exposure longer than the frame period is capped at the frame period
        smld = @test_logs (:warn, r"capping the exposure at the frame period") match_mode=:any simulate(
            static_params(dt=1e-3, exposure=0.02); override_count=1, camera=cam32)[1]
        @test all(nrec(smld, f) == 10 for f in 1:smld.n_frames)
    end

    @testset "(h) photons deprecation and defaults" begin
        p = static_params(dt=1.25e-3, diff_monomer=0.3, t_max=0.05)
        cam = cam32
        Random.seed!(11)
        sp, _ = @test_logs (:warn, r"photons keyword is deprecated") match_mode=:any simulate(
            p; photons=100.0, override_count=3, camera=cam)
        @test all(e -> e.photons == 100.0, sp.emitters)
        @test sp.metadata["γ"] ≈ 100.0 / p.dt
        Random.seed!(11)
        sg, _ = simulate(p; γ=100.0 / p.dt, override_count=3, camera=cam)
        @test [e.photons for e in sg.emitters] ≈ [e.photons for e in sp.emitters]
        @test [(e.x, e.y, e.track_id) for e in sg.emitters] == [(e.x, e.y, e.track_id) for e in sp.emitters]
        # no keyword: 1000 photons per record, as in 0.7
        sd, _ = simulate(p; override_count=3, camera=cam)
        @test all(e -> e.photons == 1000.0, sd.emitters)
        @test sd.metadata["γ"] ≈ 1000.0 / p.dt
        # both keywords
        @test_throws ArgumentError simulate(p; photons=100.0, γ=1e4, override_count=1, camera=cam)
        # Vector starting conditions keep their own photons, also with the deprecated photons keyword
        st = [DiffusingEmitter2D{Float64}(1.0, 1.0, 77.0, 0.0, 1, 1, 1, :monomer, nothing)]
        sv, _ = simulate(p; starting_conditions=st, camera=cam)
        @test all(e -> e.photons == 77.0, sv.emitters)
        sv, _ = simulate(p; starting_conditions=st, photons=5.0, camera=cam)
        @test all(e -> e.photons == 77.0, sv.emitters)
        sv, _ = simulate(p; starting_conditions=st, γ=2e4, camera=cam)
        @test all(e -> e.photons ≈ 2e4 * p.dt, sv.emitters)
        # SMLD continuation keeps photons and γ
        sc, _ = simulate(p; starting_conditions=sp, camera=cam)
        @test all(e -> e.photons == 100.0, sc.emitters)
        @test sc.metadata["γ"] ≈ 100.0 / p.dt
    end

    @testset "(i) initialize_emitters" begin
        p = static_params(dt=1.25e-3)
        em = @test_logs (:warn, r"positional photons argument is deprecated") match_mode=:any SMLMSim.InteractionDiffusion.initialize_emitters(p, 1000.0; override_count=3)
        @test length(em) == 3 && all(e -> e.photons == 1000.0, em)
        em = SMLMSim.InteractionDiffusion.initialize_emitters(p; γ=1e4, override_count=3)
        @test all(e -> e.photons ≈ 1e4 * p.dt, em)
        em = SMLMSim.InteractionDiffusion.initialize_emitters(p; override_count=2)
        @test all(e -> e.photons == 1000.0, em)
        @test_throws ArgumentError SMLMSim.InteractionDiffusion.initialize_emitters(p, 1000.0; γ=1e4)
    end

    @testset "convert_to_diffusing_emitters" begin
        # the workflow its docstring shows: static emitters as diffusion starting conditions
        Random.seed!(21)
        smld_static, _ = simulate(StaticSMLMConfig(nframes=2, ndatasets=1))
        de = SMLMSim.InteractionDiffusion.convert_to_diffusing_emitters(smld_static.emitters)
        @test length(de) == length(smld_static.emitters) && all(e -> e.state == :monomer, de)
        sd, _ = simulate(DiffusionSMLMConfig(t_max=0.2); starting_conditions=de)
        @test length(sd.emitters) > 0
    end

    @testset "(j) final-state functions" begin
        p = static_params(dt=1.25e-3, diff_monomer=0.5, t_max=0.05)
        Random.seed!(12)
        smld, _ = simulate(p; γ=1e4, override_count=4, camera=cam32)
        fv = @test_logs (:warn, r"extract_final_state is deprecated") match_mode=:any extract_final_state(smld)
        @test fv isa Vector
        @test [e.track_id for e in fv] == 1:4
        for e in fv
            recs = filter(r -> r.frame == smld.n_frames && r.track_id == e.track_id, smld.emitters)
            latest = recs[argmax([r.timestamp for r in recs])]
            @test e == latest
        end
        es = extract_end_state(smld)
        @test es isa BasicSMLD && es.n_frames == 1
        @test extract_end_state(es).emitters == es.emitters
        @test es.metadata["γ"] == 1e4
        # the Vector still works as starting_conditions
        sv, _ = simulate(p; starting_conditions=fv, camera=cam32)
        @test all(nrec(sv, f) == 4 * 8 for f in 1:sv.n_frames)
        # continuation from the SMLD keeps D and γ
        pm = static_params(dt=1.25e-3, t_max=0.02, monomer_mobility=[(0.5, 0.0), (0.5, 0.2)])
        sm, _ = simulate(pm; γ=3e4, override_count=6, camera=cam32)
        sm2, _ = simulate(pm; starting_conditions=sm, camera=cam32)
        @test sm2.metadata["monomer_D"] == sm.metadata["monomer_D"]
        @test sm2.metadata["γ"] == 3e4
    end

    @testset "(k) review fixes" begin
        SD = SMLMSim.SMLMData
        restamp_frame(e) = DiffusingEmitter2D{Float64}(e.x, e.y, e.photons, e.timestamp, 1, e.dataset, e.track_id, e.state, e.partner_id)
        p = static_params(dt=1.25e-3, diff_monomer=0.5, t_max=0.1)
        Random.seed!(21)
        smld, _ = simulate(p; γ=1e4, override_count=5, camera=cam32)
        @test smld.metadata["last_frame_latest"] == SMLMSim.InteractionDiffusion._last_frame_latest(smld.emitters)
        # unfiltered SMLD resumes at the exact stored end state
        @test [(e.x, e.y) for e in extract_end_state(smld).emitters] ==
              [(e.x, e.y) for e in smld.metadata["final_state"]]

        # filter_frames: latest frame-5 record per track, same number of tracks
        sf = SD.filter_frames(smld, 1:5)
        es = extract_end_state(sf)
        @test length(es.emitters) == 5
        for e in es.emitters
            recs = filter(r -> r.frame == 5 && r.track_id == e.track_id, sf.emitters)
            latest = recs[argmax([r.timestamp for r in recs])]
            @test (e.x, e.y, e.photons) == (latest.x, latest.y, latest.photons)
        end

        # ROI filter that leaves a known set of tracks in the last frame
        # Stopgap (2026-09-29, decision 0032): SMLMData 0.7.0 filter_roi (src/core/filters.jl:130 and :149)
        # dispatches on the concrete Emitter2D/Emitter3D types, so it throws on DiffusingEmitter2D. The fix
        # (hasfield(eltype, :z), or AbstractEmitter2D/3D) is owed in an SMLMData patch release; this hand
        # filter is replaced by SD.filter_roi when that release lands.
        # x <= 1.5 keeps only tracks 4 and 5 in frame 10 (seed 21, printed by dev/outputs/codex36/disc.jl)
        sr = typeof(smld)(filter(e -> e.x <= 1.5, smld.emitters), smld.camera, smld.n_frames, smld.n_datasets, copy(smld.metadata))  # as @filter does
        esr = extract_end_state(sr)
        @test [e.track_id for e in esr.emitters] == [4, 5]
        for e in esr.emitters
            recs = filter(r -> r.frame == 10 && r.track_id == e.track_id, sr.emitters)
            latest = recs[argmax([r.timestamp for r in recs])]
            @test restamp_frame(latest) == e
        end

        # concatenation with a different last frame: the shifted records are the latest ones
        # (x + 0.1, timestamp + 1e-6 so they win the per-track latest-record tie)
        nfl = smld.n_frames
        shifted = typeof(smld)([e.frame == nfl ? DiffusingEmitter2D{Float64}(e.x + 0.1, e.y, e.photons, e.timestamp + 1e-6, e.frame, e.dataset, e.track_id, e.state, e.partner_id) : e for e in smld.emitters],
                               smld.camera, nfl, smld.n_datasets, copy(smld.metadata))
        sc = SD.cat_smld([smld, shifted])
        esc = extract_end_state(sc)
        @test length(esc.emitters) == 5
        for e in esc.emitters
            recs = filter(r -> r.frame == nfl && r.track_id == e.track_id, smld.emitters)
            latest = recs[argmax([r.timestamp for r in recs])]
            @test (e.x, e.timestamp) == (latest.x + 0.1, latest.timestamp + 1e-6)
        end

        # an edit that keeps the record count but changes the last frame falls back
        nf = smld.n_frames
        edited = [e.frame == nf ? DiffusingEmitter2D{Float64}(e.x + 0.1, e.y, e.photons, e.timestamp, e.frame, e.dataset, e.track_id, e.state, e.partner_id) : e for e in smld.emitters]
        se = typeof(smld)(edited, smld.camera, nf, smld.n_datasets, copy(smld.metadata))
        @test [(e.x, e.y) for e in extract_end_state(se).emitters] ==
              [(e.x, e.y) for e in SMLMSim.InteractionDiffusion._last_frame_latest(edited)]

        # two runs spliced at the last frame (same record count) resume from the second run
        Random.seed!(22)
        smld_b, _ = simulate(p; γ=1e4, override_count=5, camera=cam32)
        sab = SD.cat_smld([SD.filter_frames(smld, 1:nf-1), SD.filter_frames(smld_b, nf:nf)])
        @test length(sab.emitters) == length(smld.emitters)
        @test [(e.x, e.y) for e in extract_end_state(sab).emitters] ==
              [(e.x, e.y) for e in SMLMSim.InteractionDiffusion._last_frame_latest(smld_b.emitters)]

        # deprecated photons keyword behaves as in 0.7: no validation
        sn, _ = @test_logs (:warn, r"photons keyword is deprecated") match_mode=:any simulate(
            p; photons=-1.0, override_count=2, camera=cam32)
        @test all(e -> e.photons == -1.0, sn.emitters)

        # deprecated add_camera_frame_emitters! keeps the 0.7 signature and window
        ce = similar(smld.emitters, 0)
        em = smld.metadata["final_state"]
        @test_logs (:warn, r"add_camera_frame_emitters! is internal and deprecated") match_mode=:any begin
            SMLMSim.InteractionDiffusion.add_camera_frame_emitters!(ce, em, 0.005, 1, p)
            SMLMSim.InteractionDiffusion.add_camera_frame_emitters!(ce, em, 0.05, 1, p)
        end
        @test length(ce) == length(em) && all(e -> e.timestamp == 0.005, ce)

        # update_system with an orphan dimer warns and drops it
        orphan = DiffusingEmitter2D{Float64}(1.0, 1.0, 1.0, 0.0, 1, 1, 1, :dimer, 99)
        out = @test_logs (:warn, r"dimer partner 99 of track 1 not found") SMLMSim.InteractionDiffusion.update_system([orphan], p, p.dt)
        @test isempty(out)

        # γ metadata is true or absent
        s5, _ = simulate(p; starting_conditions=smld, photons=5.0, camera=cam32)
        @test s5.metadata["γ"] == 1e4
        st = [DiffusingEmitter2D{Float64}(1.0, 1.0, 77.0, 0.0, 1, 1, i, :monomer, nothing) for i in 1:2]
        sv, _ = simulate(p; starting_conditions=st, camera=cam32)
        @test sv.metadata["γ"] ≈ 77.0 / p.dt
        st[2] = DiffusingEmitter2D{Float64}(1.0, 1.0, 50.0, 0.0, 1, 1, 2, :monomer, nothing)
        sm, _ = simulate(p; starting_conditions=st, camera=cam32)
        @test !haskey(sm.metadata, "γ")

        # zero emitters: the movie still has its frames
        s0, i0 = simulate(p; override_count=0, camera=cam32)
        @test i0.n_frames == s0.n_frames == 10
        @test isempty(extract_end_state(s0).emitters)
    end

    @testset "(f) motion blur" begin
        cam64 = IdealCamera(1:64, 1:64, 0.078)
        box = 64 * 0.078
        mk(D) = DiffusionSMLMConfig(density=1.0, box_size=box, diff_monomer=D, diff_dimer=0.0,
            dt=1.25e-3, t_max=2.0, camera_framerate=100.0, camera_exposure=0.01, boundary="reflecting")
        function image_var(smld)
            imgs, _ = gen_images(smld, psf; support=Inf)
            vals = Float64[]
            for f in 1:smld.n_frames
                im = imgs[:, :, f]
                m = sum(im)
                m > 0 || continue
                xs = [(i - 0.5) * 0.078 for i in 1:64, j in 1:64]
                ys = [(j - 0.5) * 0.078 for i in 1:64, j in 1:64]
                cx = sum(im .* xs) / m
                cy = sum(im .* ys) / m
                (min(cx, cy, box - cx, box - cy) < 0.5) && continue
                push!(vals, sum(im .* ((xs .- cx) .^ 2 .+ (ys .- cy) .^ 2)) / m)
            end
            return mean(vals)
        end
        start() = [DiffusingEmitter2D{Float64}(box / 2, box / 2, 100.0, 0.0, 1, 1, 1, :monomer, nothing)]
        Random.seed!(5)
        smld1, _ = simulate(mk(1.0); γ=1e4, starting_conditions=start(), camera=cam64)
        smld0, _ = simulate(mk(0.0); γ=1e4, starting_conditions=start(), camera=cam64)
        excess = image_var(smld1) - image_var(smld0)
        # within-frame positional variance of the records (x plus y)
        pv = mean(begin
            r = [e for e in smld1.emitters if e.frame == f]
            var(getfield.(r, :x); corrected=false) + var(getfield.(r, :y); corrected=false)
        end for f in 1:smld1.n_frames)
        @test 0.8 <= excess / pv <= 1.25
    end

    @testset "(g) dimer truth" begin
        cam = IdealCamera(1:32, 1:32, 0.078)
        pair() = [DiffusingEmitter2D{Float64}(1.0, 1.0, 100.0, 0.0, 1, 1, 1, :dimer, 2),
                  DiffusingEmitter2D{Float64}(1.03, 1.0, 100.0, 0.0, 1, 1, 2, :dimer, 1)]
        Random.seed!(6)
        p = static_params(dt=1.25e-3, k_off=0.0, d_dimer=0.03, r_react=0.01)
        smld, _ = simulate(p; starting_conditions=pair(), camera=cam)
        rows = frame_dimer_truth(smld)
        @test length(rows) == 2 * smld.n_frames
        @test all(r -> r.bound_fraction == 1.0, rows)
        @test all(r -> r.partner_id == (r.track_id == 1 ? 2 : 1), rows)
        @test issorted([(r.frame, r.track_id) for r in rows])

        p = static_params(dt=1.25e-3, k_off=1 / 1.25e-3, d_dimer=0.03, r_react=0.01)
        smld, _ = simulate(p; starting_conditions=pair(), camera=cam)
        rows = frame_dimer_truth(smld)
        r1 = filter(r -> r.frame == 1 && r.track_id == 1, rows)[1]
        @test r1.bound_fraction ≈ 1 / 8
        @test r1.t_break ≈ 1.25e-3
        @test all(r -> r.bound_fraction == 0.0, filter(r -> r.frame >= 2, rows))

        # linear in the number of records. Wall-clock ratios are load-sensitive (the lab machines run other lanes at
        # load 20-30; a 4x ratio with a bound of 8 measured 10.26 under load), so the size ratio is 16x and the bound
        # is 64, the geometric middle between linear (16) and quadratic (256), with the minimum of 5 runs each.
        function timing_smld(nf)
            recs = [DiffusingEmitter2D{Float64}(1.0, 1.0, 1.0, (f - 1) * 0.01 + s * 1e-3, f, 1, id, :monomer, nothing)
                    for id in 1:50 for f in 1:nf for s in 0:4]
            BasicSMLD(recs, cam, nf, 1)
        end
        s_small, s_large = timing_smld(50), timing_smld(800)
        frame_dimer_truth(s_small)
        frame_dimer_truth(s_large)
        t_small = minimum(@elapsed(frame_dimer_truth(s_small)) for _ in 1:5)
        t_large = minimum(@elapsed(frame_dimer_truth(s_large)) for _ in 1:5)
        @test t_large / t_small < 64
    end

    @testset "monomer_mobility" begin
        mix = [(0.85, 0.0), (0.05, 0.08), (0.10, 0.38)]
        Random.seed!(7)
        p = DiffusionSMLMConfig(density=2000 / 400.0, box_size=20.0, diff_monomer=0.1, diff_dimer=0.0,
            r_react=1e-6, dt=0.01, t_max=0.02, camera_framerate=50.0, camera_exposure=0.02,
            monomer_mobility=mix)
        smld, _ = simulate(p; override_count=2000, γ=500.0, camera=IdealCamera(1:200, 1:200, 0.1))
        Ds = collect(values(smld.metadata["monomer_D"]))
        @test length(Ds) == 2000
        for (frac, D) in mix
            @test abs(count(==(D), Ds) / 2000 - frac) < 0.03
        end
        # D = 0 molecules do not move
        for id in [k for (k, D) in smld.metadata["monomer_D"] if D == 0.0][1:20]
            r = [e for e in smld.emitters if e.track_id == id]
            @test all(e -> e.x == r[1].x && e.y == r[1].y, r)
        end
        # continuation keeps each track's D
        smld2, _ = simulate(p; starting_conditions=smld, camera=IdealCamera(1:200, 1:200, 0.1))
        @test smld2.metadata["monomer_D"] == smld.metadata["monomer_D"]
        @test length(smld2.metadata["monomer_D"]) == 2000
        # empty mixture: same record structure as before
        p0 = DiffusionSMLMConfig(density=1.0, box_size=5.0, dt=0.01, t_max=0.1,
                                 camera_framerate=10.0, camera_exposure=0.05)
        @test isempty(p0.monomer_mobility)
        smld0, _ = simulate(p0; override_count=3, γ=200.0)
        @test all(nrec(smld0, f) == 3 * 5 for f in 1:smld0.n_frames)
        @test isempty(smld0.metadata["monomer_D"])
        # bad mixtures
        @test_throws ArgumentError DiffusionSMLMConfig(monomer_mobility=[(0.5, 0.1), (0.4, 0.2)])
        @test_throws ArgumentError DiffusionSMLMConfig(monomer_mobility=[(1.2, 0.1), (-0.2, 0.2)])
        @test_throws ArgumentError DiffusionSMLMConfig(monomer_mobility=[(1.0, -0.1)])
        @test_throws ArgumentError DiffusionSMLMConfig(monomer_mobility=[(NaN, 0.1)])
        @test_throws ArgumentError DiffusionSMLMConfig(monomer_mobility=[(1.0, NaN)])
        @test_throws ArgumentError DiffusionSMLMConfig(monomer_mobility=[(1.0, Inf)])
    end

    @testset "(o) pair mobility" begin
        cam = IdealCamera(1:32, 1:32, 0.078)
        fx(; kw...) = begin
            Random.seed!(20260929)
            p = DiffusionSMLMConfig(density=40.0, box_size=2.0, diff_monomer=0.3, diff_dimer=0.1, diff_dimer_rot=0.5,
                k_off=5.0, r_react=0.05, d_dimer=0.06, dt=0.001, t_max=0.05, camera_framerate=100.0,
                camera_exposure=0.01; kw...)
            smld, _ = simulate(p; γ=500.0, camera=cam)
            es = smld.emitters
            (length(es), sum(e -> e.x, es), sum(e -> e.y, es), sum(e -> e.photons, es), count(e -> e.state == :dimer, es))
        end
        # At d_dimer > r_react, so that the unbinding rule (partners placed at least r_react apart) leaves the run
        # unchanged: #37 alone gives these values. Recorded on Julia 1.13.0 after #37's periodic straddle fix (a bound
        # pair straddling the boundary used to jump by half the box and now moves by one step); with that fix reverted
        # the run gives #36's values (97880c1) exactly, (8283.839490125389, 8070.38335464744, 4340) mixed and
        # (8276.434380304116, 8283.7469648201, 5408) default. The default sums moved by -72.0 (x) and +8.0 (y) to
        # within rounding, whole half-boxes (box 2), with the counts unchanged; in the mixed run the corrected
        # positions change a later reaction, so its dimer records go from 4340 to 4368. The counts (records, photons,
        # dimer records) are compared exactly, the x/y sums at rtol 1e-12, and the default
        # path exactly against pair_mobility = :fixed in one run. Within a version bucket
        # the recordings reproduce bitwise (1.11.9, 1.12.7 and 1.13.0 identical; 1.10 on its
        # own recording), so 1e-12 relative (about 1e-8 µm on a sum near 8000) leaves room
        # only for summation-order rounding (below 1e-14 relative for 8000 terms) and
        # catches any single coordinate moved by more than ~1e-8 µm.
        # #39's periodic formation wrap then moved each x sum by +2.0, one box (only formation records change, each
        # by whole boxes), counts and y sums unchanged: 8320.62946819797 and 8204.434380304117 before it.
        # #39's cross-edge formation (formation measures the partner's minimum image, so monomers within r_react
        # across the edge form a pair) then changed both runs from the first such pair on, records and photons
        # unchanged: before it (8322.62946819797, 8056.226513683971, 4368) mixed and (8206.434380304117,
        # 8291.7469648201, 5408) default. Over 40 seeds the default's mean dimer records are unchanged (5268.5 before,
        # 5270.0 after, sd 210), and over 300 paired seeds (Claude reviewer on 1d66d0a) the default moved +1.7 +- 11.7
        # dimer records: this seed's drop is an unlucky seed, not a bias. The mixed run moved +25 +- 11, the intended
        # increase from immobile edge molecules now pairing across the edge.
        # Julia 1.11 changed randn's tail (|x| > 3.654, Random's randn_unlikely: log(rand()) became log1p(-rand())),
        # so the same seed draws other tail values on Julia 1.10, and from the first one on the run is another
        # realization, not a rounding of this one: with seed 20260929 the 1197th randn() is -4.0516 on 1.10.11 and
        # -3.7271 on 1.11 to 1.13. Through bcdf645 that moved only the x/y sums on 1.10 (#36: at most 4.1e-5
        # relative), and after the cross-edge formation it changes a reaction (default dimer records 5082 on 1.10,
        # 4940 on 1.11 to 1.13). Julia 1.11.9, 1.12.7 and 1.13.0 give the values below bitwise; 1.10 is compared with
        # its own recording, on 1.10.11.
        GOLD_MIXED, GOLD_DEFAULT = VERSION >= v"1.11-" ?
            ((8000, 8385.313194760132, 8175.549707151786, 4000.0, 4112),
             (8000, 8274.516046954606, 8176.357746324857, 4000.0, 4940)) :
            ((8000, 8385.313194760132, 8174.792548048816, 4000.0, 4112),
             (8000, 8217.95446278314, 8072.305616310379, 4000.0, 5082))
        matches_gold(r, g) = r[1] == g[1] && r[4] == g[4] && r[5] == g[5] &&
                             isapprox(r[2], g[2]; rtol=1e-12) &&
                                 isapprox(r[3], g[3]; rtol=1e-12)
        mob = [(0.5, 0.2), (0.5, 0.0)]
        r_mixed, r_default = fx(monomer_mobility=mob), fx()
        @test matches_gold(r_mixed, GOLD_MIXED)
        @test matches_gold(r_default, GOLD_DEFAULT)
        @test fx(monomer_mobility=mob, pair_mobility=:fixed) == r_mixed
        @test fx(pair_mobility=:fixed) == r_default

        # Mobile-immobile pairs stay put, and the formation rule holds in 2D and 3D
        for nd in (2, 3)
            Random.seed!(11)
            p = DiffusionSMLMConfig(density=nd == 2 ? 40.0 : 8.0, box_size=2.0, diff_monomer=0.3, diff_dimer=0.1, diff_dimer_rot=0.5,
                k_off=0.5, r_react=0.05, d_dimer=0.03, dt=0.001, t_max=0.2, camera_framerate=100.0,
                camera_exposure=0.01, ndims=nd, monomer_mobility=[(0.5, 0.3), (0.5, 0.0)], pair_mobility=:min)
            smld, _ = simulate(p; γ=500.0, camera=cam)
            cls = smld.metadata["monomer_class"]
            @test smld.metadata["pair_mobility"] == :min
            pos(e) = nd == 2 ? (e.x, e.y) : (e.x, e.y, e.z)
            recs = Dict{Int,Vector{Any}}()
            for e in smld.emitters
                push!(get!(recs, e.track_id, Any[]), e)
            end
            n_mixed = 0
            n_formed = 0
            n_bad = 0
            n_bad_form = 0
            for (id, r) in recs
                sort!(r, by = e -> e.timestamp)
                cls[id] == 2 || continue   # class 2 is the immobile one
                for k in 2:length(r)
                    r[k].state == :dimer && cls[r[k].partner_id] == 1 || continue
                    pr = recs[r[k].partner_id]
                    j = findfirst(e -> e.timestamp == r[k].timestamp, pr)
                    if r[k-1].state == :dimer && r[k].partner_id == r[k-1].partner_id
                        n_mixed += 1
                        jp = findfirst(e -> e.timestamp == r[k-1].timestamp, pr)
                        (pos(r[k]) == pos(r[k-1]) && pos(pr[j]) == pos(pr[jp])) || (n_bad += 1)
                    elseif r[k-1].state == :monomer
                        # Formation record: the immobile partner stays; the other is d_dimer away unless a
                        # boundary may have acted (a pair near a box edge is skipped)
                        near_edge = any(c -> c < 2p.d_dimer || c > p.box_size - 2p.d_dimer, (pos(r[k])..., pos(pr[j])...))
                        near_edge && continue
                        n_formed += 1
                        (pos(r[k]) == pos(r[k-1]) &&
                         isapprox(sqrt(sum(abs2, pos(r[k]) .- pos(pr[j]))), p.d_dimer; rtol=1e-12)) || (n_bad_form += 1)
                    end
                end
            end
            @test n_mixed > 0
            @test n_bad == 0
            @test n_formed > 0
            @test n_bad_form == 0

            # Continuation keeps classes, and recovers them from D for #36's output (monomer_D without monomer_class)
            @test extract_end_state(smld).metadata["monomer_class"] == cls
            smld2, _ = simulate(p; starting_conditions=smld, γ=500.0, camera=cam)
            @test smld2.metadata["monomer_class"] == cls
            old = deepcopy(smld)
            delete!(old.metadata, "monomer_class")
            smld3, _ = simulate(p; starting_conditions=old, γ=500.0, camera=cam)
            @test smld3.metadata["monomer_class"] == cls
            if nd == 2
                rows = frame_dimer_truth(smld)
                Dm = smld.metadata["monomer_D"]
                @test all(r -> r.mixed == (r.partner_id != 0 && ((Dm[r.track_id] == 0) ⊻ (Dm[r.partner_id] == 0))), rows)
                @test any(r -> r.mixed, rows)
            end
        end

        # Mixed flags
        smld0, _ = simulate(DiffusionSMLMConfig(density=40.0, box_size=2.0, r_react=0.05, dt=0.001, t_max=0.05,
            camera_framerate=100.0, camera_exposure=0.01); γ=500.0, camera=cam)
        rows0 = frame_dimer_truth(smld0)
        @test any(r -> r.partner_id != 0, rows0)
        @test all(r -> !r.mixed, rows0)

        # Pair motion
        pm = DiffusionSMLMConfig(diff_monomer=0.4, diff_dimer=0.1, diff_dimer_rot=0.5, pair_mobility=:min)
        pmot = SMLMSim.InteractionDiffusion._pair_motion
        @test all(pmot(pm, 0.4, 0.2) .≈ (0.05, 0.25))
        @test all(pmot(pm, 0.2, 0.4) .≈ (0.05, 0.25))
        @test pmot(pm, 0.0, 0.4) == (0.0, 0.0)
        @test pmot(pm, 0.4, 0.0) == (0.0, 0.0)
        @test pmot(DiffusionSMLMConfig(diff_dimer=0.1, diff_dimer_rot=0.5), 0.0, 0.4) == (0.1, 0.5)
        @test pmot(DiffusionSMLMConfig(diff_monomer=0.4, diff_dimer=0.0, diff_dimer_rot=0.5, pair_mobility=:min), 0.4, 0.2) == (0.0, 0.0)

        # Anchored pairs stay inside the box
        for bnd in ("reflecting", "periodic")
            Random.seed!(3)
            pb = DiffusionSMLMConfig(density=150.0, box_size=0.6, diff_monomer=0.3, diff_dimer=0.1, diff_dimer_rot=0.5, k_off=2.0,
                r_react=0.05, d_dimer=0.04, dt=0.001, t_max=0.1, camera_framerate=100.0, camera_exposure=0.01,
                boundary=bnd, monomer_mobility=[(0.4, 0.3), (0.6, 0.0)], pair_mobility=:min)
            smldb, _ = simulate(pb; γ=500.0, camera=cam)
            n_out = count(e -> e.x < 0 || e.x > 0.6 || e.y < 0 || e.y > 0.6, smldb.emitters)
            @test n_out == 0
        end

        # Validation
        @test_throws ArgumentError DiffusionSMLMConfig(pair_mobility=:bogus)
        @test_throws ArgumentError DiffusionSMLMConfig(pair_mobility=:min, diff_monomer=0.0)
    end

    @testset "(s) unbinding separation" begin
        unbind = SMLMSim.InteractionDiffusion._unbind
        dist = ref_distance
        E2(x, y, id) = DiffusingEmitter2D{Float64}(x, y, 100.0, 0.0, 1, 1, id, :monomer, nothing)
        E3(x, y, z, id) = DiffusingEmitter3D{Float64}(x, y, z, 100.0, 0.0, 1, 1, id, :monomer, nothing)
        pf = (r_react = 0.05, pair_mobility = :fixed, box_size = 10.0, boundary = "periodic")
        pm = (r_react = 0.05, pair_mobility = :min, box_size = 10.0, boundary = "periodic")
        for nd in (2, 3)
            mk(x, y, z, id) = nd == 2 ? E2(x, y, id) : E3(x, y, z, id)
            pos(e) = nd == 2 ? [e.x, e.y] : [e.x, e.y, e.z]
            # already apart: returned untouched
            a, b = mk(1.0, 1.0, 1.0, 1), mk(1.06, 1.0, 1.0, 2)
            r = unbind(a, b, pf, 0.3, 0.3)
            @test r[1] === a && r[2] === b
            r = unbind(a, b, pm, 0.0, 0.3)
            @test r[1] === a && r[2] === b
            # symmetric: midpoint and axis kept
            a, b = mk(1.0, 1.0, 1.0, 1), mk(1.01, 1.02, 1.02, 2)
            u = (pos(b) - pos(a)) / dist(a, b)
            for (pp, D1, D2) in ((pf, 0.3, 0.0), (pm, 0.3, 0.2))
                r = unbind(a, b, pp, D1, D2)
                @test isapprox((pos(r[1]) + pos(r[2])) / 2, (pos(a) + pos(b)) / 2; atol=1e-12)
                @test dist(r[1], r[2]) >= 0.05
                @test isapprox((pos(r[2]) - pos(r[1])) / dist(r[1], r[2]), u; atol=1e-12)
                @test r[1].state == :monomer && r[1].partner_id === nothing && r[1].photons == 100.0
            end
            # anchored: the immobile one stays put bit for bit, the other moves along the axis on its own side
            for (D1, D2, id_anchor) in ((0.0, 0.3, 1), (0.3, 0.0, 2), (0.0, 0.0, 1))
                r = unbind(a, b, pm, D1, D2)
                anchor, other = id_anchor == 1 ? (r[1], r[2]) : (r[2], r[1])
                a0, o0 = id_anchor == 1 ? (a, b) : (b, a)
                @test pos(anchor) == pos(a0)
                @test dist(r[1], r[2]) >= 0.05
                @test isapprox((pos(other) - pos(anchor)) / dist(r[1], r[2]), (pos(o0) - pos(a0)) / dist(a, b); atol=1e-12)
            end
            # both immobile with the lower track_id second: that one is the anchor
            a2, b2 = mk(1.0, 1.0, 1.0, 5), mk(1.01, 1.0, 1.0, 3)
            r = unbind(a2, b2, pm, 0.0, 0.0)
            @test pos(r[2]) == pos(b2) && isapprox(r[1].x, 1.01 - 0.05; atol=1e-8)
            # coincident partners separate along x
            c, d = mk(1.0, 1.0, 1.0, 1), mk(1.0, 1.0, 1.0, 2)
            r = unbind(c, d, pf, 0.3, 0.3)
            @test dist(r[1], r[2]) >= 0.05 && r[1].y == r[2].y && r[2].x > r[1].x
            nd == 3 && @test r[1].z == r[2].z
        end

        # End to end with immobile partners, mid-box (periodic) and at a reflecting wall near x = 2: after the first
        # break the pair never re-forms
        cam = IdealCamera(1:32, 1:32, 0.078)
        r_react = 0.05
        for (bnd, x0) in (("periodic", 1.0), ("reflecting", 1.97)),
            kw in ((pair_mobility = :min, diff_dimer = 0.1, diff_dimer_rot = 0.5),
                   (pair_mobility = :fixed, diff_dimer = 0.0, diff_dimer_rot = 0.0))
            Random.seed!(2026)
            p = DiffusionSMLMConfig(box_size=2.0, diff_monomer=0.3, k_off=50.0, r_react=r_react, d_dimer=0.02,
                dt=0.001, t_max=0.3, camera_framerate=100.0, camera_exposure=0.01, boundary=bnd,
                monomer_mobility=[(1.0, 0.0)]; kw...)
            starts = [E2(x0, 1.0, 1), E2(x0 + 0.5 * r_react, 1.0, 2)]
            smld, _ = simulate(p; γ=500.0, starting_conditions=starts, camera=cam)
            r1 = sort([e for e in smld.emitters if e.track_id == 1], by = e -> e.timestamp)
            r2 = sort([e for e in smld.emitters if e.track_id == 2], by = e -> e.timestamp)
            k_break = findfirst(k -> r1[k-1].state == :dimer && r1[k].state == :monomer, 2:length(r1))
            @test any(e -> e.state == :dimer, r1)
            @test k_break !== nothing
            k_break === nothing && continue
            k_break += 1
            n_reformed = count(e -> e.state == :dimer, r1[k_break:end])
            n_close = count(k -> hypot(r1[k].x - r2[k].x, r1[k].y - r2[k].y) < r_react, k_break:length(r1))
            @test n_reformed == 0
            @test n_close == 0
        end

        # Reflecting walls: partners stay apart when a member would leave the box
        r_react = 0.05
        bx = 2 * r_react * (1 + 1e-6)
        pr(pm_) = (r_react = r_react, pair_mobility = pm_, box_size = bx, boundary = "reflecting")
        pp_(pm_) = (r_react = r_react, pair_mobility = pm_, box_size = bx, boundary = "periodic")
        inside(e, nd) = all(v -> 0 <= v <= bx, nd == 2 ? (e.x, e.y) : (e.x, e.y, e.z))
        s = SMLMSim.InteractionDiffusion._unbind_spacing(pp_(:min), Float64)
        n_out = 0  # periodic placements that crossed the boundary and were wrapped
        for nd in (2, 3)
            mk(x, y, z, id) = nd == 2 ? E2(x, y, id) : E3(x, y, z, id)
            pos(e) = nd == 2 ? [e.x, e.y] : [e.x, e.y, e.z]
            h = bx / 2
            # a pair near each wall and at a corner, anchored at either member: anchored at id 2 the placed
            # member would leave the box (on both axes at the corner). The corner case u = (-0.7, 0.7), where
            # both the +s*u and -s*u placements leave the box, is tested explicitly after the loop.
            cases = [(0.001, h, h, -1.0), (bx - 0.001, h, h, 1.0), (h, 0.001, h, -1.0), (h, bx - 0.001, h, 1.0),
                     (0.0, bx, 0.0, 0.7)]
            for (x, y, z, c) in cases, sgn in (1.0, -1.0)
                dx, dy = sgn * c * 0.01, sgn * abs(c) * 0.01 * (c < 0 ? 1 : -1)
                a, b = mk(x, y, z, 1), mk(x + dx, y + dy, z + sgn * 0.005, 2)
                (inside(a, nd) && inside(b, nd)) || continue
                for (D1, D2, id_anchor) in ((0.0, 0.3, 1), (0.3, 0.0, 2))
                    r = unbind(a, b, pr(:min), D1, D2)
                    anchor, other = id_anchor == 1 ? (r[1], r[2]) : (r[2], r[1])
                    a0 = id_anchor == 1 ? a : b
                    @test pos(anchor) == pos(a0)
                    @test inside(r[1], nd) && inside(r[2], nd)
                    @test dist(r[1], r[2]) >= r_react
                end
                # symmetric pair near the wall
                r = unbind(a, b, pr(:fixed), 0.3, 0.3)
                @test inside(r[1], nd) && inside(r[2], nd)
                @test dist(r[1], r[2]) >= r_react
                # periodic: never mirrored; the placed point (anchor ± s*u) is wrapped into the box, and a
                # symmetric pair keeps its midpoint up to the wrap
                mi(v) = v .- bx .* round.(v ./ bx)
                r = unbind(a, b, pp_(:fixed), 0.3, 0.3)
                @test inside(r[1], nd) && inside(r[2], nd)
                @test all(abs.(mi(pos(r[1]) + mi(pos(r[2]) - pos(r[1])) / 2 - (pos(a) + pos(b)) / 2)) .< 1e-12)
                d = pos(b) - pos(a)
                u = d / sqrt(sum(abs2, d))
                r = unbind(a, b, pp_(:min), 0.0, 0.3)
                @test r[1] === a && pos(r[2]) == mod.(pos(a) + s * u, bx)
                r = unbind(a, b, pp_(:min), 0.3, 0.0)
                @test r[2] === b && pos(r[1]) == mod.(pos(b) - s * u, bx)
                n_out += any(v -> !(0 <= v <= bx), pos(b) - s * u)
            end
        end
        @test n_out > 0
        # explicit corner: anchor at the corner, u = (-0.7, 0.7)/|.|
        a, b = E2(0.0, 0.0, 1), E2(-0.007, 0.007, 2)
        r = unbind(a, b, pr(:min), 0.0, 0.3)
        @test r[1] === a && inside(r[2], 2) && dist(r[1], r[2]) >= r_react
        a, b = E3(0.0, 0.0, 0.0, 1), E3(-0.007, 0.007, -0.007, 2)
        r = unbind(a, b, pr(:min), 0.0, 0.3)
        @test r[1] === a && inside(r[2], 3) && dist(r[1], r[2]) >= r_react


    end

    @testset "(l) Codex review of #36" begin
        SD = SMLMSim.SMLMData
        # 1. continuation restamps photons as gamma * dt when dt changes
        p1 = static_params(dt=0.01, diff_monomer=0.5)
        Random.seed!(31)
        s1, _ = simulate(p1; γ=1e4, override_count=3, camera=cam32)
        p2 = static_params(dt=0.005, diff_monomer=0.5)
        s2, _ = simulate(p2; starting_conditions=s1, camera=cam32)
        @test all(e -> e.photons == 1e4 * 0.005, s2.emitters)
        for id in 1:3
            prior = sum(e.photons for e in s1.emitters if e.track_id == id && e.frame == 1)
            first = sum(e.photons for e in s2.emitters if e.track_id == id && e.frame == 1)
            @test isapprox(first, prior; rtol=1e-12)
        end
        s1d, _ = simulate(p1; override_count=3, camera=cam32)
        s1e, _ = simulate(p1; starting_conditions=s1d, camera=cam32)
        prior_ph = Dict(e.track_id => e.photons for e in s1d.emitters)
        @test all(e -> e.photons == prior_ph[e.track_id], s1e.emitters)
        # 1b. no saved γ or dt (0.7.1 output, heterogeneous brightness): photons per record kept, as in 0.7.1
        frame1(s, id) = sum(e.photons for e in s.emitters if e.track_id == id && e.frame == 1)
        no_rate(s) = BasicSMLD(s.emitters, s.camera, s.n_frames, s.n_datasets,
                             Dict(k => v for (k, v) in s.metadata if k ∉ ("γ", "dt", "rate_source", "final_state", "last_frame_latest")))
        het = [SMLMSim.InteractionDiffusion.restamp(e; photons=100.0 * e.track_id) for e in extract_end_state(s1).emitters]
        Random.seed!(33)
        sh, _ = simulate(p1; starting_conditions=het, camera=cam32)
        @test !haskey(sh.metadata, "γ")
        for (src, pnew) in ((no_rate(s1), p2), (sh, p2), (no_rate(s2), p1))
            ref = Dict(e.track_id => e.photons for e in extract_end_state(src).emitters)
            sc, _ = simulate(pnew; starting_conditions=src, camera=cam32)
            @test all(e -> e.photons == ref[e.track_id], sc.emitters)
        end
        # 1c. dt changed in place on the same config object, and increasing dt with a saved γ
        pin = static_params(dt=0.01, diff_monomer=0.5)
        Random.seed!(34)
        si, _ = simulate(pin; γ=1e4, override_count=3, camera=cam32)
        pin.dt = 0.005
        si2, _ = simulate(pin; starting_conditions=si, camera=cam32)
        @test all(e -> e.photons == 1e4 * 0.005, si2.emitters)
        s3, _ = simulate(p1; starting_conditions=s2, camera=cam32)
        @test all(e -> e.photons == 1e4 * 0.01, s3.emitters)
        @test all(id -> isapprox(frame1(s3, id), frame1(s2, id); rtol=1e-12), 1:3)

        # 2. an empty new mixture keeps the saved per-track D
        mix = [(0.5, 0.0), (0.5, 0.1)]
        pmix = static_params(dt=1.25e-3, t_max=0.05, box_size=5.0, diff_monomer=0.5, monomer_mobility=mix)
        Random.seed!(32)
        sm, _ = simulate(pmix; override_count=10, γ=1e4, camera=cam32)
        pempty = static_params(dt=1.25e-3, t_max=0.05, box_size=5.0, diff_monomer=0.5)
        @test isempty(pempty.monomer_mobility)
        start = Dict(e.track_id => e for e in extract_end_state(sm).emitters)
        sm2, _ = @test_logs (:warn, r"saved D") match_mode=:any simulate(pempty; starting_conditions=sm, camera=cam32)
        @test sm2.metadata["monomer_D"] == sm.metadata["monomer_D"]
        still = [id for (id, D) in sm.metadata["monomer_D"] if D == 0.0 &&
                 all(e -> e.state == :monomer, filter(e -> e.track_id == id, sm2.emitters))]
        @test !isempty(still)
        moved = sum(count(e -> (e.x, e.y) != (start[id].x, start[id].y), filter(e -> e.track_id == id, sm2.emitters)) for id in still)
        @test moved == 0

        # 3. extract_final_state on fitted emitters is the 0.7.1 largest-frame filter
        fits = [SD.Emitter2DFit{Float64}(1.0 * i, 2.0, 100.0, 1.0, 0.01, 0.01, 1.0, 0.1; frame=f, track_id=mod1(i, 2), id=i + 10 * f)
                for f in 1:3 for i in 1:4]
        sfit = BasicSMLD(fits, cam32, 3, 1)
        ffit = @test_logs (:warn, r"extract_final_state is deprecated") match_mode=:any extract_final_state(sfit)
        @test ffit == filter(e -> e.frame == 3, sfit.emitters)

        # 4. extraction is idempotent when dimers reorder tracks
        pd = static_params(dt=1.25e-3, t_max=0.1, box_size=1.0, diff_monomer=0.5, r_react=0.2, k_off=0.0)
        Random.seed!(33)
        sd, _ = simulate(pd; override_count=12, γ=1e4, camera=cam32)
        e1 = extract_end_state(sd)
        @test any(e -> e.state == :dimer, e1.emitters)
        @test !issorted([e.track_id for e in e1.emitters])
        e2 = extract_end_state(e1)
        @test e2.emitters == e1.emitters

        # 7. a dimer that names itself as partner is an orphan
        selfd = [DiffusingEmitter2D{Float64}(1.0, 1.0, 100.0, 0.0, 1, 1, 1, :dimer, 1),
                 DiffusingEmitter2D{Float64}(1.5, 1.0, 100.0, 0.0, 1, 1, 2, :monomer, nothing)]
        ss = @test_logs (:warn, r"without a matching dimer partner") match_mode=:any simulate(
            static_params(dt=1.25e-3, k_off=0.0, r_react=1e-6, t_max=0.02);
            starting_conditions=selfd, camera=cam32)[1]
        @test all(e -> e.state == :monomer && e.partner_id === nothing, ss.emitters)
        @test all(nrec(ss, f) == 2 * 8 for f in 1:ss.n_frames)
        @test all(length(unique(e.timestamp for e in ss.emitters if e.track_id == id)) == length(ss.emitters) ÷ 2 for id in 1:2)
    end
    @testset "(p) Codex review of #37" begin
        ID = SMLMSim.InteractionDiffusion
        e2(x, y, id, st, pid) = DiffusingEmitter2D{Float64}(x, y, 100.0, 0.0, 1, 1, id, st, pid)
        e3(x, y, z, id, st, pid) = DiffusingEmitter3D{Float64}(x, y, z, 100.0, 0.0, 1, 1, id, st, pid)
        start(es, D) = BasicSMLD(es, cam32, 1, 1, Dict{String,Any}("monomer_D" => D))
        sep(a, b) = sqrt(sum(abs2, (a.x - b.x, a.y - b.y, (a isa DiffusingEmitter3D ? a.z - b.z : 0.0))))
        mi(d, L) = d - L * round(d / L)
        sep_mi(a, b, L) = sqrt(mi(a.x - b.x, L)^2 + mi(a.y - b.y, L)^2)

        # B1. mixed means exactly one partner immobile (saved per-track D, else the class's D in the saved config)
        pair = [e2(1.0, 1.0, 1, :dimer, 2), e2(1.03, 1.0, 2, :dimer, 1)]
        function mixed_rows(Ds; legacy=false)
            md = Dict{String,Any}("monomer_class" => Dict(1 => 1, 2 => 2))
            if legacy
                md["simulation_parameters"] = DiffusionSMLMConfig(monomer_mobility=[(0.5, Ds[1]), (0.5, Ds[2])])
            else
                md["monomer_D"] = Dict(1 => Ds[1], 2 => Ds[2])
            end
            return [r.mixed for r in frame_dimer_truth(BasicSMLD(pair, cam32, 1, 1, md))]
        end
        for legacy in (false, true)
            @test mixed_rows((0.1, 0.3); legacy) == [false, false]
            @test mixed_rows((0.0, 0.0); legacy) == [false, false]
            @test mixed_rows((0.0, 0.3); legacy) == [true, true]
        end
        # a track without a saved D moves at the run's diff_monomer (#36's continuation rule)
        partial(Dm) = [r.mixed for r in frame_dimer_truth(BasicSMLD(pair, cam32, 1, 1, Dict{String,Any}(
            "monomer_D" => Dict(1 => 0.0), "simulation_parameters" => DiffusionSMLMConfig(diff_monomer=Dm))))]
        @test partial(0.3) == [true, true]
        @test partial(0.0) == [false, false]

        # B2. an empty new mixture keeps the saved classes, and recovers them from the saved D when absent
        base(; kw...) = DiffusionSMLMConfig(; density=40.0, box_size=2.0, diff_monomer=0.3, r_react=0.05, d_dimer=0.03,
            dt=0.001, t_max=0.02, camera_framerate=100.0, camera_exposure=0.01, pair_mobility=:min, kw...)
        Random.seed!(41)
        sm, _ = simulate(base(monomer_mobility=[(0.5, 0.3), (0.5, 0.0)]); γ=500.0, camera=cam32)
        cls = sm.metadata["monomer_class"]
        @test sort(unique(values(cls))) == [1, 2]
        se, _ = simulate(base(); starting_conditions=extract_end_state(sm), γ=500.0, camera=cam32)
        @test se.metadata["monomer_class"] == cls
        @test se.metadata["monomer_D"] == sm.metadata["monomer_D"]
        old = extract_end_state(sm)
        delete!(old.metadata, "monomer_class")
        so, _ = simulate(base(); starting_conditions=old, γ=500.0, camera=cam32)
        @test so.metadata["monomer_class"] == cls

        # B3. an anchored pair keeps its bond length at a reflecting wall (formation, persistence, dissociation,
        # continuation), and its minimum-image bond length under periodic boundaries
        wall(; kw...) = DiffusionSMLMConfig(; density=1.0, box_size=2.0, diff_monomer=0.3, diff_dimer=0.1, r_react=0.01,
            d_dimer=0.04, k_off=0.0, dt=0.001, t_max=0.05, camera_framerate=100.0, camera_exposure=0.01,
            pair_mobility=:min, kw...)
        D = Dict(1 => 0.0, 2 => 0.3)
        bonds(s) = [(a, b) for a in s.emitters for b in s.emitters
                    if a.track_id == 1 && b.track_id == 2 && a.timestamp == b.timestamp && a.state == :dimer]
        for (es, nd) in (([e2(0.01, 1.0, 1, :monomer, nothing), e2(0.005, 1.0, 2, :monomer, nothing)], 2),
                         ([e3(0.01, 1.0, 1.0, 1, :monomer, nothing), e3(0.005, 1.0, 1.0, 2, :monomer, nothing)], 3))
            Random.seed!(42)
            sw, _ = simulate(wall(ndims=nd, boundary="reflecting"); starting_conditions=start(es, D), γ=500.0, camera=cam32)
            bw = bonds(sw)
            @test length(bw) >= 40
            @test all(((a, b),) -> isapprox(sep(a, b), 0.04; rtol=1e-12) && a.x == 0.01 && 0 <= b.x <= 2.0, bw)
            sc, _ = simulate(wall(ndims=nd, boundary="reflecting"); starting_conditions=sw, γ=500.0, camera=cam32)
            @test all(((a, b),) -> isapprox(sep(a, b), 0.04; rtol=1e-12) && a.x == 0.01, bonds(sc))
            @test length(bonds(sc)) == length(sc.emitters) ÷ 2
        end
        Random.seed!(43)
        sd, _ = simulate(wall(boundary="reflecting", k_off=50.0, t_max=0.2);
                         starting_conditions=start([e2(0.01, 1.0, 1, :monomer, nothing), e2(0.005, 1.0, 2, :monomer, nothing)], D),
                         γ=500.0, camera=cam32)
        @test any(e -> e.track_id == 2 && e.state == :monomer && e.timestamp > 0, sd.emitters)
        @test all(((a, b),) -> isapprox(sep(a, b), 0.04; rtol=1e-12) && a.x == 0.01, bonds(sd))
        @test all(e -> 0 <= e.x <= 2.0 && 0 <= e.y <= 2.0, sd.emitters)
        Random.seed!(44)
        sp, _ = simulate(wall(boundary="periodic");
                         starting_conditions=start([e2(0.01, 1.0, 1, :monomer, nothing), e2(0.005, 1.0, 2, :monomer, nothing)], D),
                         γ=500.0, camera=cam32)
        @test all(((a, b),) -> isapprox(sep_mi(a, b, 2.0), 0.04; rtol=1e-12) && 0 <= b.x < 2.0, bonds(sp))
        @test length(bonds(sp)) >= 40

        # B4. :min moves a pair at min(D1, D2) x diff_dimer/diff_monomer: partners at diff_monomer move at diff_dimer
        pm = DiffusionSMLMConfig(diff_monomer=0.4, diff_dimer=0.1, diff_dimer_rot=0.5, pair_mobility=:min)
        @test all(ID._pair_motion(pm, 0.4, 0.4) .≈ (0.1, 0.5))
        # ... except that with diff_dimer = 0 a :min pair does not rotate, while :fixed rotates with diff_dimer_rot
        p0(mode) = DiffusionSMLMConfig(diff_monomer=0.4, diff_dimer=0.0, diff_dimer_rot=0.5, pair_mobility=mode)
        @test ID._pair_motion(p0(:min), 0.4, 0.4) == (0.0, 0.0)
        @test ID._pair_motion(p0(:fixed), 0.4, 0.4) == (0.0, 0.5)
        # a tiny positive D is mobile; duplicate populations recover the first matching class and keep D
        @test mixed_rows((0.0, 1e-300); legacy=false) == [true, true]
        @test mixed_rows((1e-300, 1e-300); legacy=false) == [false, false]
        Random.seed!(48)
        sdup, _ = simulate(base(monomer_mobility=[(0.3, 0.1), (0.7, 0.1)]); γ=500.0, camera=cam32)
        old = extract_end_state(sdup)
        delete!(old.metadata, "monomer_class")
        sdc, _ = simulate(base(); starting_conditions=old, γ=500.0, camera=cam32)
        @test all(==(1), values(sdc.metadata["monomer_class"]))
        @test sdc.metadata["monomer_D"] == sdup.metadata["monomer_D"]

        # #36 should-fix 3: photons varying in time within a track and zero-photon records (a source without a
        # saved rate keeps the latest record's photons), a capped exposure, and a seeded same-dt continuation
        # without the saved γ
        pa = static_params(dt=0.01, diff_monomer=0.5)
        pb = static_params(dt=0.005, diff_monomer=0.5)
        Random.seed!(45)
        s1, _ = simulate(pa; γ=1e4, override_count=3, camera=cam32)
        recs = [DiffusingEmitter2D{Float64}(e.x, e.y, e.track_id == 3 && e.frame == s1.n_frames ? 0.0 : e.photons * e.frame,
                                            e.timestamp, e.frame, e.dataset, e.track_id, e.state, e.partner_id) for e in s1.emitters]
        sv = BasicSMLD(recs, s1.camera, s1.n_frames, 1, Dict{String,Any}("dt" => 0.01))
        latest = Dict(e.track_id => e.photons for e in extract_end_state(sv).emitters)
        @test latest[3] == 0.0 && latest[1] == 100.0 * s1.n_frames
        svc, _ = simulate(pb; starting_conditions=sv, camera=cam32)
        @test all(e -> e.photons == latest[e.track_id], svc.emitters)
        pcap(dt) = static_params(dt=dt, exposure=0.02, diff_monomer=0.5)
        Random.seed!(46)
        sk, _ = simulate(pcap(0.005); γ=1e4, override_count=3, camera=cam32)
        @test nrec(sk, 1) == 3 * 2
        sk2, _ = simulate(pcap(0.0025); starting_conditions=sk, camera=cam32)
        @test nrec(sk2, 1) == 3 * 4
        @test all(e -> e.photons == 1e4 * 0.0025, sk2.emitters)
        @test isapprox(sum(e.photons for e in sk2.emitters if e.frame == 1), sum(e.photons for e in sk.emitters if e.frame == 1); rtol=1e-12)
        s1n = deepcopy(s1)
        delete!(s1n.metadata, "γ")
        Random.seed!(47); a, _ = simulate(pa; starting_conditions=s1, camera=cam32)
        Random.seed!(47); b, _ = simulate(pa; starting_conditions=s1n, camera=cam32)
        @test a.emitters == b.emitters
    end

    @testset "(t) Codex review of #39" begin
        ID = SMLMSim.InteractionDiffusion
        # B1. docs/src/diffusion/rules.md, Dissociation: partners closer than r_react (Float64 distance from the
        # stored coordinates, minimum image under periodic boundaries) end inside the box in their coordinate type
        # and at least r_react apart, others keep their positions, and a :min anchor never moves; boxes 2 and 100
        # with half the draws within 0.02 of a wall, 2D and 3D, Float32 and Float64, every D combination, both
        # track_id orders
        f(T, p, id, nd) = nd == 2 ? DiffusingEmitter2D{T}(p[1], p[2], 100.0, 0.0, 1, 1, id, :monomer, nothing) :
                                    DiffusingEmitter3D{T}(p[1], p[2], p[3], 100.0, 0.0, 1, 1, id, :monomer, nothing)
        inbox(e, L) = all(c -> 0 <= c <= L, ID._coords(e))
        cs(e) = e isa DiffusingEmitter2D ? (e.x, e.y) : (e.x, e.y, e.z)
        # independent oracle: per axis the nearest of the offsets y - x + k L (k = -1, 0, 1 under periodic
        # boundaries), exact in BigFloat and rounded once to Float64
        function d64(a, b, L, bnd)
            ks = bnd == "periodic" ? (-1, 0, 1) : (0,)
            return sqrt(sum(((x, y),) -> Float64(minimum(k -> abs(big(y) - big(x) + k * big(L)), ks))^2,
                            zip(cs(a), cs(b))))
        end
        Random.seed!(61)
        n_tried = n_close = n_out = n_moved = n_kept = 0
        for L in (2.0, 100.0), nd in (2, 3), bnd in ("reflecting", "periodic"), pm_ in (:fixed, :min), k in 1:250
            T = rand((Float32, Float64))
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = L, boundary = bnd)
            p = [rand() < 0.5 ? (rand(Bool) ? 0.02 * rand() : L - 0.02 * rand()) : L * rand() for _ in 1:3]
            q = p .+ 0.04 .* (rand(3) .- 0.5)
            q = bnd == "periodic" ? mod.(q, L) : clamp.(q, 0, L)
            i1, i2 = rand(Bool) ? (1, 2) : (2, 1)
            a, b = f(T, p, i1, nd), f(T, q, i2, nd)
            D1, D2 = rand(((0.0, 0.3), (0.3, 0.0), (0.0, 0.0), (0.3, 0.3)))
            m1, m2 = ID._unbind(a, b, prm, D1, D2)
            if d64(a, b, L, bnd) >= 0.05
                (m1 === a && m2 === b) || (n_kept += 1)
                continue
            end
            n_tried += 1
            (d64(m1, m2, L, bnd) < 0.05 || ID.can_dimerize(m1, m2, 0.05, ID._period(prm))) && (n_close += 1)
            (inbox(m1, L) && inbox(m2, L)) || (n_out += 1)
            # the rule's anchor: under :min the immobile member; both immobile, the lower track_id
            if pm_ == :min && (D1 == 0 || D2 == 0)
                (D1 == 0 && (D2 != 0 || i1 < i2) ? m1 === a : m2 === b) || (n_moved += 1)
            end
        end
        @test n_tried > 3500
        @test n_close == 0 && n_out == 0 && n_moved == 0 && n_kept == 0
        # the threshold is decided before rounding the image: Float32 partners at 99.97479f0 and 0.024792459f0 in a
        # periodic 100 box are 0.04999998 apart (0.05000305 once the image is rounded to Float32), 2D and 3D,
        # :fixed and :min, both partner orders
        for nd in (2, 3), pm_ in (:fixed, :min), (x1, x2) in ((99.97479f0, 0.024792459f0), (0.024792459f0, 99.97479f0))
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = 100.0, boundary = "periodic")
            a, b = f(Float32, (x1, 50.0, 50.0), 1, nd), f(Float32, (x2, 50.0, 50.0), 2, nd)
            m1, m2 = ID._unbind(a, b, prm, 0.0, 0.3)
            @test d64(a, b, 100.0, "periodic") < 0.05 <= d64(m1, m2, 100.0, "periodic")
            @test inbox(m1, 100.0) && inbox(m2, 100.0) && (pm_ == :fixed || m1 === a)
        end
        # near-threshold draws, within a few Float32 steps of r_react across the periodic edge or at a reflecting
        # wall of a 100 box: closer than r_react by the oracle separates to r_react, otherwise nothing moves
        Random.seed!(65)
        n_near = n_far = n_bad = 0
        for k in 1:4000
            nd, T, pm_ = rand((2, 3)), rand((Float32, Float64)), rand((:fixed, :min))
            bnd = rand(("reflecting", "periodic"))
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = 100.0, boundary = bnd)
            dy = 0.01 * rand()
            x1 = bnd == "periodic" ? 100.0 - 0.05 * rand() : 99.9 - 0.04 * rand()
            x2 = x1 + sqrt(0.05^2 - dy^2) + 4e-5 * (rand() - 0.5)
            a, b = f(T, (x1, 50.0, 50.0), 1, nd), f(T, (mod(x2, 100.0), 50.0 + dy, 50.0), 2, nd)
            rand(Bool) && ((a, b) = (b, a))
            D1, D2 = rand(((0.0, 0.3), (0.3, 0.0), (0.0, 0.0), (0.3, 0.3)))
            m1, m2 = ID._unbind(a, b, prm, D1, D2)
            if d64(a, b, 100.0, bnd) < 0.05
                n_near += 1
                (d64(m1, m2, 100.0, bnd) >= 0.05 && inbox(m1, 100.0) && inbox(m2, 100.0)) || (n_bad += 1)
            else
                n_far += 1
                (m1 === a && m2 === b) || (n_bad += 1)
            end
        end
        @test n_near > 1000 && n_far > 1000 && n_bad == 0
        # docs/src/diffusion/rules.md, Distance: formation and dissociation measure one distance. A pair exactly
        # r_react apart by its stored coordinates' minimum image stays in both partner orders (rounding the
        # translated coordinate read 0.04999999999999716 in one order)
        xe = 0.02499999999999432
        for nd in (2, 3), pm_ in (:fixed, :min), (x1, x2) in ((99.975, xe), (xe, 99.975))
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = 100.0, boundary = "periodic")
            a, b = f(Float64, (x1, 50.0, 50.0), 1, nd), f(Float64, (x2, 50.0, 50.0), 2, nd)
            m1, m2 = ID._unbind(a, b, prm, 0.0, 0.0)
            @test m1 === a && m2 === b
        end
        # Float32 pairs 0.05000000006 and 0.0500000005 apart in Float64 (0.049999997 measured in Float32), both
        # immobile in a reflecting box: dissociation keeps them and formation does not re-capture them
        for (nd, p, q) in ((2, (0.009431912f0, 0.013053262f0, 0.0f0), (0.057779297f0, 0.00030452403f0, 0.0f0)),
                           (3, (0.03759359f0, 0.049869124f0, 0.014025932f0),
                               (0.03251302f0, 0.042075932f0, 0.06315285f0))),
            pm_ in (:fixed, :min), swap in (false, true)
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = 1.0, boundary = "reflecting")
            a, b = f(Float32, p, 1, nd), f(Float32, q, 2, nd)
            swap && ((a, b) = (b, a))
            m1, m2 = ID._unbind(a, b, prm, 0.0, 0.0)
            @test m1 === a && m2 === b && !ID.can_dimerize(m1, m2, 0.05)
        end
        # property: no pair that dissociation returns is within formation distance, kept or moved. Pairs within a
        # few units in the last place of r_react, near the low corner of a reflecting box or across a periodic
        # edge, 2D and 3D, Float32 and Float64, every D combination, both track_id orders
        Random.seed!(67)
        n_kept = n_moved = n_recap = 0
        for k in 1:4000
            nd, T, pm_ = rand((2, 3)), rand((Float32, Float64)), rand((:fixed, :min))
            bnd = rand(("reflecting", "periodic"))
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = 1.0, boundary = bnd)
            p = T.(0.05 .* rand(3))
            u = randn(3); nd == 2 && (u[3] = 0.0); u ./= sqrt(sum(abs2, u))
            q = T.(bnd == "periodic" ? mod.(p .+ 0.05 .* u, 1.0) : p .+ 0.05 .* abs.(u))
            j = rand(-8:8)
            q = (q[1], clamp(j >= 0 ? nextfloat(q[2], j) : prevfloat(q[2], -j), zero(T), T(0.5)), q[3])
            i1, i2 = rand(Bool) ? (1, 2) : (2, 1)
            a, b = f(T, p, i1, nd), f(T, q, i2, nd)
            D1, D2 = rand(((0.0, 0.3), (0.3, 0.0), (0.0, 0.0), (0.3, 0.3)))
            m1, m2 = ID._unbind(a, b, prm, D1, D2)
            m1 === a && m2 === b ? (n_kept += 1) : (n_moved += 1)
            ID.can_dimerize(m1, m2, 0.05, ID._period(prm)) && (n_recap += 1)
        end
        @test n_kept > 1000 && n_moved > 1000 && n_recap == 0
        # Float32 partners at 99.88 and 99.89 in a 99.9 reflecting box, and pairs across the periodic boundary
        for nd in (2, 3), pm_ in (:fixed, :min)
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = 99.9, boundary = "reflecting")
            m1, m2 = ID._unbind(f(Float32, (99.88, 50.0, 50.0), 1, nd), f(Float32, (99.89, 50.0, 50.0), 2, nd), prm, 0.0, 0.3)
            @test inbox(m1, 99.9) && inbox(m2, 99.9) && !ID.can_dimerize(m1, m2, 0.05)
            prm = (r_react = 0.05, pair_mobility = pm_, box_size = 10.0, boundary = "periodic")
            for (x1, x2) in ((9.99, 0.005), (0.005, 9.99))
                a, b = f(Float64, (x1, 5.0, 5.0), 1, nd), f(Float64, (x2, 5.0, 5.0), 2, nd)
                m1, m2 = ID._unbind(a, b, prm, 0.0, 0.3)
                @test inbox(m1, 10.0) && inbox(m2, 10.0) && d64(m1, m2, 10.0, "periodic") >= 0.05
                @test pm_ == :fixed || m1 === a
            end
        end

        # B2. the placement allocates nothing and is type stable
        pw = (r_react = 0.05, pair_mobility = :min, box_size = 2.0, boundary = "reflecting")
        place_allocs(g, p1, p2, pw, anchor, s, ::Type{T}) where {T} = @allocated g(p1, p2, pw, anchor, 1, s, T)
        unbind_allocs(g, a, b, pw) = @allocated g(a, b, pw, 0.0, 0.3)
        for (p1, p2) in (((1.0, 1.0), (1.01, 1.0)), ((0.01, 1.0, 1.0), (0.02, 1.0, 1.0))), anchor in (nothing, 1),
            T in (Float32, Float64), bnd in ("reflecting", "periodic")
            pb = merge(pw, (boundary = bnd,))
            s = ID._unbind_spacing(pb, T)
            place_allocs(ID._unbind_positions, p1, p2, pb, anchor, s, T)
            @test place_allocs(ID._unbind_positions, p1, p2, pb, anchor, s, T) == 0
            @test (@inferred ID._unbind_positions(p1, p2, pb, anchor, 1, s, T)) isa Tuple{Bool,NTuple{length(p1),T},NTuple{length(p1),T}}
            a, b = f(T, p1, 1, length(p1)), f(T, p2, 2, length(p1))
            unbind_allocs(ID._unbind, a, b, pb)
            @test unbind_allocs(ID._unbind, a, b, pb) == 0
            @test (@inferred ID._unbind(a, b, pb, 0.0, 0.3)) isa Tuple{typeof(a),typeof(a)}
        end

        # B3. every configuration 0.7.1 accepts still constructs. A box that fits the placement along the pair's
        # axis gets it (the construction's own fit test, not box_size <= 2s); one that cannot leaves the partners
        # where they are (0.7.1's behaviour) with a warning
        @test DiffusionSMLMConfig(box_size=2 * 0.05, r_react=0.05) isa DiffusionSMLMConfig
        @test DiffusionSMLMConfig(box_size=0.05, r_react=0.05, k_off=0.0) isa DiffusionSMLMConfig
        @test DiffusionSMLMConfig(box_size=0.08, r_react=0.05, boundary="reflecting", ndims=3) isa DiffusionSMLMConfig
        tiny = (r_react = 0.05, pair_mobility = :fixed, box_size = 0.08, boundary = "reflecting")
        a = DiffusingEmitter2D{Float64}(0.03, 0.04, 100.0, 0.0, 1, 1, 1, :monomer, nothing)
        b = DiffusingEmitter2D{Float64}(0.05, 0.04, 100.0, 0.0, 1, 1, 2, :monomer, nothing)
        unfit = Ref(false)
        r = @test_logs ID._unbind(a, b, tiny, 0.3, 0.3, unfit)
        @test all(e -> 0 <= e.x <= 0.08 && e.y == 0.04, r) && !ID.can_dimerize(r[1], r[2], 0.05) && !unfit[]
        a = DiffusingEmitter2D{Float64}(0.01, 0.02, 100.0, 0.0, 1, 1, 1, :monomer, nothing)
        b = DiffusingEmitter2D{Float64}(0.03, 0.02, 100.0, 0.0, 1, 1, 2, :monomer, nothing)
        r = @test_logs ID._unbind(a, b, merge(tiny, (box_size = 0.04,)), 0.3, 0.3, unfit)
        @test r == (a, b) && unfit[]
        # simulate warns once per run, not once per session: two runs under one logger give two warnings
        c4 = DiffusionSMLMConfig(box_size=0.04, diff_monomer=0.3, r_react=0.05, d_dimer=0.02, k_off=1e4, dt=0.01,
                                 t_max=0.01, camera_framerate=100.0, camera_exposure=0.01, boundary="reflecting")
        pair4 = BasicSMLD([DiffusingEmitter2D{Float64}(0.01, 0.02, 1.0, 0.0, 1, 1, 1, :dimer, 2),
                           DiffusingEmitter2D{Float64}(0.03, 0.02, 1.0, 0.0, 1, 1, 2, :dimer, 1)], cam32, 1, 1,
                          Dict{String,Any}())
        Random.seed!(66)
        logs, _ = Test.collect_test_logs(() -> (simulate(c4; γ=1e3, starting_conditions=pair4);
                                                simulate(c4; γ=1e3, starting_conditions=pair4)))
        @test count(l -> occursin("too small to place dissociated", string(l.message)), logs) == 2
        Random.seed!(62)
        st, _ = simulate(DiffusionSMLMConfig(density=400.0, box_size=0.08, r_react=0.05, d_dimer=0.01, k_off=200.0,
                                             dt=0.001, t_max=0.05, camera_framerate=100.0, camera_exposure=0.01);
                         γ=500.0, camera=cam32)
        @test all(e -> 0 <= e.x <= 0.08 && 0 <= e.y <= 0.08, st.emitters)
        # a pair formed at the periodic edge is wrapped into the box on the formation step (0.7.1 recorded the
        # partner outside for one step): 2D and 3D, Float32 and Float64, both partner orders
        for nd in (2, 3), T in (Float32, Float64), (x1, x2) in ((0.995, 0.999), (0.001, 0.005))
            prm = DiffusionSMLMConfig(box_size=1.0, boundary="periodic", r_react=0.05, d_dimer=0.03, diff_monomer=0.3,
                                      ndims=nd)
            a, b = f(T, (x1, 0.5, 0.5), 1, nd), f(T, (x2, 0.5, 0.5), 2, nd)
            out = ID.update_system([a, b], prm, 0.001)
            @test all(e -> e.state == :dimer && inbox(e, 1.0), out)
            @test isapprox(d64(out[1], out[2], 1.0, "periodic"), 0.03; atol=1e-6)
        end
        # docs/src/diffusion/rules.md, Distance: monomers within r_react across the periodic edge form a pair (0.7.1
        # measured the plain difference and never formed one), placed from the minimum image: a mobile pair
        # d_dimer apart about the edge, an anchored pair (:min, track 1 immobile) keeping the anchor; 2D and 3D,
        # Float32 and Float64, both partner orders
        for nd in (2, 3), T in (Float32, Float64), (x1, x2) in ((0.99, 0.01), (0.01, 0.99)), pm_ in (:fixed, :min)
            prm = DiffusionSMLMConfig(box_size=1.0, boundary="periodic", r_react=0.05, d_dimer=0.03, diff_monomer=0.3,
                                      ndims=nd, pair_mobility=pm_)
            a, b = f(T, (x1, 0.5, 0.5), 1, nd), f(T, (x2, 0.5, 0.5), 2, nd)
            out = ID.update_system([a, b], prm, 0.001; track_D=Dict(1 => 0.0))
            o1, o2 = out[findfirst(e -> e.track_id == 1, out)], out[findfirst(e -> e.track_id == 2, out)]
            @test all(e -> e.state == :dimer && inbox(e, 1.0), out)
            @test isapprox(d64(o1, o2, 1.0, "periodic"), 0.03; atol=1e-6)
            @test pm_ == :min ? ID._coords(o1) == ID._coords(a) : all(e -> min(e.x, 1 - e.x) < 0.02, out)
        end
        # docs/src/diffusion/rules.md, Orientation: a forming pair is oriented along the minimum-image displacement,
        # never the rounded image. Cases where the translated partner rounds onto the other: 3D Float32 x 100 and
        # 1e-6 in a 100.000001 box, and x 1.0 and 1e-17 in a unit box (2D and 3D); both orders, :fixed and :min,
        # mobile or with track 1 immobile
        for (T, L, xs, nds) in ((Float32, 100.000001, (100.0, 1e-6), (3,)), (Float64, 1.0, (1.0, 1e-17), (2, 3))),
            nd in nds, rev in (false, true), pm_ in (:fixed, :min), D1 in (0.0, 0.3)
            prm = DiffusionSMLMConfig(box_size=L, boundary="periodic", r_react=0.05, d_dimer=0.03, diff_monomer=0.3,
                                      ndims=nd, pair_mobility=pm_)
            x1, x2 = rev ? reverse(xs) : xs
            out = ID.update_system([f(T, (x1, 0.5, 0.5), 1, nd), f(T, (x2, 0.5, 0.5), 2, nd)], prm, 0.001;
                                   track_D=Dict(1 => D1))
            @test all(e -> e.state == :dimer && all(isfinite, ID._coords(e)) && inbox(e, L), out)
            @test isapprox(d64(out[1], out[2], L, "periodic"), 0.03; atol=4 * sqrt(nd) * eps(T) * max(1, L))
        end
        # coincident partners form along +x about their position, with no random draw
        for nd in (2, 3), T in (Float32, Float64), bnd in ("periodic", "reflecting")
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=0.05, d_dimer=0.03, ndims=nd)
            a, b = f(T, (0.5, 0.5, 0.5), 1, nd), f(T, (0.5, 0.5, 0.5), 2, nd)
            Random.seed!(68); r0 = rand(); Random.seed!(68)
            out = ID.update_system([a, b], prm, 0.001)
            @test rand() == r0
            @test ID._coords(out[1]) == ID._coords(f(T, (0.5 - 0.015, 0.5, 0.5), 1, nd)) &&
                  ID._coords(out[2]) == ID._coords(f(T, (0.5 + 0.015, 0.5, 0.5), 2, nd))
        end
        # docs/src/diffusion/rules.md, Orientation: whatever the displacement, the positions are finite and inside
        # the box and the bond is d_dimer by minimum image; its direction is exact whenever the displacement is
        # normal in the coordinate type. Displacements from 1e-3 down to the smallest subnormal (Float32 to 1e-45,
        # Float64 to 1e-300 and nextfloat(0.0)), along one axis or all of them (the diagonal), across the periodic
        # edge (1.0 to δ, which includes 3D Float32 z 1.0 and 1e-22 or 1e-23) or from 0 (periodic and reflecting),
        # both orders. The direction: along those axes with the displacement's sign
        bvec(a, b, bnd) = ntuple(i -> Float64(argmin(abs, big(cs(b)[i]) - big(cs(a)[i]) + j
                                                     for j in (bnd == "periodic" ? (-1, 0, 1) : (0,)))), length(cs(a)))
        tinies(T) = [T == Float32 ? 10.0 .^ -(3:45) : 10.0 .^ -[3:45; 50:10:300]; nextfloat(zero(T))]
        starts = ((1.0, "periodic"), (0.0, "periodic"), (0.0, "reflecting"))
        function tiny_check!(fails, tg, out, bnd, nd, axes, sgn, T, δ)
            o1, o2 = out[findfirst(e -> e.track_id == 1, out)], out[findfirst(e -> e.track_id == 2, out)]
            all(e -> e.state == :dimer && all(isfinite, ID._coords(e)) && inbox(e, 1.0), out) ||
                return push!(fails, "$tg: not a finite pair inside the box")
            tol, b = 4 * sqrt(nd) * eps(T), bvec(o1, o2, bnd)
            abs(d64(o1, o2, 1.0, bnd) - 0.03) <= tol || push!(fails, "$tg: bond $(d64(o1, o2, 1.0, bnd))")
            T(δ) >= floatmin(T) || return
            c = sgn * 0.03 / sqrt(length(axes))
            all(i -> abs(b[i] - (i in axes ? c : 0.0)) <= tol, 1:nd) || push!(fails, "$tg: bond vector $b")
        end
        # formation: :fixed and :min, mobile or with track 1 immobile (the direction mirrored across a reflecting
        # anchor at δ, whose partner would leave the box)
        fails, n_tiny = String[], 0
        for T in (Float32, Float64), nd in (2, 3), k in [1:nd; 0], δ in tinies(T), (lo, bnd) in starts,
            rev in (false, true), pm_ in (:fixed, :min), D1 in (0.0, 0.3)
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=0.05, d_dimer=0.03, diff_monomer=0.3,
                                      ndims=nd, pair_mobility=pm_)
            axes = k == 0 ? (1:nd) : (k:k)
            ps = ntuple(i -> ntuple(j -> j in axes ? (i == 1 ? lo : δ) : 0.5, nd), 2)
            p1, p2 = rev ? reverse(ps) : ps
            tg = "formation $T $(nd)D axes $axes δ=$δ from $lo $bnd rev=$rev $pm_ D1=$D1"
            n_tiny += 1
            out = try
                ID.update_system([f(T, p1, 1, nd), f(T, p2, 2, nd)], prm, 0.001; track_D=Dict(1 => D1))
            catch err
                push!(fails, "$tg: $(typeof(err))"); continue
            end
            sgn = rev && !(bnd == "reflecting" && pm_ == :min && D1 == 0.0) ? -1 : 1
            tiny_check!(fails, tg, out, bnd, nd, axes, sgn, T, δ)
        end
        @test n_tiny == 7 * 3 * 8 * (44 + 70)
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 10))
        # the bound step, with translation, rotation and dissociation off: the pair keeps its orientation from the
        # partners' displacement, never the partner's rounded image (Float32 (1, .5, .5) and (1e-23, .5, .5) in a
        # periodic unit box are bound along x)
        dm(T, p, id, pid, nd) = nd == 2 ? DiffusingEmitter2D{T}(p[1], p[2], 100.0, 0.0, 1, 1, id, :dimer, pid) :
                                          DiffusingEmitter3D{T}(p[1], p[2], p[3], 100.0, 0.0, 1, 1, id, :dimer, pid)
        fails, n_tiny = String[], 0
        for T in (Float32, Float64), nd in (2, 3), k in [1:nd; 0], δ in tinies(T), (lo, bnd) in starts, rev in (false, true)
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=0.05, d_dimer=0.03, ndims=nd, k_off=0.0,
                                      diff_dimer=0.0, diff_dimer_rot=0.0)
            axes = k == 0 ? (1:nd) : (k:k)
            ps = ntuple(i -> ntuple(j -> j in axes ? (i == 1 ? lo : δ) : 0.5, nd), 2)
            p1, p2 = rev ? reverse(ps) : ps
            tg = "bound $T $(nd)D axes $axes δ=$δ from $lo $bnd rev=$rev"
            n_tiny += 1
            out = try
                ID.update_system([dm(T, p1, 1, 2, nd), dm(T, p2, 2, 1, nd)], prm, 0.001)
            catch err
                push!(fails, "$tg: $(typeof(err))"); continue
            end
            tiny_check!(fails, tg, out, bnd, nd, axes, rev ? -1 : 1, T, δ)
        end
        @test n_tiny == 7 * 3 * 2 * (44 + 70)
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 10))
        # a split (docs/src/diffusion/rules.md, Dissociation): a bound pair closer than
        # r_react with k_off dt = 1000 always splits, and its partners end finite, inside
        # the box, about the separation s apart and, for a normal displacement, along its
        # direction (mirrored across the anchor when that anchored split in a reflecting box
        # from 0 cannot leave the box); track_D gives both monomers D = 0 (:min needs
        # diff_monomer > 0 in the config), so they do not move afterward
        fails, n_tiny = String[], 0
        for T in (Float32, Float64), nd in (2, 3), k in [1:nd; 0], δ in tinies(T),
            (lo, bnd) in starts,
            rev in (false, true), pm_ in (:fixed, :min)
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=0.05,
                                      d_dimer=0.03, ndims=nd,
                                      k_off=1e6, diff_monomer=0.3, pair_mobility=pm_)
            axes = k == 0 ? (1:nd) : (k:k)
            ps = ntuple(i -> ntuple(j -> j in axes ? (i == 1 ? lo : δ) : 0.5, nd), 2)
            p1, p2 = rev ? reverse(ps) : ps
            tg = "split $T $(nd)D axes $axes δ=$δ from $lo $bnd rev=$rev $pm_"
            n_tiny += 1
            out = try
                ID.update_system([dm(T, p1, 1, 2, nd), dm(T, p2, 2, 1, nd)], prm, 0.001;
                                 track_D=Dict(1 => 0.0, 2 => 0.0))
            catch err
                push!(fails, "$tg: $(typeof(err))"); continue
            end
            o1, o2 = out[findfirst(e -> e.track_id == 1, out)],
                out[findfirst(e -> e.track_id == 2, out)]
            all(e -> e.state == :monomer && all(isfinite, ID._coords(e)) && inbox(e, 1.0),
                out) ||
                (push!(fails, "$tg: not two finite monomers inside the box"); continue)
            s, tol = ID._unbind_spacing(prm, T), 4 * sqrt(nd) * eps(T)
            d64(o1, o2, 1.0, bnd) >= 0.05 || push!(fails, "$tg: closer than r_react")
            abs(d64(o1, o2, 1.0, bnd) - s) <= tol ||
                push!(fails, "$tg: spacing $(d64(o1, o2, 1.0, bnd))")
            T(δ) >= floatmin(T) || continue
            sgn = rev && !(bnd == "reflecting" && pm_ == :min) ? -1 : 1
            b, c = bvec(o1, o2, bnd), sgn * s / sqrt(length(axes))
            all(i -> abs(b[i] - (i in axes ? c : 0.0)) <= tol, 1:nd) ||
                push!(fails, "$tg: bond vector $b")
        end
        @test n_tiny == 7 * 3 * 4 * (44 + 70)
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 10))
        # docs/src/diffusion/rules.md, A bound pair and the box: the boundary is applied in Float64 and each end
        # converted once, and the step carries its orientation. A diagonal pair at 0.5 and 0.5 + 0.03/sqrt(N) per
        # axis, diff_dimer 1e6 (the center crosses the box many times), rotation and dissociation off: after one
        # step it is d_dimer apart along its diagonal, within the rounding tolerance (seed 1, Float32, 3D,
        # periodic moved 0.03000352); 20 seeds, 2D and 3D, Float32 and Float64, periodic and reflecting
        fails = String[]
        for T in (Float32, Float64), nd in (2, 3), bnd in ("periodic", "reflecting"), seed in 1:20
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=0.05, d_dimer=0.03, ndims=nd, k_off=0.0,
                                      diff_dimer=1e6, diff_dimer_rot=0.0)
            pair = [dm(T, ntuple(_ -> 0.5, nd), 1, 2, nd), dm(T, ntuple(_ -> 0.5 + 0.03 / sqrt(nd), nd), 2, 1, nd)]
            Random.seed!(seed)
            out = ID.update_system(pair, prm, 0.001)
            tg = "$T $(nd)D $bnd seed $seed"
            all(e -> e.state == :dimer && all(isfinite, ID._coords(e)) && inbox(e, 1.0), out) ||
                (push!(fails, "$tg: not a finite pair inside the box"); continue)
            tol, b = 4 * sqrt(nd) * eps(T), bvec(out[1], out[2], bnd)
            all(i -> abs(b[i] - 0.03 / sqrt(nd)) <= tol, 1:nd) || push!(fails, "$tg: bond vector $b")
        end
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 10))
        # docs/src/diffusion/rules.md, Distance: a normal displacement never measures as zero. (0,0,0) and 1e-200 on
        # each axis are sqrt(3)e-200 apart, so they do not form at r_react 1e-201
        a, b = f(Float64, (0.0, 0.0, 0.0), 1, 3), f(Float64, (1e-200, 1e-200, 1e-200), 2, 3)
        @test isapprox(ID._sep(ID._pos(a), ID._pos(b), nothing), sqrt(3) * 1e-200; rtol=4eps())
        for bnd in ("periodic", "reflecting")
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=1e-201, d_dimer=0.03, ndims=3)
            @test !ID.can_dimerize(a, b, 1e-201, ID._period(prm))
            @test all(e -> e.state == :monomer, ID.update_system([a, b], prm, 0.001))
        end
        # docs/src/diffusion/rules.md, Orientation: a bound 3D pair closer than 1e-19, coincident included, steps to
        # finite positions inside the box, d_dimer apart; along each axis from 0, reflecting and periodic, :fixed
        # and :min
        fails = String[]
        for T in (Float32, Float64), s in (T == Float32 ? (0.0, 1e-20, 1e-23, 1e-30, 1e-45) : (0.0, 1e-20, 1e-160, 1e-200, 1e-320)),
            k in 1:3, bnd in ("reflecting", "periodic"), pm_ in (:fixed, :min)
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=0.05, d_dimer=0.03, ndims=3, k_off=0.0,
                                      pair_mobility=pm_)
            p1, p2 = ntuple(j -> j == k ? 0.0 : 0.5, 3), ntuple(j -> j == k ? s : 0.5, 3)
            pair = [DiffusingEmitter3D{T}(p1..., 100.0, 0.0, 1, 1, 1, :dimer, 2),
                    DiffusingEmitter3D{T}(p2..., 100.0, 0.0, 1, 1, 2, :dimer, 1)]
            tg = "$T sep $s axis $k $bnd $pm_"
            out = try
                ID.update_system(pair, prm, 0.001)
            catch err
                push!(fails, "$tg: $(typeof(err))"); continue
            end
            all(e -> e.state == :dimer && all(isfinite, ID._coords(e)) && inbox(e, 1.0), out) ||
                (push!(fails, "$tg: not a finite pair inside the box"); continue)
            abs(d64(out[1], out[2], 1.0, bnd) - 0.03) <= 4 * sqrt(3) * eps(T) || push!(fails, "$tg: bond")
        end
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 10))
        # docs/src/diffusion/rules.md, A bound pair and the box: formation and the bound
        # step place once in Float64, so a Float32 pair is its Float64 twin (the same
        # coordinate values) converted to Float32 once, each end clamped into the box
        function twin_check!(fails, tg, es32, prm, L, seed; track_D=nothing)
            es64 = [restamp64(e) for e in es32]
            Random.seed!(seed); o32 = ID.update_system(es32, prm, 0.001; track_D=track_D)
            Random.seed!(seed); o64 = ID.update_system(es64, prm, 0.001; track_D=track_D)
            for id in (1, 2)
                e32, e64 = o32[findfirst(e -> e.track_id == id, o32)],
                    o64[findfirst(e -> e.track_id == id, o64)]
                want = map(x -> ID._inbox(Float32, x, L), Float64.(ID._coords(e64)))
                all(isfinite, ID._coords(e32)) && ID._coords(e32) == want ||
                    push!(fails, "$tg: track $id $(ID._coords(e32)) != $want")
            end
            return o32
        end
        restamp64(e) = e isa DiffusingEmitter2D ?
            DiffusingEmitter2D{Float64}(Float64(e.x), Float64(e.y), e.photons, e.timestamp,
                                        e.frame, e.dataset,
                                        e.track_id, e.state, e.partner_id) :
            DiffusingEmitter3D{Float64}(Float64(e.x), Float64(e.y), Float64(e.z), e.photons,
                                        e.timestamp, e.frame,
                                        e.dataset, e.track_id, e.state, e.partner_id)
        Random.seed!(71)
        fails, n_twin, n_formed = String[], 0, 0
        for nd in (2, 3), bnd in ("periodic", "reflecting"), pm_ in (:fixed, :min),
            D1 in (0.0, 0.3),
            L in (1.0, 100.000001), trial in 1:400, bound in (false, true)
            prm = DiffusionSMLMConfig(box_size=L, boundary=bnd, r_react=0.05, d_dimer=0.03,
                                      ndims=nd, k_off=0.0,
                                      diff_monomer=0.3, diff_dimer=0.1, diff_dimer_rot=0.5,
                                          pair_mobility=pm_)
            wrap(x) = bnd == "periodic" ? mod(x, L) : clamp(x, 0.0, L)
            a = ntuple(_ -> L * rand(), nd)
            off = bound ? (w = randn(nd); 0.03 .* w ./ sqrt(sum(abs2, w))) :
                  ntuple(_ -> 0.04rand() - 0.02, nd)
            p1 = Float32.(a)
            p2 = Float32.(wrap.(a .+ off))
            es = bound ? [dm(Float32, p1, 1, 2, nd), dm(Float32, p2, 2, 1, nd)] :
                         [f(Float32, p1, 1, nd), f(Float32, p2, 2, nd)]
            tg = "twin $nd D $bnd $pm_ D1=$D1 L=$L bound=$bound trial $trial"
            n_twin += 1
            o = twin_check!(fails, tg, es, prm, L, n_twin; track_D=Dict(1 => D1, 2 => 0.3))
            bound || (n_formed += all(e -> e.state == :dimer, o))
        end
        @test n_twin == 2 * 2 * 2 * 2 * 2 * 400 * 2
        @test n_formed == n_twin / 2
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 10))
        # Codex's example: Float32 monomers (0.99, 0.5) and (0.999, 0.5) in a periodic unit
        # box
        prm = DiffusionSMLMConfig(box_size=1.0, boundary="periodic", r_react=0.05,
                                  d_dimer=0.03, pair_mobility=:fixed)
        out = ID.update_system([f(Float32, (0.99, 0.5), 1, 2),
                                f(Float32, (0.999, 0.5), 2, 2)], prm, 0.001)
        @test (out[1].x, out[2].x) == (0.9795f0, 0.009500011f0)
        # Claude's example: a Float32 bound pair at x = 100 and 1e-6 in a periodic box of
        # 100.000001
        prm = DiffusionSMLMConfig(box_size=100.000001, boundary="periodic", r_react=0.05,
                                  d_dimer=0.03, k_off=0.0,
                                  diff_dimer=0.0, diff_dimer_rot=0.0)
        fails = String[]
        twin_check!(fails, "claude",
                    [dm(Float32, (100.0, 50.0), 1, 2, 2),
                     dm(Float32, (1f-6, 50.0), 2, 1, 2)],
                    prm, 100.000001, 1)
        # Codex's overflow cases: finite, inside the box, and the Float64 twin converted
        # once
        prm = DiffusionSMLMConfig(box_size=3e38, boundary="periodic", r_react=1e31,
                                  d_dimer=1e30)
        o = twin_check!(fails, "overflow formation",
                        [f(Float32, (2f38, 0f0), 1, 2), f(Float32, (2f38, 0f0), 2, 2)],
                        prm, 3e38, 1)
        @test all(e -> e.state == :dimer && inbox(e, 3e38), o)
        prm = DiffusionSMLMConfig(box_size=3e38, boundary="periodic", r_react=1e31,
                                  d_dimer=1e30, k_off=0.0,
                                  diff_dimer=0.0, diff_dimer_rot=0.0)
        o = twin_check!(fails, "overflow bound",
                        [dm(Float32, (3f38, 0f0), 1, 2, 2),
                         dm(Float32, (1f38, 0f0), 2, 1, 2)],
                        prm, 3e38, 1)
        @test all(e -> e.state == :dimer && inbox(e, 3e38), o)
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 10))
        # formation allocates nothing beyond a step in which nothing forms (warmed; two monomers, mobile or with
        # track 1 immobile)
        step_allocs(es, prm, tD) = @allocated ID.update_system(es, prm, 0.001; track_D=tD)
        for nd in (2, 3), T in (Float32, Float64), bnd in ("periodic", "reflecting"), pm_ in (:fixed, :min),
            tD in (Dict{Int,Float64}(), Dict(1 => 0.0))
            prm = DiffusionSMLMConfig(box_size=1.0, boundary=bnd, r_react=0.05, d_dimer=0.03, ndims=nd,
                                      pair_mobility=pm_)
            forming = [f(T, (0.5, 0.5, 0.5), 1, nd), f(T, (0.52, 0.5, 0.5), 2, nd)]
            apart = [f(T, (0.5, 0.5, 0.5), 1, nd), f(T, (0.8, 0.5, 0.5), 2, nd)]
            step_allocs(forming, prm, tD); step_allocs(apart, prm, tD)
            @test step_allocs(forming, prm, tD) <= step_allocs(apart, prm, tD)
        end

        # Under :fixed a split closer than r_react spreads both partners about their midpoint, moving an immobile
        # one: one warning per run, naming dissociation. Under :min the immobile partner stays and nothing warns.
        # One step: the pair splits (k_off dt = 100) and nothing forms
        pair = [DiffusingEmitter2D{Float64}(0.5, 0.5, 1.0, 0.0, 1, 1, 1, :dimer, 2),
                DiffusingEmitter2D{Float64}(0.51, 0.5, 1.0, 0.0, 1, 1, 2, :dimer, 1)]
        for (pm_, n) in ((:fixed, 1), (:min, 0))
            c = DiffusionSMLMConfig(box_size=1.0, diff_monomer=0.3, r_react=0.05, d_dimer=0.01, k_off=1e4, dt=0.01,
                                    t_max=0.01, camera_framerate=100.0, camera_exposure=0.01, pair_mobility=pm_)
            Random.seed!(64)
            logs, _ = Test.collect_test_logs(() -> simulate(c; γ=1e3, starting_conditions=BasicSMLD(pair, cam32, 1, 1,
                                                 Dict{String,Any}("monomer_D" => Dict(1 => 0.0))))[1])
            w = filter(l -> occursin("use pair_mobility = :min", string(l.message)), logs)
            @test length(w) == n && all(l -> occursin("dissociation", string(l.message)), w)
        end
    end

    @testset "(m) main reviewer of #36" begin
        pa = static_params(dt=0.01, diff_monomer=0.5)
        pb = static_params(dt=0.001, diff_monomer=0.5)
        # B2. default and photons= sources keep their photons per record at a new dt, as in 0.7.1, over two hops;
        # the stored γ is the kept photons over the new dt
        Random.seed!(41)
        sd, _ = simulate(pa; override_count=3, camera=cam32)
        sp, _ = @test_logs (:warn, r"photons is ignored") match_mode=:any simulate(
            pa; photons=200.0, override_count=3, camera=cam32)
        for (src, p, source) in ((sd, 1000.0, "default"), (sp, 200.0, "photons"))
            @test src.metadata["rate_source"] == source
            h1, _ = simulate(pb; starting_conditions=src, camera=cam32)
            h2, _ = simulate(pa; starting_conditions=h1, camera=cam32)
            for (h, q) in ((h1, pb), (h2, pa))
                @test all(e -> e.photons == p, h.emitters)
                @test h.metadata["γ"] == p / q.dt
                @test h.metadata["rate_source"] == source
            end
        end
        # a γ source keeps its rate at a new dt; an explicit γ on a continuation makes a γ source
        Random.seed!(42)
        sg, _ = simulate(pa; γ=1e4, override_count=3, camera=cam32)
        @test sg.metadata["rate_source"] == "γ"
        hg, _ = simulate(pb; starting_conditions=sg, camera=cam32)
        @test all(e -> e.photons == 1e4 * pb.dt, hg.emitters)
        @test hg.metadata["γ"] == 1e4 && hg.metadata["rate_source"] == "γ"
        hx, _ = simulate(pb; starting_conditions=sd, γ=2e4, camera=cam32)
        @test all(e -> e.photons == 2e4 * pb.dt, hx.emitters)
        @test hx.metadata["rate_source"] == "γ"

        # B1. a run without a mixture stores no per-track D, so a changed diff_monomer applies at every hop
        pm(D) = static_params(dt=1.25e-3, t_max=0.05, diff_monomer=D, r_react=1e-6)
        Random.seed!(43)
        r1, _ = simulate(pm(0.5); override_count=3, camera=cam32)
        r2, _ = simulate(pm(0.5); starting_conditions=r1, camera=cam32)
        @test isempty(r2.metadata["monomer_D"])
        r3, _ = simulate(pm(0.0); starting_conditions=r2, camera=cam32)
        @test all(id -> length(unique((e.x, e.y) for e in r3.emitters if e.track_id == id)) == 1, 1:3)
        r4, _ = simulate(pm(0.5); starting_conditions=r3, camera=cam32)
        @test all(id -> length(unique((e.x, e.y) for e in r4.emitters if e.track_id == id)) > 1, 1:3)

        # a saved D that overrides a changed diff_monomer or mixture warns; the same config does not
        pmix(mix; D=0.5) = static_params(dt=1.25e-3, t_max=0.02, diff_monomer=D, monomer_mobility=mix)
        Random.seed!(44)
        sm, _ = simulate(pmix([(0.5, 0.0), (0.5, 0.1)]); override_count=6, camera=cam32)
        @test_logs (:warn, r"output records .* deprecated") match_mode=:any simulate(
            pmix([(0.5, 0.0), (0.5, 0.1)]); starting_conditions=sm, camera=cam32)
        @test_logs (:warn, r"saved D") match_mode=:any simulate(
            pmix(Tuple{Float64,Float64}[]); starting_conditions=sm, camera=cam32)
        @test_logs (:warn, r"saved D") match_mode=:any simulate(
            pmix([(1.0, 0.2)]); starting_conditions=sm, camera=cam32)
    end

    @testset "(n) continuation rule" begin
        # docs/src/diffusion/rules.md, Continuation: brightness, D and dt over mixed sources, partial D and two hops
        restamp = SMLMSim.InteractionDiffusion.restamp
        recs(s, id) = filter(e -> e.track_id == id, s.emitters)
        moved(s, id) = length(unique((e.x, e.y) for e in recs(s, id))) > 1
        cfg(; dt=0.005, D=0.3, mix=Tuple{Float64,Float64}[]) = static_params(dt=dt, t_max=0.02, box_size=5.0,
            diff_monomer=D, monomer_mobility=mix, r_react=0.0)
        go(c; kw...) = simulate(c; override_count=4, camera=cam32, kw...)[1]
        mixA = [(0.5, 0.0), (0.5, 0.2)]
        Random.seed!(50)
        # (γ keyword of the source run or nothing, its config, its output)
        # two sources at dt 0.0025, so a concatenation's colliding ids resume the other run's records
        srcs = [(1e4, cfg(), go(cfg(); γ=1e4)), (2e4, cfg(dt=0.0025, mix=mixA), go(cfg(dt=0.0025, mix=mixA); γ=2e4)),
                (nothing, cfg(), go(cfg())), (nothing, cfg(dt=0.0025, mix=mixA), go(cfg(dt=0.0025, mix=mixA))),
                (nothing, cfg(), @test_logs((:warn, r"deprecated"), match_mode=:any, go(cfg(); photons=300.0)))]
        wrap(es, s) = BasicSMLD(es, s.camera, s.n_frames, 1, copy(s.metadata))
        shift(es, k) = [DiffusingEmitter2D{Float64}(e.x, e.y, e.photons, e.timestamp, e.frame, e.dataset, e.track_id + k,
                                                    e.state, e.partner_id) for e in es]
        # (name, input SMLD); the metadata is always the first run's
        function inputs(a, b)
            s = a[3]
            last_f = s.n_frames
            edited = [e.track_id == 1 && e.frame == last_f ? restamp(e; photons=2 * e.photons) : e for e in s.emitters]
            return [("single", wrap(s.emitters, s)),
                    ("filtered", wrap(filter(e -> e.track_id <= 2, s.emitters), s)),
                    ("cut", wrap(filter(e -> e.frame < last_f, s.emitters), s)),
                    ("edited", wrap(edited, s)),
                    ("concat distinct", wrap(vcat(s.emitters, shift(b[3].emitters, 100)), s)),
                    ("concat colliding", wrap(vcat(s.emitters, b[3].emitters), s))]
        end
        configs = [cfg(dt=0.0025, D=0.3), cfg(dt=0.0025, mix=[(0.5, 0.05), (0.5, 0.4)]),
                   cfg(dt=0.0025, mix=[(0.9, 0.0), (0.1, 0.2)])]
        fails = String[]
        nrun = ntie = 0
        for a in srcs, b in srcs, (name, X) in inputs(a, b), c in configs
            name in ("single", "filtered", "cut", "edited") && b !== srcs[1] && continue
            name == "concat distinct" && a === b && continue   # identical positions would dimerize
            nrun += 1
            γa, ca, sa = a
            # resumed tracks and the photons of each one's latest record in the last frame
            lastf = maximum(e -> e.frame, X.emitters)
            R, ts = Dict{Int,Float64}(), Dict{Int,Float64}()
            for e in X.emitters
                e.frame == lastf || continue
                (!haskey(ts, e.track_id) || e.timestamp > ts[e.track_id]) && (ts[e.track_id] = e.timestamp; R[e.track_id] = e.photons)
            end
            # two last-frame records of one track at one timestamp: unknown provenance
            lastrecs = [(e.track_id, e.timestamp) for e in X.emitters if e.frame == lastf]
            tie = length(unique(lastrecs)) < length(lastrecs)
            restampγ = !tie && γa !== nothing && all(p -> p == γa * ca.dt, values(R))
            savedA = sa.metadata["monomer_D"]
            keep(t) = !tie && haskey(savedA, t)
            source = restampγ ? "γ" : !tie && sa.metadata["rate_source"] == "default" ? "default" : "photons"
            logs, s1 = Test.collect_test_logs(() -> simulate(c; starting_conditions=X, camera=cam32)[1])
            warned(r) = any(l -> occursin(r, string(l.message)), logs)
            _, s2 = Test.collect_test_logs(() -> simulate(cfg(dt=0.005, D=0.0); starting_conditions=s1, camera=cam32)[1])
            tag = "$(name) γ=$(γa) mix=$(ca.monomer_mobility) -> $(c.monomer_mobility)"
            md1, md2 = s1.metadata["monomer_D"], s2.metadata["monomer_D"]
            # every resumed molecule, and only those, in both hops
            Set(e.track_id for e in s1.emitters) == Set(e.track_id for e in s2.emitters) == Set(keys(R)) ||
                push!(fails, "$tag: resumed tracks")
            s1.metadata["rate_source"] == source || push!(fails, "$tag: rate_source")
            for t in keys(R)
                # brightness, hop 1 and hop 2
                all(e -> e.photons == (restampγ ? γa * c.dt : R[t]), recs(s1, t)) || push!(fails, "$tag: brightness hop 1, track $t")
                all(e -> e.photons == (restampγ ? γa * 0.005 : R[t]), recs(s2, t)) || push!(fails, "$tag: brightness hop 2, track $t")
                # D, hop 1
                if keep(t)
                    get(md1, t, NaN) == savedA[t] || push!(fails, "$tag: saved D kept, track $t")
                elseif isempty(c.monomer_mobility)
                    (!haskey(md1, t) && moved(s1, t)) || push!(fails, "$tag: run-time diff_monomer, track $t")
                else
                    get(md1, t, NaN) in last.(c.monomer_mobility) || push!(fails, "$tag: fresh draw, track $t")
                end
                # D, hop 2 at diff_monomer = 0: a saved or drawn D is kept, a run-time one is never saved
                if haskey(md1, t)
                    get(md2, t, NaN) == md1[t] || push!(fails, "$tag: hop 2 keeps D, track $t")
                else
                    (!haskey(md2, t) && !moved(s2, t)) || push!(fails, "$tag: hop 2 run-time D, track $t")
                end
            end
            warned(r"not every resumed molecule carries") == (!tie && γa !== nothing && !restampγ) || push!(fails, "$tag: brightness warning")
            warned(r"same timestamp") == tie || push!(fails, "$tag: provenance warning")
            ntie += tie
            warned(r"differs from the source run's") == (any(keep, keys(R)) && c.monomer_mobility != ca.monomer_mobility) ||
                push!(fails, "$tag: mixture warning")
        end
        @test nrun == 5 * 4 * 3 + (25 * 2 - 5) * 3
        @test ntie >= 25 * 3   # every colliding concatenation of these sources ties at a frame-boundary timestamp
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 20))

        # a non-String rate_source reads as "photons"; a γ source without a saved dt keeps its photons, with the warning
        s = srcs[1][3]
        X = wrap(s.emitters, s)
        X.metadata["rate_source"] = :γ
        sx = simulate(cfg(dt=0.0025); starting_conditions=X, camera=cam32)[1]
        @test sx.metadata["rate_source"] == "photons" && all(e -> e.photons == 1e4 * 0.005, sx.emitters)
        X = wrap(s.emitters, s)
        delete!(X.metadata, "dt")
        sx = @test_logs (:warn, r"not every resumed molecule carries") match_mode=:any simulate(cfg(dt=0.0025); starting_conditions=X, camera=cam32)[1]
        @test all(e -> e.photons == 1e4 * 0.005, sx.emitters)
        # guard (passes on 65e3f6f too): an SMLD converted to Float32 keeps its γ rate and its saved D, without a warning
        Random.seed!(51)
        s = go(cfg(mix=mixA); γ=1234.567)
        f32 = [DiffusingEmitter2D{Float32}(e.x, e.y, e.photons, e.timestamp, e.frame, e.dataset, e.track_id, e.state,
                                           e.partner_id) for e in s.emitters]
        X = wrap(f32, s)
        @test all(e -> e.photons != 1234.567 * 0.005, X.emitters)
        sx = @test_logs (:warn, r"output records .* deprecated") simulate(
            cfg(dt=0.0025, mix=mixA); starting_conditions=X, camera=cam32)[1]
        @test all(e -> e.photons == Float32(1234.567 * 0.0025), sx.emitters)
        @test sx.metadata["monomer_D"] == s.metadata["monomer_D"] && sx.metadata["rate_source"] == "γ"
    end

    @testset "(r) main reviewer of #36 on 65e3f6f..a0d0af5" begin
        # docs/src/diffusion/rules.md, Continuation: the Provenance and D sentences
        cfg(; dt=0.005, mix=[(0.5, 0.0), (0.5, 0.2)]) = static_params(dt=dt, t_max=0.02, box_size=5.0,
            diff_monomer=0.3, monomer_mobility=mix, r_react=0.0)
        wrap(es, s) = BasicSMLD(es, s.camera, s.n_frames, 1, copy(s.metadata))
        Random.seed!(60)
        s, _ = simulate(cfg(); γ=1e4, override_count=4, camera=cam32)
        # SHOULD-1: a run concatenated with itself (two last-frame records of a track at one timestamp) has unknown
        # provenance: no γ, rate source, saved D or class, one warning; each molecule keeps its photons per record
        X = wrap(vcat(s.emitters, s.emitters), s)
        x = @test_logs((:warn, r"extract_end_state is deprecated"),
                       (:warn, r"same timestamp"), extract_end_state(X))
        @test !any(k -> haskey(x.metadata, k), ("γ", "rate_source", "monomer_D", "monomer_class"))
        @test length(x.emitters) == 4
        sx = @test_logs (:warn, r"same timestamp") match_mode=:any simulate(cfg(dt=0.0025); starting_conditions=X, camera=cam32)[1]
        @test sx.metadata["rate_source"] == "photons" && all(e -> e.photons == 1e4 * 0.005, sx.emitters)
        # NOTE: a time-cut subset of one run keeps each track's saved D, without a warning
        cut = wrap(filter(e -> e.frame < s.n_frames, s.emitters), s)
        sc = @test_logs (:warn, r"output records .* deprecated") simulate(
            cfg(); starting_conditions=cut, camera=cam32)[1]
        @test sc.metadata["monomer_D"] == s.metadata["monomer_D"]
        # NOTE: the mixture warning's advice names γ, which the Vector path needs to keep a γ rate
        @test_logs (:warn, r"and γ, to keep a γ rate") match_mode=:any simulate(cfg(mix=[(1.0, 0.1)]); starting_conditions=s, camera=cam32)
        # NIT: the extract's metadata holds copies; editing it leaves the source unchanged
        x = extract_end_state(s)
        id = first(keys(s.metadata["monomer_D"]))
        D0, cl0, mix0 = s.metadata["monomer_D"][id], s.metadata["monomer_class"][id], copy(s.metadata["monomer_mobility"])
        x.metadata["monomer_D"][id] = -1.0
        x.metadata["monomer_class"][id] = 99
        push!(x.metadata["monomer_mobility"], (0.0, 9.9))
        @test s.metadata["monomer_D"][id] == D0 && s.metadata["monomer_class"][id] == cl0 && s.metadata["monomer_mobility"] == mix0
        # ... simulation_parameters included
        D1 = s.metadata["simulation_parameters"].diff_monomer
        x.metadata["simulation_parameters"].diff_monomer = 9.0
        @test s.metadata["simulation_parameters"].diff_monomer == D1
        # Claude reviewer's HOLD on c7770fc: SMLMData's cat_smld and merge_smld keys mean unknown provenance, without a
        # tie (B runs a frame longer, so its records alone make the last frame, at A's rate and with A's track ids)
        Random.seed!(61)
        sb, _ = simulate(cfg(); γ=1e4, override_count=4, camera=cam32)
        Random.seed!(62)
        sl, _ = simulate(static_params(dt=0.005, t_max=0.03, box_size=5.0, diff_monomer=0.3, monomer_mobility=[(0.5, 0.0), (0.5, 0.2)],
                                       r_react=1e-6); γ=1e4, override_count=4, camera=cam32)
        for C in (SMLMSim.SMLMData.cat_smld([sb, sl]), SMLMSim.SMLMData.merge_smld([sb, sl]))
            x = @test_logs((:warn, r"extract_end_state is deprecated"),
                           (:warn, r"provenance unknown"), extract_end_state(C))
            @test !any(k -> haskey(x.metadata, k), ("γ", "rate_source", "monomer_D", "monomer_class"))
            sx = @test_logs (:warn, r"provenance unknown") match_mode=:any simulate(cfg(dt=0.0025); starting_conditions=C, camera=cam32)[1]
            @test sx.metadata["rate_source"] == "photons" && all(e -> e.photons == 1e4 * 0.005, sx.emitters)
        end
    end

    @testset "(q) placement rule" begin
        # docs/src/diffusion/rules.md, A bound pair and the box: an anchored pair, and a mobile pair in a reflecting
        # box, at formation and while bound; random anchors near walls and corners, 2D and 3D, Float32 and Float64,
        # boxes 0.8 d to 100
        ID = SMLMSim.InteractionDiffusion
        top(T, L) = T(L) <= L ? T(L) : prevfloat(T(L))
        pos(e) = e isa DiffusingEmitter3D ? (Float64(e.x), Float64(e.y), Float64(e.z)) : (Float64(e.x), Float64(e.y))
        mk(T, p, id, st, pid) = length(p) == 3 ? DiffusingEmitter3D{T}(p[1], p[2], p[3], 100.0, 0.0, 1, 1, id, st, pid) :
                                                 DiffusingEmitter2D{T}(p[1], p[2], 100.0, 0.0, 1, 1, id, st, pid)
        mi(x, L) = x - L * round(x / L)
        unit(v) = (n = sqrt(sum(abs2, v)); n > 0 ? v ./ n : ntuple(k -> k == 1 ? 1.0 : 0.0, length(v)))
        rng = Random.Xoshiro(20260929)
        # successive reflections off lo and hi until inside (the rule's wording, not _fold's formula)
        function fold(x, lo, hi)
            hi <= lo && return lo
            while !(lo <= x <= hi)
                x = x < lo ? 2lo - x : 2hi - x
            end
            return x
        end
        @test fold(-0.05, 0.4, 0.6) ≈ 0.45 && ID._fold(-0.05, 0.4, 0.6) ≈ 0.45
        near(T, L) = (r = rand(rng); x = r < 1/3 ? 0.05L * rand(rng) : r < 2/3 ? L - 0.05L * rand(rng) : L * rand(rng);
                      clamp(T(x), zero(T), top(T, L)))
        inside(p, T, L) = all(c -> 0 <= c <= L, p)
        fails = String[]
        counts = Dict{Symbol,Int}()
        tally(k) = (counts[k] = get(counts, k, 0) + 1)
        for trial in 1:6000
            T = rand(rng, (Float32, Float64)); N = rand(rng, (2, 3)); refl = rand(rng, Bool)
            d = rand(rng, (0.05, 0.3, 0.8)); L = 0.8d * (100 / 0.8d)^rand(rng)
            rr = rand(rng, (0.5, 2.0)) * d
            tol = 4 * sqrt(N) * eps(T) * max(1.0, L)
            prm = DiffusionSMLMConfig(ndims=N, box_size=L, boundary=refl ? "reflecting" : "periodic", d_dimer=d,
                                      r_react=rr, diff_monomer=0.3, diff_dimer=0.1, diff_dimer_rot=0.5, k_off=0.0,
                                      pair_mobility=:min)
            tg = "trial $trial T=$T N=$N $(refl ? "refl" : "per") d=$d L=$(round(L, sigdigits=4))"
            a = ntuple(_ -> near(T, L), N)
            v = unit(Tuple(randn(rng, N)))
            ρ = 0.999 * rr * rand(rng)
            b = ntuple(k -> clamp(T(a[k] + ρ * v[k]), zero(T), top(T, L)), N)
            case = rand(rng, (:anchored, :both_immobile, :mobile, :bound))
            if case in (:anchored, :both_immobile)
                # the anchor keeps its position; the other is placed d from it along their axis, or keeps its own
                ida, idb = case == :both_immobile ? (1, 2) : rand(rng, Bool) ? (1, 2) : (2, 1)
                D = Dict(ida => 0.0, idb => case == :both_immobile ? 0.0 : 0.3)
                es = [mk(T, a, ida, :monomer, nothing), mk(T, b, idb, :monomer, nothing)]
                ida > idb && reverse!(es)
                out = Dict(e.track_id => e for e in ID.update_system(es, prm, 0.001; track_D=D))
                A, B = out[ida], out[idb]
                A.state == B.state == :dimer && A.partner_id == idb && B.partner_id == ida || push!(fails, "$tg: states")
                pos(A) == Float64.(a) || push!(fails, "$tg: anchor moved")
                q = pos(B)
                inside(q, T, L) || push!(fails, "$tg: outside $q")
                # the axis to the partner's minimum image under periodic boundaries
                u = unit(refl ? Float64.(b) .- Float64.(a) : mi.(Float64.(b) .- Float64.(a), L))
                # the fit is decided against the physical box [0, L]
                fits = refl ? all(k -> 0 <= a[k] + d * u[k] <= L || 0 <= a[k] - d * u[k] <= L, 1:N) :
                              all(k -> d * abs(u[k]) <= L / 2, 1:N)
                off = refl ? q .- Float64.(a) : mi.(q .- Float64.(a), L)
                if fits
                    tally(:anchored_fit)
                    abs(sqrt(sum(abs2, off)) - d) <= tol || push!(fails, "$tg: bond $(sqrt(sum(abs2, off)))")
                    all(k -> abs(abs(off[k]) - d * abs(u[k])) <= tol, 1:N) || push!(fails, "$tg: not along the axis")
                else
                    tally(:anchored_fallback)
                    q == Float64.(b) || push!(fails, "$tg: fallback moved the partner")
                    L < 2d || push!(fails, "$tg: fallback with box >= 2d")
                end
            elseif case == :mobile
                # two mobile partners form a pair; reflecting: whole inside, d apart, midpoint shifted just enough
                es = [mk(T, a, 1, :monomer, nothing), mk(T, b, 2, :monomer, nothing)]
                out = ID.update_system(es, prm, 0.001; track_D=Dict(1 => 0.3, 2 => 0.3))
                p1, p2 = pos(out[1]), pos(out[2])
                # the partner's Float64 minimum image under periodic boundaries
                img = ntuple(k -> Float64(b[k]) - L * round((Float64(b[k]) - a[k]) / L), N)
                # oriented along the exact minimum-image displacement, rounded once to Float64
                js = refl ? (0,) : (-1, 0, 1)
                vv = ntuple(k -> Float64(argmin(abs, big(b[k]) - big(a[k]) + j * big(L) for j in js)), N)
                if !refl
                    # placed once in Float64, each end wrapped and converted once
                    tally(:mobile_periodic)
                    c = (Float64.(a) .+ img) ./ 2
                    h = ID._half_bond(vv, d / 2)
                    for (p, r) in ((p1, c .- h), (p2, c .+ h))
                        inside(p, T, L) || push!(fails, "$tg: periodic formation outside the box")
                        any(x -> x < 0 || x > L, r) && tally(:mobile_periodic_wrapped)
                        want = ntuple(k -> Float64(ID._inbox(T, mod(r[k], L), L)), N)
                        p == want ||
                            push!(fails, "$tg: periodic formation is not placed once")
                    end
                    continue
                end
                inside(p1, T, L) && inside(p2, T, L) || push!(fails, "$tg: mobile outside")
                u = unit(Float64.(b) .- Float64.(a))
                if all(k -> d * abs(u[k]) <= L, 1:N)
                    tally(:mobile_fit)
                    abs(sqrt(sum(abs2, p2 .- p1)) - d) <= tol || push!(fails, "$tg: mobile bond")
                    mid = (Float64.(a) .+ Float64.(b)) ./ 2
                    all(k -> abs((p1[k] + p2[k]) / 2 - clamp(mid[k], d / 2 * abs(u[k]), L - d / 2 * abs(u[k]))) <= tol, 1:N) ||
                        push!(fails, "$tg: mobile midpoint")
                else
                    tally(:mobile_fallback)
                    L < d || push!(fails, "$tg: mobile fallback with box >= d")
                end
            else
                # a bound mobile pair near a wall moves as a rigid body in a reflecting box
                refl || continue
                c = ntuple(_ -> near(T, L), N)
                w = unit(Tuple(randn(rng, N)))
                q1 = ntuple(k -> T(c[k] - d / 2 * w[k]), N); q2 = ntuple(k -> T(c[k] + d / 2 * w[k]), N)
                (inside(q1, T, L) && inside(q2, T, L)) || continue
                es = [mk(T, q1, 1, :dimer, 2), mk(T, q2, 2, :dimer, 1)]
                pb = DiffusionSMLMConfig(ndims=N, box_size=L, boundary="reflecting", d_dimer=d, r_react=rr, diff_monomer=0.3,
                                         diff_dimer=0.5 * L^2, diff_dimer_rot=0.5, k_off=0.0)
                Random.seed!(trial)
                out = ID.update_system(es, pb, 0.001; track_D=Dict(1 => 0.3, 2 => 0.3))
                p1, p2 = pos(out[1]), pos(out[2])
                inside(p1, T, L) && inside(p2, T, L) || push!(fails, "$tg: bound outside")
                # the proposed step, before the box rule: update_system draws the dissociation rand() first,
                # then the bound step's translation and rotation, and rounds to the coordinate type
                Random.seed!(trial); rand()
                c0, h0 = ID._bound_step(pos(es[1]), pos(es[2]), pb.diff_dimer, pb.diff_dimer_rot, d, 0.001,
                                        ID._dispv(pos(es[1]), pos(es[2]), nothing))
                # docs/src/diffusion/rules.md, Every fit: decided on the Float64 ends, then each coordinate
                # is converted once, clamped into the box
                q1, q2 = c0 .- h0, c0 .+ h0
                u = unit(h0)
                placed(q) = map(x -> Float64(clamp(T(x), zero(T), top(T, L))), q)
                if inside(q1, Float64, L) && inside(q2, Float64, L)
                    tally(:bound_inside)
                    (p1, p2) == (placed(q1), placed(q2)) || push!(fails, "$tg: bound pair inside moved")
                elseif all(k -> d * abs(u[k]) <= L, 1:N)
                    tally(:bound_fit)
                    # the center reflects off [h, L - h] per axis, once per crossing, until inside; orientation kept
                    c = ntuple(k -> fold(c0[k], d / 2 * abs(u[k]), L - d / 2 * abs(u[k])), N)
                    btol = tol + 4 * sqrt(N) * eps(T) * d
                    all(k -> abs(p1[k] - (c[k] - d / 2 * u[k])) <= btol && abs(p2[k] - (c[k] + d / 2 * u[k])) <= btol, 1:N) ||
                        push!(fails, "$tg: bound center or orientation")
                    abs(sqrt(sum(abs2, p2 .- p1)) - d) <= btol || push!(fails, "$tg: bound bond $(sqrt(sum(abs2, p2 .- p1)))")
                else
                    tally(:bound_fallback)
                end
            end
        end
        @test isempty(fails)
        isempty(fails) || foreach(println, first(fails, 20))
        @test all(k -> get(counts, k, 0) > 20, (:anchored_fit, :anchored_fallback, :mobile_fit, :mobile_periodic,
                                                 :mobile_periodic_wrapped, :bound_fit, :bound_inside))
        # observed 17 mobile fallbacks and no bound fallback in 6000 trials (5a tests the
        # fallback directly)
        @test get(counts, :mobile_fallback, 0) > 0

        # _move_pair in a reflecting box narrower than d_dimer: each end reflects on its own
        # (not clamped)
        for N in (2, 3), T in (Float32, Float64)
            L, d = 0.02, 0.03
            prm = DiffusionSMLMConfig(ndims=N, box_size=L, boundary="reflecting", d_dimer=d,
                                      r_react=0.005,
                                      diff_monomer=0.3, k_off=0.0)
            c = ntuple(_ -> 0.01, N)
            h = ntuple(k -> k == 1 ? 0.015 : 0.0, N)
            e1, e2 = mk(T, ntuple(_ -> 0.01, N), 1, :dimer, 2),
                mk(T, ntuple(_ -> 0.01, N), 2, :dimer, 1)
            o1, o2 = ID._move_pair(e1, e2, c, h, d, prm)
            w1 = ntuple(k -> k == 1 ? -(0.01 - 0.015) : 0.01, N)
            w2 = ntuple(k -> k == 1 ? 2 * 0.02 - (0.01 + 0.015) : 0.01, N)
            @test ID._coords(o1) == map(x -> ID._inbox(T, x, L), w1)
            @test ID._coords(o2) == map(x -> ID._inbox(T, x, L), w2)
        end

        # the reviewer's corner and Codex's box narrower than 2 d_dimer
        for (a, b) in (((0.01, 0.01), (0.005, 0.005)), ((0.01, 0.01, 0.01), (0.005, 0.005, 0.005)))
            prm = DiffusionSMLMConfig(ndims=length(a), box_size=2.0, boundary="reflecting", d_dimer=0.04, r_react=0.01,
                                      diff_monomer=0.3, k_off=0.0, pair_mobility=:min)
            out = ID.update_system([mk(Float64, a, 1, :monomer, nothing), mk(Float64, b, 2, :monomer, nothing)], prm, 0.001;
                                   track_D=Dict(1 => 0.0, 2 => 0.3))
            @test pos(out[1]) == a && isapprox(sqrt(sum(abs2, pos(out[2]) .- a)), 0.04; rtol=1e-12)
            @test all(c -> 0 <= c <= 2.0, pos(out[2]))
        end
        prm = DiffusionSMLMConfig(box_size=1.0, boundary="reflecting", d_dimer=0.8, r_react=0.05, diff_monomer=0.3,
                                  k_off=0.0, pair_mobility=:min)
        out = ID.update_system([mk(Float64, (0.4, 0.1), 1, :monomer, nothing), mk(Float64, (0.39, 0.1), 2, :monomer, nothing)],
                               prm, 0.001; track_D=Dict(1 => 0.0, 2 => 0.3))
        @test pos(out[1]) == (0.4, 0.1) && pos(out[2]) == (0.39, 0.1) && out[2].state == :dimer

        # reviews of c7770fc. Codex B1: the fit is decided against [0, box], not the Float32 top of the box
        for N in (2, 3), Ds in ((0.0, 0.3), (0.0, 0.0))
            prm = DiffusionSMLMConfig(ndims=N, box_size=0.1, boundary="reflecting", d_dimer=0.05, r_react=0.02,
                                      diff_monomer=0.3, k_off=0.0, pair_mobility=:min)
            a = ntuple(k -> k == 1 ? prevfloat(0.05f0) : 0.05f0, N); b = ntuple(k -> k == 1 ? 0.04f0 : 0.05f0, N)
            out = ID.update_system([mk(Float32, a, 1, :monomer, nothing), mk(Float32, b, 2, :monomer, nothing)], prm, 0.001;
                                   track_D=Dict(1 => Ds[1], 2 => Ds[2]))
            @test pos(out[1]) == Float64.(a) && all(c -> 0 <= c <= 0.1, pos(out[2]))
            @test isapprox(sqrt(sum(abs2, pos(out[2]) .- Float64.(a))), 0.05; atol=1e-6)
        end
        # Codex B2: the bound center folds as often as it crosses: proposed ends (0.45, 1.25) in a unit box give (0.05, 0.85)
        prm = DiffusionSMLMConfig(box_size=1.0, boundary="reflecting", d_dimer=0.8, r_react=0.05, diff_monomer=0.3, k_off=0.0)
        q1, q2 = ID._move_pair(mk(Float64, (0.45, 0.5), 1, :dimer, 2), mk(Float64, (1.25, 0.5), 2, :dimer, 1),
                               (0.85, 0.5), (0.4, 0.0), 0.8, prm)
        @test all(isapprox.(pos(q1), (0.05, 0.5); atol=1e-12)) && all(isapprox.(pos(q2), (0.85, 0.5); atol=1e-12))
        # Claude: a bound pair straddling the periodic boundary moves by one step, not to the middle of the box
        prm = DiffusionSMLMConfig(box_size=10.0, boundary="periodic", d_dimer=0.05, r_react=0.01, diff_monomer=0.3,
                                  diff_dimer=0.01, diff_dimer_rot=0.5, k_off=0.0)
        es = [mk(Float64, (9.99, 5.0), 1, :dimer, 2), mk(Float64, (0.04, 5.0), 2, :dimer, 1)]
        out = Dict(e.track_id => e for e in ID.update_system(es, prm, 0.001))
        for e in es
            @test all(abs.(mi.(pos(out[e.track_id]) .- pos(e), 10.0)) .< 0.1) && all(c -> 0 <= c <= 10.0, pos(out[e.track_id]))
        end
        @test isapprox(sqrt(sum(abs2, mi.(pos(out[2]) .- pos(out[1]), 10.0))), 0.05; atol=1e-12)
        # Claude: apply_boundary ends inside the box in Float32 (Float32(0.1) lies above 0.1)
        for bnd in ("reflecting", "periodic"), p in ((0.1f0, 0.05f0), (0.1f0, 0.05f0, 0.1f0))
            @test all(c -> 0 <= c <= 0.1, pos(ID.apply_boundary(mk(Float32, p, 1, :monomer, nothing), 0.1, bnd)))
        end
        # item 9: under :fixed, one warning per run when a bound pair has an immobile member, pointing to :min
        cfgw(pm) = DiffusionSMLMConfig(density=50.0, box_size=1.0, diff_monomer=0.3, monomer_mobility=[(1.0, 0.0)],
                                       diff_dimer=0.1, r_react=0.2, d_dimer=0.05, k_off=0.0, dt=0.001, t_max=0.02,
                                       camera_framerate=100.0, camera_exposure=0.01, pair_mobility=pm)
        function nwarn(pm)
            Random.seed!(63)
            logs, s = Test.collect_test_logs(() -> simulate(cfgw(pm); γ=1e3)[1])
            return count(l -> occursin("use pair_mobility = :min", string(l.message)), logs), s
        end
        n, s = nwarn(:fixed)
        @test n == 1 && any(e -> e.state == :dimer, s.emitters)
        @test nwarn(:min)[1] == 0
        # the warning does not depend on what the camera records (two D = 0 monomers bind and move
        # after the only recorded step), and formation alone warns when it moves an immobile member (no diff_dimer
        # or diff_dimer_rot)
        two = [DiffusingEmitter2D{Float64}(0.4, 0.5, 1.0, 0.0, 1, 1, 1, :monomer, nothing),
               DiffusingEmitter2D{Float64}(0.41, 0.5, 1.0, 0.0, 1, 1, 2, :monomer, nothing)]
        for (Dd, Dr, exposure) in ((0.1, 0.5, 0.001), (0.0, 0.0, 0.01))
            c = DiffusionSMLMConfig(box_size=1.0, diff_monomer=0.0, r_react=0.1, d_dimer=0.05, diff_dimer=Dd,
                                    diff_dimer_rot=Dr, k_off=0.0, dt=0.001, t_max=0.01, camera_framerate=100.0,
                                    camera_exposure=exposure)
            Random.seed!(63)
            logs, s = Test.collect_test_logs(() -> simulate(c; starting_conditions=two, γ=1e3)[1])
            @test count(l -> occursin("use pair_mobility = :min", string(l.message)), logs) == 1
        end
        # the bound step alone warns: a pair bound from the start (k_off = 0, so no formation) with one immobile member
        bound = [DiffusingEmitter2D{Float64}(0.5, 0.5, 1.0, 0.0, 1, 1, 1, :dimer, 2),
                 DiffusingEmitter2D{Float64}(0.55, 0.5, 1.0, 0.0, 1, 1, 2, :dimer, 1)]
        cb = DiffusionSMLMConfig(box_size=1.0, diff_monomer=0.3, r_react=0.1, d_dimer=0.05, diff_dimer=0.1,
                                 diff_dimer_rot=0.5, k_off=0.0, dt=0.001, t_max=0.01, camera_framerate=100.0,
                                 camera_exposure=0.01)
        Random.seed!(63)
        logs, s = Test.collect_test_logs(() -> simulate(cb; γ=1e3, starting_conditions=BasicSMLD(bound, cam32, 1, 1,
                                                  Dict{String,Any}("monomer_D" => Dict(1 => 0.0))))[1])
        @test count(l -> occursin("use pair_mobility = :min", string(l.message)), logs) == 1
        @test s.metadata["monomer_D"] == Dict(1 => 0.0) && all(e -> e.state == :dimer, s.emitters)
        # update_system keeps its docstring (with moved_immobile), on the Internals page
        @test occursin("moved_immobile::", string(@doc ID.update_system))
    end
end

# A records type of another package that continues through its own extract_end_state
# method, as through 0.7.3
struct WrappedDiffusionRun <: SMLMSim.SMLD
    inner::BasicSMLD
end
SMLMSim.extract_end_state(w::WrappedDiffusionRun) = SMLMSim.extract_end_state(w.inner)

@testset "Diffusion continuation from the end state" begin
    cfg(n_frames; kw...) = DiffusionSMLMConfig(; density=2.0, box_size=3.0,
        diff_monomer=0.2, diff_dimer=0.1, k_off=2.0, r_react=0.03, d_dimer=0.05, dt=0.002,
        camera_framerate=50.0, camera_exposure=0.01, t_max=n_frames / 50.0, kw...)
    pos3(e) = (e.x, e.y, e isa DiffusingEmitter3D ? e.z : nothing)
    # every field of a record but its timestamp, with its frame shifted by `offset`
    rec(e; offset=0) = (pos3(e)..., e.photons, e.frame + offset, e.dataset, e.track_id,
                        e.state, e.partner_id)
    phys(e) = (pos3(e)..., e.photons, e.track_id, e.state, e.partner_id)
    restamp = SMLMSim.InteractionDiffusion.restamp

    # A run of 2n frames equals, record for record, n frames continued for n more from
    # info.end_state with the same random stream
    @testset "split run: $name" for (name, kw) in (
        ("periodic 2D, γ", (; γ=5e4)),
        ("periodic 2D, default photons", (;)),
        ("reflecting 2D, γ", (; γ=5e4, boundary="reflecting")),
        ("periodic 3D, γ", (; γ=5e4, ndims=3, density=5.0, r_react=0.06)),
        ("reflecting 3D, γ", (; γ=5e4, ndims=3, density=5.0, boundary="reflecting",
                              r_react=0.06)),
        ("mixture, :fixed, γ", (; γ=5e4, monomer_mobility=[(0.6, 0.0), (0.4, 0.3)])),
        ("mixture, :min, γ", (; γ=5e4, monomer_mobility=[(0.6, 0.0), (0.4, 0.3)],
                              pair_mobility=:min)),
    )
        γkw = haskey(kw, :γ) ? (; γ=kw.γ) : (;)
        ckw = Base.structdiff(kw, NamedTuple{(:γ,)})
        n = 6
        Random.seed!(1234)
        whole, winfo = simulate(cfg(2n; ckw...); γkw...)
        r_whole = rand()
        Random.seed!(1234)
        first_half, info1 = simulate(cfg(n; ckw...); γkw...)
        st = info1.end_state
        # a pair is bound where the run is split, so partners and bound motion cross it
        @test any(e -> e.state == :dimer, st.emitters)
        # γ is not passed again: each molecule keeps the rate the state carries
        second, info2 = simulate(cfg(n; ckw...); starting_conditions=st)
        r_split = rand()
        @test [rec(e) for e in whole.emitters if e.frame <= n] ==
              [rec(e) for e in first_half.emitters]
        # frame f, time t of the continuation: frame n + f, time t_end + t of the whole run
        t_end = first(st.emitters).timestamp
        @test all(e -> e.frame == n && e.timestamp == t_end, st.emitters) && t_end ≈ n / 50
        later = [e for e in whole.emitters if e.frame > n]
        @test [rec(e) for e in later] == [rec(e; offset=n) for e in second.emitters]
        @test all(isapprox.([e.timestamp for e in later],
                            [e.timestamp + t_end for e in second.emitters]; atol=1e-12))
        # the same end, and the same random stream after it
        @test map(phys, info2.end_state.emitters) == map(phys, winfo.end_state.emitters)
        @test r_split == r_whole
        # each molecule keeps its own diffusion coefficient and class across the split
        @test info2.end_state.monomer_D == winfo.end_state.monomer_D
        @test info2.end_state.monomer_class == winfo.end_state.monomer_class
    end

    @testset "the state" begin
        # two populations share one D, so a class cannot be recovered from the D
        mix = [(0.3, 0.1), (0.3, 0.3), (0.4, 0.3)]
        Random.seed!(3)
        smld, info = simulate(cfg(5; monomer_mobility=mix); γ=5e4)
        st = info.end_state
        @test st isa DiffusionState{DiffusingEmitter2D{Float64}}
        # one emitter for every molecule of the run
        @test sort([e.track_id for e in st.emitters]) ==
              sort(unique(e.track_id for e in smld.emitters))
        @test st.dt == 0.002 && st.monomer_D == smld.metadata["monomer_D"]
        @test st.monomer_class == smld.metadata["monomer_class"]
        @test 3 in values(st.monomer_class)
        # partners point at each other
        by_id = Dict(e.track_id => e for e in st.emitters)
        @test all(e -> e.state != :dimer || by_id[e.partner_id].partner_id == e.track_id,
                  st.emitters)
        # the classes cross a continuation, the two that share a D included
        Random.seed!(7)
        _, info2 = simulate(cfg(5; monomer_mobility=mix); starting_conditions=st)
        @test info2.end_state.monomer_class == st.monomer_class
        # fresh copies: editing the records, their metadata or a later state leaves it alone
        st0 = deepcopy(st)
        push!(smld.emitters, smld.emitters[1])
        empty!(smld.metadata["final_state"])
        smld.metadata["monomer_D"][first(keys(st.monomer_D))] = -1.0
        smld.metadata["monomer_class"][first(keys(st.monomer_class))] = 99
        empty!(info2.end_state.emitters)
        empty!(info2.end_state.monomer_class)
        @test st == st0 && hash(st) == hash(st0)
        # a continuation leaves its state unchanged; two from one state and one seed agree
        Random.seed!(8)
        a, _ = simulate(cfg(5; monomer_mobility=mix); starting_conditions=st)
        Random.seed!(8)
        b, _ = simulate(cfg(5; monomer_mobility=mix); starting_conditions=st)
        @test st == st0 && [rec(e) for e in a.emitters] == [rec(e) for e in b.emitters]
        # a static run has no end state
        _, sinfo = simulate(StaticSMLMConfig(nframes=5))
        @test sinfo.end_state === nothing
    end

    @testset "a state is checked" begin
        em(id; x=1.0) = DiffusingEmitter2D{Float64}(x, 1.0, 100.0, 0.0, 1, 1, id, :monomer,
                                                    nothing)
        D0, C0 = Dict{Int,Float64}(), Dict{Int,Int}()
        @test DiffusionState([em(1), em(2)], D0, C0, 0.01) isa DiffusionState
        @testset "dt = $dt" for dt in (0.0, -0.01, NaN, Inf)
            @test_throws ArgumentError DiffusionState([em(1)], D0, C0, dt)
        end
        @test_throws ArgumentError DiffusionState([em(1), em(1)], D0, C0, 0.01)
        @test_throws ArgumentError DiffusionState([em(1)], Dict(1 => -0.1), C0, 0.01)
        @test_throws ArgumentError DiffusionState([em(1)], D0, Dict(1 => 1), 0.01)
        # again where a run starts, after an edit to a built state
        st = DiffusionState([em(1), em(2)], D0, C0, 0.002)
        push!(st.emitters, em(2))
        @test_throws ArgumentError simulate(cfg(2); starting_conditions=st)
        # the state must fit the config: its dimension and its box
        fits = DiffusionState([em(1), em(2; x=2.9)], D0, C0, 0.002)
        @test_throws ArgumentError simulate(cfg(2; ndims=3); starting_conditions=fits)
        @test_throws ArgumentError simulate(cfg(2; box_size=2.0); starting_conditions=fits)
        # an SMLD start needs the records of a diffusion run
        static_smld, _ = simulate(StaticSMLMConfig(nframes=2))
        @test_throws ArgumentError simulate(cfg(2); starting_conditions=static_smld)
        # the positional SimInfo of 0.7.3
        old_info = SimInfo(0.0, :cpu, -1, nothing, nothing, nothing, 0, 0, 0, 0)
        @test old_info.end_state === nothing
    end

    @testset "an empty run continues as an empty run" begin
        s0, i0 = simulate(cfg(3); override_count=0)
        @test isempty(s0.emitters) && isempty(i0.end_state.emitters)
        s1, i1 = simulate(cfg(3); starting_conditions=i0.end_state)
        @test isempty(s1.emitters) && i1.n_frames == 3 && isempty(i1.end_state.emitters)
    end

    @testset "the D of each molecule" begin
        mix = [(0.5, 0.1), (0.5, 0.3)]
        Random.seed!(9)
        _, info = simulate(cfg(3; monomer_mobility=mix); γ=5e4)
        # under another mixture each molecule keeps its D and class, with a warning
        _, i2 = @test_logs (:warn, r"no longer has its population") match_mode=:any simulate(
            cfg(3; monomer_mobility=[(1.0, 0.2)]); starting_conditions=info.end_state)
        @test i2.end_state.monomer_D == info.end_state.monomer_D
        @test i2.end_state.monomer_class == info.end_state.monomer_class
        # a run without a mixture saves no D; a continuation gives its molecules the new D
        Random.seed!(10)
        _, i3 = simulate(cfg(3); γ=5e4)
        @test isempty(i3.end_state.monomer_D)
        _, i4 = simulate(cfg(3; monomer_mobility=[(1.0, 0.3)]);
                         starting_conditions=i3.end_state)
        @test length(i4.end_state.monomer_D) == length(i3.end_state.emitters) &&
              all(==(0.3), values(i4.end_state.monomer_D))
    end

    @testset "a continuation at another dt keeps each molecule's rate" begin
        Random.seed!(4)
        _, info = simulate(cfg(5); γ=5e4)
        p_src = Dict(e.track_id => e.photons for e in info.end_state.emitters)
        half, _ = simulate(cfg(5; dt=0.001); starting_conditions=info.end_state)
        @test all(e -> e.photons == p_src[e.track_id] / 2, half.emitters)
        @test all(e -> e.photons == 5e4 * 0.001, half.emitters)
        # an explicit γ restamps every molecule to γ·dt
        given, _ = simulate(cfg(5; dt=0.001); starting_conditions=info.end_state, γ=1e4)
        @test all(e -> e.photons == 1e4 * 0.001, given.emitters)
        # molecules of different brightness, one dark, at a step ratio of 1/3, in Float64
        # and Float32
        es = [restamp(e; photons=7.3 * (i - 1))
              for (i, e) in enumerate(info.end_state.emitters)]
        p = Dict(e.track_id => e.photons for e in es)
        none_D, none_class = Dict{Int,Float64}(), Dict{Int,Int}()
        st3 = DiffusionState(es, none_D, none_class, 0.003)
        third, _ = simulate(cfg(5; dt=0.001); starting_conditions=st3)
        @test all(e -> e.photons == p[e.track_id] * (0.001 / 0.003), third.emitters)
        @test any(e -> e.photons == 0, third.emitters)
        es32 = [DiffusingEmitter2D{Float32}(Float32(e.x), Float32(e.y), Float32(e.photons),
                                            e.timestamp, e.frame, e.dataset, e.track_id,
                                            e.state, e.partner_id)
                for e in es]
        st32 = DiffusionState(es32, none_D, none_class, 0.003)
        third32, _ = simulate(cfg(5; dt=0.001); starting_conditions=st32)
        @test eltype(third32.emitters) == DiffusingEmitter2D{Float32}
        @test all(e -> e.photons == Float32(Float32(p[e.track_id]) * (0.001 / 0.003)),
                  third32.emitters)
    end

    @testset "continuing from the records is deprecated" begin
        Random.seed!(5)
        smld, info = simulate(cfg(5); γ=5e4)
        # the new start warns nothing
        @test_logs (:warn, r"too long for r_react") simulate(cfg(5); starting_conditions=info.end_state)
        Random.seed!(6)
        old, _ = @test_logs (:warn, r"output records .* is deprecated") match_mode=:any (
            simulate(cfg(5); starting_conditions=smld, γ=5e4))
        Random.seed!(6)
        new, _ = simulate(cfg(5); starting_conditions=info.end_state, γ=5e4)
        # an unedited SMLD still continues exactly as the state does
        @test [rec(e) for e in old.emitters] == [rec(e) for e in new.emitters]
        # each deprecated path warns once per session: one logger that keeps maxlog
        logs, _ = Test.collect_test_logs(respect_maxlog=true) do
            for _ in 1:3
                simulate(cfg(5); starting_conditions=smld)
                extract_end_state(smld)
            end
        end
        said(text) = count(l -> occursin(text, string(l.message)), logs)
        @test said("output records") == 1
        @test said("extract_end_state is deprecated") == 1
        @test_logs (:warn, r"info.end_state") match_mode=:any extract_final_state(smld)
    end

    @testset "another records type continues through its own end-state method" begin
        Random.seed!(7)
        smld, info = simulate(cfg(3); γ=5e4)
        Random.seed!(8)
        a, _ = @test_logs (:warn, r"output records .* is deprecated") match_mode=:any (
            simulate(cfg(3); starting_conditions=WrappedDiffusionRun(smld)))
        Random.seed!(8)
        b, _ = simulate(cfg(3); starting_conditions=info.end_state)
        @test !isempty(a.emitters)
        @test [rec(e) for e in a.emitters] == [rec(e) for e in b.emitters]
    end
end
