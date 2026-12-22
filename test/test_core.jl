using SMLMSim, Test, Distributions, LinearAlgebra, Statistics, MicroscopePSFs, Random

@testset "Core - Labeling" begin
    # Test FixedLabeling
    @testset "FixedLabeling" begin
        # Default: 1 fluorophore per site, 100% efficiency
        label = FixedLabeling()
        @test label.n == 1
        @test label.efficiency == 1.0

        # Custom n
        label2 = FixedLabeling(3)
        @test label2.n == 3
        @test label2.efficiency == 1.0

        # Custom n and efficiency
        label3 = FixedLabeling(2; efficiency=0.5)
        @test label3.n == 2
        @test label3.efficiency == 0.5

        # n_fluorophores with 100% efficiency should always return n
        label_fixed = FixedLabeling(3; efficiency=1.0)
        counts = [n_fluorophores(label_fixed) for _ in 1:100]
        @test all(c -> c == 3, counts)

        # n_fluorophores with 0% efficiency should always return 0
        label_zero = FixedLabeling(3; efficiency=0.0)
        counts_zero = [n_fluorophores(label_zero) for _ in 1:100]
        @test all(c -> c == 0, counts_zero)

        # Input validation
        @test_throws ArgumentError FixedLabeling(-1)
        @test_throws ArgumentError FixedLabeling(1; efficiency=1.5)
        @test_throws ArgumentError FixedLabeling(1; efficiency=-0.1)
    end

    # Test PoissonLabeling
    @testset "PoissonLabeling" begin
        # Default
        label = PoissonLabeling()
        @test label.mean == 1.0
        @test label.efficiency == 1.0

        # Custom mean
        label2 = PoissonLabeling(2.5)
        @test label2.mean == 2.5
        @test label2.efficiency == 1.0

        # Custom mean and efficiency
        label3 = PoissonLabeling(1.5; efficiency=0.8)
        @test label3.mean == 1.5
        @test label3.efficiency == 0.8

        # n_fluorophores should produce Poisson-distributed counts
        label_poisson = PoissonLabeling(5.0; efficiency=1.0)
        counts = [n_fluorophores(label_poisson) for _ in 1:1000]
        @test mean(counts) ≈ 5.0 atol=0.5  # Should be close to mean
        @test var(counts) ≈ 5.0 atol=1.0   # Poisson: variance ≈ mean

        # Input validation
        @test_throws ArgumentError PoissonLabeling(-1.0)
        @test_throws ArgumentError PoissonLabeling(1.0; efficiency=1.5)
    end

    # Test BinomialLabeling
    @testset "BinomialLabeling" begin
        # Default
        label = BinomialLabeling()
        @test label.n == 1
        @test label.p == 1.0
        @test label.efficiency == 1.0

        # Custom n and p
        label2 = BinomialLabeling(4, 0.8)
        @test label2.n == 4
        @test label2.p == 0.8
        @test label2.efficiency == 1.0

        # n_fluorophores should produce binomial-distributed counts
        label_binom = BinomialLabeling(10, 0.5; efficiency=1.0)
        counts = [n_fluorophores(label_binom) for _ in 1:1000]
        @test mean(counts) ≈ 5.0 atol=0.5  # n*p = 10*0.5 = 5
        @test all(c -> 0 <= c <= 10, counts)  # Always between 0 and n

        # Input validation
        @test_throws ArgumentError BinomialLabeling(-1, 0.5)
        @test_throws ArgumentError BinomialLabeling(5, 1.5)
        @test_throws ArgumentError BinomialLabeling(5, -0.1)
    end

    # Test apply_labeling
    @testset "apply_labeling" begin
        # 2D coordinates
        x = [1.0, 2.0, 3.0]
        y = [4.0, 5.0, 6.0]

        # FixedLabeling with n=1 should preserve coordinate count
        label_1 = FixedLabeling(1; efficiency=1.0)
        new_x, new_y = apply_labeling((x, y), label_1)
        @test length(new_x) == 3
        @test length(new_y) == 3

        # FixedLabeling with n=2 should double coordinates
        label_2 = FixedLabeling(2; efficiency=1.0)
        new_x, new_y = apply_labeling((x, y), label_2)
        @test length(new_x) == 6
        @test length(new_y) == 6
        # Each original coordinate should appear twice
        @test count(==(1.0), new_x) == 2
        @test count(==(2.0), new_x) == 2
        @test count(==(3.0), new_x) == 2

        # FixedLabeling with efficiency=0 should produce empty arrays
        label_0 = FixedLabeling(1; efficiency=0.0)
        new_x, new_y = apply_labeling((x, y), label_0)
        @test length(new_x) == 0
        @test length(new_y) == 0

        # 3D coordinates
        z = [7.0, 8.0, 9.0]
        label_3d = FixedLabeling(2; efficiency=1.0)
        new_x, new_y, new_z = apply_labeling((x, y, z), label_3d)
        @test length(new_x) == 6
        @test length(new_y) == 6
        @test length(new_z) == 6

        # PoissonLabeling should produce variable counts
        label_pois = PoissonLabeling(2.0; efficiency=1.0)
        # Run multiple times to check variability
        lengths = [length(apply_labeling((x, y), label_pois)[1]) for _ in 1:100]
        @test !all(==(lengths[1]), lengths)  # Should have some variability
        @test mean(lengths) ≈ 6.0 atol=1.5   # 3 sites * 2.0 mean = 6
    end
end

@testset "Core - CTMC" begin
    # Test CTMC state transitions
    # Rate matrix: state 1 -> state 2 at rate 2.0, state 2 -> state 1 at rate 1.0
    q = [-2.0 2.0; 1.0 -1.0]  # Proper rate matrix (diagonals are negative, rows sum to zero)
    simulation_time = 10.0
    initial_state = 1
    
    ctmc = CTMC(q, simulation_time, initial_state)
    
    # Test initial state
    @test get_state(ctmc, 0.0) == initial_state
    
    # Create a CTMC with known transitions for deterministic testing
    custom_times = [0.0, 1.0, 3.0, 6.0]
    custom_states = [1, 2, 1, 2]
    custom_ctmc = CTMC(simulation_time, custom_times, custom_states)
    
    # Test states at various time points
    @test get_state(custom_ctmc, 0.5) == 1  # Between 0 and 1, should be state 1
    @test get_state(custom_ctmc, 1.0) == 2  # At transition point, should be state 2
    @test get_state(custom_ctmc, 2.0) == 2  # Between 1 and 3, should be state 2
    @test get_state(custom_ctmc, 5.0) == 1  # Between 3 and 6, should be state 1
    @test get_state(custom_ctmc, 9.0) == 2  # After last transition, should be state 2
    
    # Test get_next function
    next_state, next_time = get_next(custom_ctmc, 0.5)
    @test next_state == 2
    @test next_time == 1.0
    
    next_state, next_time = get_next(custom_ctmc, 4.0)
    @test next_state == 2
    @test next_time == 6.0
end

@testset "Core - Molecules" begin
    # Test GenericFluor creation and properties with current constructor
    # Keywords are: photons, k_off, k_on
    fluor = GenericFluor(
        photons = 1000.0,
        k_off = 0.2,
        k_on = 0.1
    )
    
    @test fluor.γ == 1000.0
    @test size(fluor.q) == (2, 2)
    @test fluor.q[1, 2] == 0.2  # k_off
    @test fluor.q[2, 1] == 0.1  # k_on
    
    # Test fluorophore properties directly
    @test isa(fluor.q, Matrix)
    @test size(fluor.q) == (2, 2)  # 2x2 matrix for a simple fluorophore
end

@testset "Core - Patterns" begin
    # Test 2D pattern types
    @testset "2D Patterns" begin
        # Test Nmer2D
        pattern2d = Nmer2D(n=3, d=0.2)  # d is the diameter of the pattern
        
        # Verify we have 3 positions
        @test pattern2d.n == 3
        @test length(pattern2d.x) == 3
        @test length(pattern2d.y) == 3
        
        # Test that all points are at approximately the same distance from the origin
        distances = sqrt.(pattern2d.x.^2 .+ pattern2d.y.^2)
        @test all(isapprox.(distances, 0.1, atol=1e-10))  # d/2 = 0.1
        
        # Test Line2D
        line2d = Line2D(λ=10.0, endpoints=[(-0.25, 0.0), (0.25, 0.0)])
        @test length(line2d.x) == line2d.n
        @test length(line2d.y) == line2d.n
        @test line2d.λ == 10.0  # Linear density
        
        # Test that points are within the line endpoints
        @test all(x -> -0.25 <= x <= 0.25, line2d.x)
        @test all(isapprox.(line2d.y, 0.0, atol=1e-10))
        
        # Test pattern rotation
        rotated_pattern = Nmer2D(n=3, d=0.2)
        original_x = copy(rotated_pattern.x)
        original_y = copy(rotated_pattern.y)
        
        # Rotate 90 degrees - explicitly qualify the rotate! function
        SMLMSim.rotate!(rotated_pattern, π/2)
        
        # Check that coordinates have changed
        @test !all(isapprox.(rotated_pattern.x, original_x, atol=1e-10))
        @test !all(isapprox.(rotated_pattern.y, original_y, atol=1e-10))
        
        # Check that the distance from origin is preserved (rotation should preserve distances)
        original_distances = sqrt.(original_x.^2 .+ original_y.^2)
        rotated_distances = sqrt.(rotated_pattern.x.^2 .+ rotated_pattern.y.^2)
        @test all(isapprox.(original_distances, rotated_distances, atol=1e-10))
    end
    
    # Test 3D pattern types
    @testset "3D Patterns" begin
        # Test Nmer3D
        pattern3d = Nmer3D(n=4, d=0.3)  # d is the diameter of the pattern
        
        # Verify we have 4 positions
        @test pattern3d.n == 4
        @test length(pattern3d.x) == 4
        @test length(pattern3d.y) == 4
        @test length(pattern3d.z) == 4
        
        # Test that points form a circle in xy plane (z=0)
        distances_xy = sqrt.(pattern3d.x.^2 .+ pattern3d.y.^2)
        @test all(isapprox.(distances_xy, 0.3/2, atol=1e-10))  # d/2 = 0.15
        @test all(isapprox.(pattern3d.z, 0.0, atol=1e-10))  # All z values should be 0
        
        # Test Line3D
        line3d = Line3D(λ=8.0, endpoints=[(-0.3, 0.0, -0.2), (0.3, 0.0, 0.2)])
        @test length(line3d.x) == line3d.n
        @test length(line3d.y) == line3d.n
        @test length(line3d.z) == line3d.n
        @test line3d.λ == 8.0  # Linear density
        
        # Test that points are between the endpoints
        @test all(x -> -0.3 <= x <= 0.3, line3d.x)
        @test all(isapprox.(line3d.y, 0.0, atol=1e-10))
        @test all(z -> -0.2 <= z <= 0.2, line3d.z)
        
        # Test 3D rotation with Euler angles
        rotated_3d = Nmer3D(n=4, d=0.3)
        original_x = copy(rotated_3d.x)
        original_y = copy(rotated_3d.y)
        original_z = copy(rotated_3d.z)
        
        # Rotate using Euler angles 
        SMLMSim.rotate!(rotated_3d, π/4, π/6, π/3)  # 45°, 30°, 60° rotations
        
        # Check that coordinates have changed
        @test !all(isapprox.(rotated_3d.x, original_x, atol=1e-10))
        @test !all(isapprox.(rotated_3d.y, original_y, atol=1e-10))
        @test !all(isapprox.(rotated_3d.z, 0.0, atol=1e-10))  # Z should no longer be 0
        
        # Check that the distance from origin is preserved
        original_distances = sqrt.(original_x.^2 .+ original_y.^2 .+ original_z.^2)
        rotated_distances = sqrt.(rotated_3d.x.^2 .+ rotated_3d.y.^2 .+ rotated_3d.z.^2)
        @test all(isapprox.(original_distances, rotated_distances, atol=1e-10))
    end
    
    # Test Nanoruler pattern types (collinear, uniformly-spaced marks)
    @testset "Nanoruler Patterns" begin
        # Test Nanoruler2D with GATTAquant-style 20 nm spacing
        ruler2d = Nanoruler2D(spacing=0.02)
        @test ruler2d.n == 3  # default is the 3-mark ruler
        @test ruler2d.spacing == 0.02
        @test length(ruler2d.x) == 3
        @test length(ruler2d.y) == 3

        # Marks are collinear along x (y all zero) and centered on the origin
        @test all(isapprox.(ruler2d.y, 0.0, atol=1e-12))
        @test isapprox(sum(ruler2d.x), 0.0, atol=1e-12)

        # Adjacent spacing equals `spacing`; marks at [-s, 0, +s]
        @test all(isapprox.(diff(ruler2d.x), 0.02, atol=1e-12))
        @test isapprox(ruler2d.x[1], -0.02, atol=1e-12)
        @test isapprox(ruler2d.x[end], 0.02, atol=1e-12)

        # General n is supported
        ruler2d_5 = Nanoruler2D(n=5, spacing=0.05)
        @test ruler2d_5.n == 5
        @test length(ruler2d_5.x) == 5
        @test all(isapprox.(diff(ruler2d_5.x), 0.05, atol=1e-12))

        # Rotation preserves distance from the (origin-centered) ruler center
        rotated = Nanoruler2D(n=3, spacing=0.02)
        original_x = copy(rotated.x)
        SMLMSim.rotate!(rotated, π/3)
        @test !all(isapprox.(rotated.x, original_x, atol=1e-10))  # coords changed
        @test all(isapprox.(
            sqrt.(rotated.x.^2 .+ rotated.y.^2),
            abs.(original_x),
            atol=1e-10))

        # Test Nanoruler3D (marks on x-axis, z=0 before rotation)
        ruler3d = Nanoruler3D(n=3, spacing=0.04)
        @test ruler3d.n == 3
        @test length(ruler3d.z) == 3
        @test all(isapprox.(ruler3d.y, 0.0, atol=1e-12))
        @test all(isapprox.(ruler3d.z, 0.0, atol=1e-12))
        @test all(isapprox.(diff(ruler3d.x), 0.04, atol=1e-12))

        # Distributing rulers yields a multiple of n marks
        x, y = SMLMSim.uniform2D(0.5, Nanoruler2D(spacing=0.02), 10.0, 10.0)
        @test length(x) % 3 == 0
        x3, y3, z3 = SMLMSim.uniform3D(0.5, Nanoruler3D(spacing=0.04), 10.0, 10.0, zrange=[-1.0, 1.0])
        @test length(x3) % 3 == 0
    end

    # Test pattern distribution functions
    @testset "Pattern Distribution" begin
        # Test uniform2D
        nmer = Nmer2D(n=3, d=0.2)
        x, y = SMLMSim.uniform2D(0.5, nmer, 10.0, 10.0)
        @test length(x) == length(y)
        @test length(x) % 3 == 0  # Should be multiple of 3 (pattern size)
        # Note: Coordinates may extend slightly beyond field boundaries due to pattern placement
        # rather than strict bounds testing, check they're reasonably close
        @test all(xi -> -1.0 <= xi <= 11.0, x)  # Allow modest extension beyond field
        @test all(yi -> -1.0 <= yi <= 11.0, y)  # Allow modest extension beyond field
        
        # Test uniform3D 
        nmer3d = Nmer3D(n=4, d=0.3)
        x, y, z = SMLMSim.uniform3D(0.5, nmer3d, 10.0, 10.0, zrange=[-1.0, 1.0])
        @test length(x) == length(y) == length(z)
        @test length(x) % 4 == 0  # Should be multiple of 4 (pattern size)
        # Similar relaxed bounds for 3D
        @test all(xi -> -1.0 <= xi <= 11.0, x)
        @test all(yi -> -1.0 <= yi <= 11.0, y)
        @test all(zi -> -1.5 <= zi <= 1.5, z)  # Allow modest extension beyond z range
    end
end

@testset "Core - Exports" begin
    # From Julia 1.11 on, `names(m)` also lists names that are public and not exported
    exported(m) = filter(n -> Base.isexported(m, n), names(m))
    # The whole export list of the Core module; a name added to it on purpose is added here
    @test sort(exported(SMLMSim.Core)) == sort([
        :AbstractEmissionSpectrum, :AbstractLabeling, :BinomialLabeling, :CTMC, :Core,
        :FixedLabeling, :GaussianSpectrum, :GenericFluor, :Line2D, :Line3D, :Molecule,
        :Nanoruler2D, :Nanoruler3D, :Nmer2D, :Nmer3D, :Pattern, :Pattern2D, :Pattern3D,
        :PoissonLabeling, :SMLMSimParams, :SpectralSample, :TabulatedSpectrum,
        :apply_labeling, :bin_fractions, :compute_equilibrium_distribution,
        :emission_fraction, :emission_spectrum, :get_next, :get_num_tracks, :get_state,
        :get_track, :get_tracks, :intensity_trace, :kinetic_model, :n_fluorophores,
        :rotate!, :sample_discrete, :spectral_photons, :uniform2D, :uniform3D,
    ])
    # Every exported or public name of every module is defined. A comma left after the last
    # name of an export list joins it to the next `export` line: the word `export` is then
    # exported, naming nothing, and the names after it are not exported.
    @testset "exported names of $m are defined" for m in (
        SMLMSim, SMLMSim.Core, SMLMSim.StaticSMLM, SMLMSim.InteractionDiffusion,
        SMLMSim.CameraImages,
    )
        @test filter(n -> !isdefined(m, n), names(m)) == Symbol[]
    end
    # A public name is listed up to three times: in its module's export, in SMLMSim's
    # `using .Module:` list and in SMLMSim's export. The lists agree when every name SMLMSim
    # exports from one of its modules is exported by that module, and every name a module
    # exports is exported by SMLMSim too, except the ones listed here, which are reached
    # through their module (for example `using SMLMSim.InteractionDiffusion`).
    @testset "the export lists agree" begin
        modules = (SMLMSim.Core, SMLMSim.StaticSMLM, SMLMSim.InteractionDiffusion,
                   SMLMSim.CameraImages)
        # every module defined inside SMLMSim is one of these, so a new one fails here until
        # its lists are added below
        submodules = [getfield(SMLMSim, n) for n in names(SMLMSim; all=true)
                      if isdefined(SMLMSim, n) && getfield(SMLMSim, n) isa Module &&
                         getfield(SMLMSim, n) !== SMLMSim &&
                         parentmodule(getfield(SMLMSim, n)) === SMLMSim]
        @test Set(submodules) == Set(modules)
        top = exported(SMLMSim)
        # exported by SMLMSim, defined in one of its modules, not exported by that module
        @test [n for n in top if which(SMLMSim, n) in modules &&
               !Base.isexported(which(SMLMSim, n), n)] == Symbol[]
        module_only = Dict(
            SMLMSim.Core => [:compute_equilibrium_distribution, :sample_discrete],
            SMLMSim.StaticSMLM => Symbol[],
            SMLMSim.InteractionDiffusion => [:AbstractDiffusingEmitter, :create_smld,
                                             :filter_by_state, :get_frame,
                                             :track_state_changes],
            SMLMSim.CameraImages => Symbol[],
        )
        @testset "names only $m exports" for m in modules
            @test sort(setdiff(exported(m), top, [nameof(m)])) == module_only[m]
        end
        # names a module exports but does not own (it imports them from SMLMSim or Core)
        reexported = Dict(
            SMLMSim.Core => Symbol[],
            SMLMSim.StaticSMLM => [:simulate],
            SMLMSim.InteractionDiffusion => [:simulate],
            SMLMSim.CameraImages => [:ImageInfo, :SpectralImageInfo],
        )
        @testset "names $m exports but does not own" for m in modules
            @test sort([n for n in exported(m) if n != nameof(m) && which(m, n) !== m]) ==
                  reexported[m]
        end
        # a name SMLMSim and a module both export is one binding, not two of the same name
        @testset "SMLMSim's $m names are $m's" for m in modules
            @test [n for n in exported(m) if n in top && getfield(SMLMSim, n) !== getfield(m, n)] ==
                  Symbol[]
        end
    end
    # docs/src/api.md lists every public name once, and nothing else. A name SMLMSim does not
    # export is written with its module. Constructors and Base methods have a "(" in their entry.
    @testset "the API page lists the public names" begin
        page = read(joinpath(pkgdir(SMLMSim), "docs", "src", "api.md"), String)
        entries = [strip(l) for b in eachmatch(r"```@docs\n(.*?)```"s, page)
                   for l in split(b[1], '\n') if !isempty(strip(l)) && !occursin('(', l)]
        modules = (SMLMSim.Core, SMLMSim.StaticSMLM, SMLMSim.InteractionDiffusion,
                   SMLMSim.CameraImages)
        ours(n) = which(SMLMSim, n) in (SMLMSim, modules...)
        top = exported(SMLMSim)
        expected = [string(n) for n in top if n === :SMLMSim || ours(n)]
        for m in modules
            push!(expected, string(m))
            append!(expected, ["$m.$n" for n in exported(m) if !(n in top) && n !== nameof(m)])
        end
        @test sort(entries) == sort(expected)
        # the names taken from other packages are named in the text above the entries
        @test [n for n in top if n !== :SMLMSim && !ours(n) && !occursin("`$n`", page)] == Symbol[]
        # each entry has a docstring to print
        documented(m, n) = any(d -> haskey(Base.Docs.meta(d), Base.Docs.Binding(m, n)), (SMLMSim, modules...))
        owner(e) = foldl(getfield, Symbol.(split(e, '.')[2:(end - 1)]); init=SMLMSim)
        @test [e for e in entries if !documented(owner(e), Symbol(last(split(e, '.'))))] == String[]
    end
end
