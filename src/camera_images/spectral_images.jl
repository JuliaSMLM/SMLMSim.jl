# Render emitters into an (x, y, wavelength) cube of expected photons

# One species of a sample: a data set with its recorded spectrum, or a data set paired with one
const SpectralSample = Union{SMLD,Pair{<:SMLD,<:AbstractEmissionSpectrum}}
_sample_smld(s::SMLD) = s
_sample_smld(s::Pair) = first(s)
_sample_spectrum(s::SMLD) = _spectrum_of(s, nothing)
_sample_spectrum(s::Pair) = last(s)

# The center of a bin as a Float64, computed in the edges' own numbers where those are exact
# (rationals, integers) or wider than Float64, and in Float64 for narrower floats
function _bin_center(lo::AbstractFloat, hi::AbstractFloat)
    T = promote_type(typeof(lo), typeof(hi), Float64)
    return Float64(T(lo) + (T(hi) - T(lo)) / 2)
end
_bin_center(lo::Real, hi::Real) = Float64(lo + (hi - lo) / 2)

# The PSF of each wavelength bin: the distinct PSFs, and for each bin the index of its PSF.
# Bins whose PSF is the same object (===) share one render.
_bin_psfs(psf::AbstractPSF, centers::Vector{Float64}) = (AbstractPSF[psf], ones(Int, length(centers)))
function _bin_psfs(psf, centers::Vector{Float64})
    applicable(psf, first(centers)) ||
        throw(ArgumentError("the first argument must be a PSF, or a function of wavelength (μm) that returns one; got a $(typeof(psf))"))
    psfs = AbstractPSF[]
    index = Vector{Int}(undef, length(centers))
    for (k, c) in enumerate(centers)
        p = psf(c)
        p isa AbstractPSF ||
            throw(ArgumentError("the psf function returned a $(typeof(p)) for the wavelength $c μm, not a PSF"))
        g = findfirst(q -> q === p, psfs)
        if g === nothing
            push!(psfs, p)
            g = length(psfs)
        end
        index[k] = g
    end
    return psfs, index
end

# An emitter contributes to no pixel when its support region, the square of half-width `support`
# around it, misses the pixel grid (the test MicroscopePSFs' integrate_pixels applies, with the
# same arithmetic). Only a finite `support` can be tested per emitter; with any other every
# emitter is rendered.
_in_reach(e, support::Real, edges_x, edges_y) =
    isinf(support) ||
    (e.x + support > first(edges_x) && e.x - support < last(edges_x) &&
     e.y + support > first(edges_y) && e.y - support < last(edges_y))
_in_reach(e, support, edges_x, edges_y) = true

# The records of one dataset by frame, for the frames wanted, without those out of reach of
# the pixel grid; and the photons of all the records of those frames
function _records_by_frame(emitters::Vector{E}, dataset::Int, wanted::Set{Int}, camera, support) where {E}
    by_frame = Dict{Int,Vector{E}}()
    photons = Dict{Int,Float64}()
    for e in emitters
        (e.dataset == dataset && e.frame in wanted) || continue
        photons[e.frame] = get(photons, e.frame, 0.0) + Float64(e.photons)
        _in_reach(e, support, camera.pixel_edges_x, camera.pixel_edges_y) || continue
        push!(get!(() -> E[], by_frame, e.frame), e)
    end
    return by_frame, photons
end

# cube[:, :, k, i] += w * image
function _add_scaled!(cube::Array{Float64,4}, image::AbstractMatrix, w::Float64, k::Int, i::Int)
    axes(image) == (axes(cube, 1), axes(cube, 2)) ||
        throw(DimensionMismatch("the PSF's pixel integration returned an image with axes $(axes(image)); the camera grid has $((axes(cube, 1), axes(cube, 2)))"))
    @inbounds for col in axes(image, 2), row in axes(image, 1)
        cube[row, col, k, i] += w * image[row, col]
    end
    return cube
end

# One species through one PSF in one frame: render its records, add the image to each of the
# PSF's bins with the species' share of photons there
_render_species!(cube, psf, camera, ::Nothing, fractions, bins, i; kwargs...) = cube
function _render_species!(cube::Array{Float64,4}, psf::AbstractPSF, camera, records::Vector,
                          fractions::Vector{Float64}, bins::Vector{Int}, i::Int; support, sampling, threaded)
    isempty(bins) && return cube
    image = integrate_pixels(psf, camera, records; support=support, sampling=sampling, threaded=threaded)
    for k in bins
        _add_scaled!(cube, image, fractions[k], k, i)
    end
    return cube
end

"""
    gen_spectral_images(psf, samples...; wavelength_edges, kwargs...) -> Tuple{Array{Float64,4}, SpectralImageInfo}

Render emitters into a cube of expected photons over camera pixels and wavelength bins:
`cube[y, x, bin, frame]`. Each emitter record's photons are divided over the bins by its
species' emission spectrum, and each bin is imaged through the PSF. No noise and no background
are added; apply an instrument's own optics to the cube, then `poisson_noise` or `scmos_noise`.

# Arguments
- `psf`: an `AbstractPSF` used for every bin, or a function of wavelength (μm) that returns the
  PSF of a bin; it is called once per bin with the bin's center wavelength. Bins for which it
  returns the same object (`===`) are rendered together, so a function that returns one PSF
  for a run of neighboring bins costs one render for the run.
- `samples...`: one entry per species. An entry is a data set that records its spectrum
  (`emission_spectrum(smld)`, set by the static `simulate` for a molecule with a spectrum), or
  `smld => spectrum`. A data set made by joining species (`cat_smld`, `merge_smld`) keeps only
  the first one's recorded spectrum, so it is refused unless given as a pair.

# Keyword arguments
- `wavelength_edges`: bin edges in μm, strictly increasing, not necessarily evenly spaced; bin
  `k` holds the wavelengths from `wavelength_edges[k]` up to `wavelength_edges[k+1]`
- `min_fraction::Real=1e-12`: a species adds nothing to a bin that holds less than this fraction
  of its photons. The far tails of a spectrum such as a Gaussian are tiny but not zero, and a
  PSF whose bins hold only such tails is then not rendered for that species. `0` renders every
  bin that holds any light.
- `camera::Union{Nothing,AbstractCamera}=nothing`: the pixel grid to render onto. By default
  the data sets' own, which then must be the same for all. Give a camera to render part of a
  simulated field, such as a strip of pixels: emitters of the field that lie outside the strip
  still light its edge (see `support`).
- `dataset::Int=1`: dataset number to render
- `frames=nothing`: frames to generate (default: `1:n_frames`, which then must be the same in
  every data set)
- `support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf`: PSF support region, as in
  `gen_images`. A number is the half-width in μm of the square region around each emitter over
  which its PSF is computed. An emitter outside the pixel grid still contributes the part of
  that region that lies on the grid; one whose region misses the grid contributes nothing.
- `sampling::Int=2`: supersampling factor for PSF integration
- `threaded::Bool=true`: use multithreading: over the different PSFs when there are several,
  otherwise within the pixel integration, as in `gen_images`. For the PSFs of MicroscopePSFs the
  result is the same as without. With several PSFs, the pixel integration runs for different PSF
  objects at the same time, which `gen_images` never does (no single PSF object is given to two
  renders at once). A PSF type whose evaluation or pixel integration writes to storage shared
  between calls (its own, shared by several PSF objects, or kept by the type) needs
  `threaded=false`, even if it works in `gen_images` with threads. With only two or three
  different PSFs, at most that many threads work. With several PSFs, a failure in a render
  arrives as a `CompositeException` of `TaskFailedException`s, each holding the original error
  and where it was thrown; with one PSF, as the pixel integration reports it.

# Returns
- `cube`: expected photons, dimensions `[height, width, n_bins, n_frames]`. It holds that many
  `Float64` values: with many bins, choose `frames` (and a `camera`) so that it fits in memory.
  Each bin is the image `gen_images` gives for the species' records times the species' fraction
  in the bin, summed over the species that hold at least `min_fraction` of their photons in the
  bin: exactly when that image is computed in `Float64`, and to `Float32` rounding when the
  records are `Float32` (`gen_images` rounds its image to the records' type; the cube does not).
  This is for records of one number type; a data set that mixes them is rendered, in `Float64`,
  without that comparison.
- `info`: [`SpectralImageInfo`](@ref)

# Example
```julia
# Two dyes that are on about 90% of the time
green = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0, spectrum=GaussianSpectrum(center=0.52, fwhm=0.035))
red   = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0, spectrum=GaussianSpectrum(center=0.67, fwhm=0.040))
cam = IdealCamera(64, 64, 0.1)
params = StaticSMLMConfig(nframes=10)
_, info_a = simulate(params; molecule=green, camera=cam)
_, info_b = simulate(params; molecule=red, camera=cam)
a, b = info_a.smld_model, info_b.smld_model   # the blinking emitters at their true positions

edges = range(0.48, 0.75; length=28)
cube, info = gen_spectral_images(GaussianPSF(0.13), a, b; wavelength_edges=edges)

# A PSF whose width follows wavelength in steps of 10 nm: 5 different PSFs over the 27 bins
cube, info = gen_spectral_images(a, b; wavelength_edges=edges) do λ
    GaussianPSF(round(0.21 * λ / 1.4; digits=2))
end
```
"""
function gen_spectral_images(psf, samples::SpectralSample...;
                             wavelength_edges::AbstractVector{<:Real},
                             min_fraction::Real=1e-12,
                             camera::Union{Nothing,AbstractCamera}=nothing,
                             dataset::Int=1,
                             frames=nothing,
                             support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf,
                             sampling::Int=2,
                             threaded::Bool=true)
    start_time = time_ns()

    isempty(samples) && throw(ArgumentError("give at least one data set to render, after the PSF"))
    0 <= min_fraction <= 1 ||
        throw(ArgumentError("min_fraction must be between 0 and 1, got $min_fraction"))
    smlds = map(_sample_smld, samples)
    if camera === nothing
        grid = first(smlds).camera
        for s in smlds
            (s.camera.pixel_edges_x == grid.pixel_edges_x && s.camera.pixel_edges_y == grid.pixel_edges_y) ||
                throw(ArgumentError("the data sets have different camera pixel grids; give the one to render onto with `camera`"))
        end
    else
        grid = camera
    end

    # Each species' share of its photons in each bin (this also checks the edges)
    fractions = [bin_fractions(_sample_spectrum(s), wavelength_edges) for s in samples]
    n_bins = length(wavelength_edges) - 1
    i0 = firstindex(wavelength_edges)
    centers = Float64[_bin_center(wavelength_edges[i0+k-1], wavelength_edges[i0+k]) for k in 1:n_bins]
    all(isfinite, centers) ||
        throw(ArgumentError("a wavelength bin's center is not finite as a Float64"))
    psfs, psf_index = _bin_psfs(psf, centers)

    if frames === nothing
        all(s -> s.n_frames == first(smlds).n_frames, smlds) ||
            throw(ArgumentError("the data sets have different n_frames; say which frames to render with `frames`"))
        frames = 1:first(smlds).n_frames
    end
    frame_list = collect(Int, frames)

    width = length(grid.pixel_edges_x) - 1
    height = length(grid.pixel_edges_y) - 1
    cube = zeros(Float64, height, width, n_bins, length(frame_list))
    n_photons_total = 0.0
    wanted = Set(frame_list)

    # Per species: the bins of each PSF it emits into (at least min_fraction of its photons), and
    # its records by frame
    species = map(enumerate(smlds)) do (s, smld)
        f = fractions[s]
        bins = [Int[] for _ in psfs]
        for k in 1:n_bins
            f[k] > 0 && f[k] >= min_fraction && push!(bins[psf_index[k]], k)
        end
        # Each species on the camera given, else on its own (equal grids can differ in number type)
        cam = camera === nothing ? smld.camera : camera
        by_frame, photons = _records_by_frame(smld.emitters, dataset, wanted, cam, support)
        (fractions=f, bins=bins, by_frame=by_frame, photons=photons, camera=cam)
    end
    for frame in frame_list, sp in species
        n_photons_total += get(sp.photons, frame, 0.0)
    end

    # One job per PSF: its renders in every frame. Jobs write to different bins of the cube and
    # use different PSF objects, so they can run at the same time; no PSF object is used by two
    # renders at once. Within a job the frames and the species go in the order given.
    active = [g for g in eachindex(psfs) if any(sp -> !isempty(sp.bins[g]) && !isempty(sp.by_frame), species)]
    function run_psf(g, inner_threaded)
        for (i, frame) in enumerate(frame_list), sp in species
            _render_species!(cube, psfs[g], sp.camera, get(sp.by_frame, frame, nothing), sp.fractions,
                             sp.bins[g], i; support=support, sampling=sampling, threaded=inner_threaded)
        end
    end
    if threaded && length(active) > 1 && Threads.nthreads() > 1
        Threads.@threads for g in active
            run_psf(g, false)
        end
    else
        foreach(g -> run_psf(g, threaded), active)
    end

    info = SpectralImageInfo(
        elapsed_s=(time_ns() - start_time) / 1e9,
        backend=:cpu,
        device_id=-1,
        frames_generated=length(frame_list),
        n_photons_total=n_photons_total,
        output_size=size(cube),
        n_psfs=length(psfs)
    )
    return cube, info
end
