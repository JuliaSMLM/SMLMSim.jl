# Generate camera images from SMLD and PSF

"""
    gen_images(smld::SMLD, psf::AbstractPSF; kwargs...) -> Tuple{Array{T, 3}, ImageInfo} where T<:Real

Generate camera images from SMLD data using the specified PSF model.

# Arguments
- `smld::SMLD`: Single molecule localization data container. Its positions are where the light comes from, so give
  the emitters at their true positions: `info.smld_model` of a static run, the output of a diffusion run. The
  first output of a static run carries localization error, so a molecule in its images jumps from frame to frame;
  `gen_images` warns when it is given that one.
- `psf::AbstractPSF`: Point spread function model

# Keyword arguments
- `camera::Union{Nothing,AbstractCamera}=nothing`: Camera to render onto (default: `smld.camera`). Emitters outside
  the camera add the part of their light that falls on it. A static run from a pattern keeps only the molecules on
  its own camera, so an image on that camera misses the light from beyond it, and its outermost pixels are too dark: simulate on
  a camera larger by the reach of the PSF on every side (1 μm holds 96% of the light of an Airy PSF of NA 1.4 at
  0.67 μm), and render onto the smaller one with this keyword. The data then hold molecules
  that are not in the image; drop them before counting what an analysis of the image missed.
- `dataset::Int=1`: Dataset number to render; photon totals include only this dataset and the selected frames.
  Through 0.7.3 this keyword was ignored and every dataset was rendered together.
- `frames=nothing`: Specific frames to generate (default: all frames in smld.n_frames)
- `support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf`: PSF support region size:
  - `Inf` (default): Calculate PSF over the entire image (most accurate but slowest)
  - `Real`: Square region of this half-width (in microns) around each emitter
  - `Tuple{<:Real,<:Real,<:Real,<:Real}`: One region of the image for all emitters, as its corners
    (xmin, xmax, ymin, ymax) in microns on the camera; pixels outside it get no light from molecules
- `sampling::Union{Nothing,Int}=nothing`: Points per pixel axis for the integration of the PSF over a pixel;
  `nothing` leaves the choice to MicroscopePSFs
- `threaded::Bool=true`: Enable multithreading for faster computation
- `bg::Float64=0.0`: Background signal level (photons per pixel)
- `poisson_noise::Bool=false`: Apply Poisson noise only (for simple shot noise).
  Skipped when `camera_noise=true` on an SCMOSCamera, whose model already draws shot noise.
  Through 0.7.3 setting both flags on an SCMOSCamera applied shot noise twice.
- `camera_noise::Bool=false`: Apply full camera noise model (requires SCMOSCamera)
  - For SCMOSCamera: applies QE, Poisson, read noise, gain, and offset
  - For IdealCamera: ignored (use poisson_noise instead)
- `line_noise::Union{Nothing,LineNoise}=nothing`: Noise shared by the pixels of a camera line, new in every frame
  ([`LineNoise`](@ref)). Part of the camera noise model: an error without `camera_noise=true` and an SCMOSCamera

# Returns
- `Tuple{Array{T,3}, ImageInfo}`: (images, info)
    - images: 3D array of camera images with dimensions [height, width, num_frames]
    - info: ImageInfo containing timing and image statistics

# Performance Note
The records of the requested frames are sorted into those frames in one pass, so a long
movie costs in proportion to its records plus the frames rendered; through 0.7.3 each frame
searched every record, so the cost grew with the square of the movie length.

A finite `support` is faster and drops the light beyond it. How much depends on the PSF: a
Gaussian of width σ keeps 99.99% of its light within 4σ, but the light of a real objective falls
off slowly. An `AiryPSF` of NA 1.4 at 0.67 μm keeps 91% within 0.5 μm, 96% within 1 μm and 98%
within 2 μm.
"""
function gen_images(smld::SMLD, psf::AbstractPSF;
          dataset::Int=1,
          frames=nothing,
          camera::Union{Nothing,AbstractCamera}=nothing,
          support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf,
          sampling::Union{Nothing,Int}=nothing,
          threaded::Bool=true,
          bg::Float64=0.0,
          poisson_noise::Bool=false,
          camera_noise::Bool=false,
          line_noise::Union{Nothing,LineNoise}=nothing)

    start_time = time_ns()

    # Determine frames to process
    if frames === nothing
        # Use all frames from 1 to n_frames
        frames = 1:smld.n_frames
    end

    _warn_noisy_positions((smld,))

    # The camera to render onto
    camera === nothing && (camera = smld.camera)
    line_noise === nothing || (camera_noise && camera isa SCMOSCamera) ||
        throw(ArgumentError("line_noise is part of the sCMOS noise model: it needs camera_noise=true and an SCMOSCamera"))
    width = length(camera.pixel_edges_x) - 1
    height = length(camera.pixel_edges_y) - 1

    # Determine the element type from the dataset's emitters (if any)
    first_in_dataset = findfirst(e -> e.dataset == dataset, smld.emitters)
    T = first_in_dataset === nothing ? Float64 :
        typeof(smld.emitters[first_in_dataset].photons)

    # Pre-allocate output array
    images = zeros(T, height, width, length(frames))

    # Track total photons
    n_photons_total = 0.0

    # The dataset's emitters in each requested frame, sorted in one pass over the records
    # and in their order there, without those beyond the support's reach of the pixel grid
    # (they add nothing); and the photons of all of them. Through 0.7.3 every frame searched
    # every record, so the cost grew with records times frames.
    by_frame, frame_photons = _records_by_frame(smld.emitters, dataset, Set{Int}(frames),
                                                camera, support)
    no_emitters = similar(smld.emitters, 0)

    # Process each frame individually
    for (i, frame_num) in enumerate(frames)
        frame_emitters = get(by_frame, frame_num, no_emitters)

        # Add background to all images
        images[:,:,i] .+= bg

        # Accumulate photon count
        n_photons_total += get(frame_photons, frame_num, 0.0)

        # Skip image generation if no emitters in this frame
        if isempty(frame_emitters)
            continue
        end

        # Generate image with all emitters at once
        img = integrate_pixels(
            psf,
            camera,
            frame_emitters;
            support=support,
            threaded=threaded,
            _sampling(sampling)...
        )

        # Add image to background
        images[:,:,i] .+= img
    end

    # Apply Poisson noise if requested
    if poisson_noise && !(camera_noise && camera isa SCMOSCamera)
        # Loop through each pixel and apply Poisson noise
        for i in eachindex(images)
            # Apply Poisson noise directly
            λ = max(images[i], 0.0)
            if λ > 0.0
                images[i] = Float64(rand(Poisson(λ)))
            else
                images[i] = 0.0
            end
        end
    end

    # Apply camera noise if requested
    if camera_noise
        if camera isa SCMOSCamera
            # Apply full sCMOS noise model (QE, Poisson, read noise, gain, offset) to each frame
            for frame_idx in 1:size(images, 3)
                frame = @view images[:, :, frame_idx]
                scmos_noise!(frame, camera; line_noise)
            end
        else
            # For IdealCamera, camera_noise flag is ignored (IdealCamera is Poisson-only)
            @warn "Camera noise only supported for SCMOSCamera. Use poisson_noise=true for IdealCamera."
        end
    end

    elapsed_s = (time_ns() - start_time) / 1e9

    # Build ImageInfo
    info = ImageInfo(
        elapsed_s=elapsed_s,
        backend=:cpu,
        device_id=-1,
        frames_generated=length(frames),
        n_photons_total=n_photons_total,
        output_size=(height, width, length(frames))
    )

    return images, info
end

"""
    gen_image(smld::SMLD, psf::AbstractPSF, frame::Int; kwargs...) -> Tuple{Matrix{T}, ImageInfo} where T<:Real

Generate a single camera image for a specific frame from SMLD data.
See `gen_images` for full documentation of parameters.

# Returns
- `Tuple{Matrix{T}, ImageInfo}`: (image, info)
    - image: 2D camera image as Matrix{T}
    - info: ImageInfo containing timing and image statistics
"""
function gen_image(smld::SMLD, psf::AbstractPSF, frame::Int; kwargs...)
    # Call gen_images with a single frame
    images, info = gen_images(smld, psf; frames=[frame], kwargs...)
    return images[:,:,1], info
end

# The `sampling` keyword for MicroscopePSFs: none for `nothing`, so that its own default holds
_sampling(::Nothing) = (;)
_sampling(n::Int) = (; sampling=n)

# Images need the positions the light came from. The first output of a static run has
# localization error added to them, a new error in every frame.
function _warn_noisy_positions(smlds)
    noisy(s) = hasproperty(s, :metadata) && isequal(get(s.metadata, "simulation_type", nothing), "noisy_model")
    any(noisy, smlds) &&
        @warn string("the positions of this data set carry localization error (apply_noise added it, as static ",
                     "simulate does for its first output), so a molecule in the images jumps from frame to ",
                     "frame; make images from info.smld_model, which holds the same molecules at their true ",
                     "positions")
    return nothing
end

# A speed workaround, to be deleted when MicroscopePSFs no longer needs it. Its
# multi-emitter integrate_pixels allocates and adds a full-size image for every emitter,
# also for one whose support region misses the pixel grid, which on a small grid in a large
# field is most of the time and memory. Such emitters are skipped here, by the test
# integrate_pixels itself applies (the square of half-width `support` around the emitter
# against the grid, the same arithmetic), so the result is unchanged. Only a finite
# `support` can be tested per emitter.
_in_reach(e, support::Real, edges_x, edges_y) =
    isinf(support) ||
    (e.x + support > first(edges_x) && e.x - support < last(edges_x) &&
     e.y + support > first(edges_y) && e.y - support < last(edges_y))
_in_reach(e, support, edges_x, edges_y) = true

# The records of one dataset by frame, for the frames wanted, without those out of reach of
# the pixel grid; and the photons of all the records of those frames
function _records_by_frame(emitters::AbstractVector{E}, dataset::Int, wanted::Set{Int},
                           camera, support) where {E}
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
