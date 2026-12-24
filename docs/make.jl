using SMLMSim
using Documenter
using CairoMakie
using MicroscopePSFs
using Distributions

DocMeta.setdocmeta!(SMLMSim, :DocTestSetup, :(using SMLMSim, CairoMakie, MicroscopePSFs, Distributions); recursive=true)

makedocs(;
    modules=[SMLMSim],
    authors="klidke@unm.edu",
    sitename="SMLMSim.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://JuliaSMLM.github.io/SMLMSim.jl",
        assets=String[],
        size_threshold=300 * 1024,
        size_threshold_warn=100 * 1024,
    ),
    doctest = false,
    pages=[
        "Home" => "index.md",
        "Core Components" => [
            "Patterns" => "core/patterns.md",
            "Labeling" => "core/labeling.md",
            "Photophysics" => "core/photophysics.md",
            "Emission Spectra" => "core/spectra.md",
            "Localization Uncertainty" => "core/noise.md"
        ],
        "Static SMLM" => [
            "Overview" => "static/overview.md",
            "Examples" => "static/examples.md"
        ],
        "Diffusion-Interaction" => [
            "Overview" => "diffusion/overview.md",
            "Examples" => "diffusion/examples.md",
            "Diffusion in a Landscape" => "diffusion/landscape.md",
            "Placement and Continuation Rules" => "diffusion/rules.md"
        ],
        "Microscope Images" => "images.md",
        "API" => "api.md",
        "Internals" => "internals.md",
    ],
    # the build fails when a public name with a docstring is on no page; test/test_core.jl checks
    # that every public name is on the API page
    checkdocs=:public,
    warnonly=Documenter.except(:missing_docs),
)

deploydocs(;
    repo="github.com/JuliaSMLM/SMLMSim.jl",
    devbranch = "main"
)
