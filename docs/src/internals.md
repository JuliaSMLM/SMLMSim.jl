```@meta
CurrentModule = SMLMSim
```

# Internals

These functions are not part of the package's interface. They may change or disappear in any release, including
a patch release, except those named below. They are listed for people who work on SMLMSim; the interface is
on the [API](@ref) page.

`initialize_emitters`, `add_camera_frame_emitters!` and `convert_to_diffusing_emitters` appeared on the API page
of earlier releases, so they stay through 0.7. The first two are deprecated and removed in 0.8.0.

`can_dimerize`, `should_dissociate`, `dissociate`, `diffuse` and `apply_boundary` were on that page too. `simulate` no longer
uses them; they stay through 0.7 and are removed in 0.8.0.

```@autodocs
Modules = [SMLMSim, SMLMSim.Core, SMLMSim.StaticSMLM, SMLMSim.InteractionDiffusion, SMLMSim.CameraImages]
Public = false
Order = [:constant, :type, :function, :macro]
Filter = f -> f !== Base.copy  # its methods for the emitters are public, on the API page
```
