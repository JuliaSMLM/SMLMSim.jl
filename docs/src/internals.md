```@meta
CurrentModule = SMLMSim
```

# Internals

These functions are not part of the package's interface. They may change or disappear in any release, including
a patch release. They are listed for people who work on SMLMSim; the interface is on the [API](@ref) page.

Three of them were documented for use in earlier releases and stay through 0.7: `initialize_emitters` and
`add_camera_frame_emitters!`, both deprecated and removed in 0.8.0, and `convert_to_diffusing_emitters`.

```@autodocs
Modules = [SMLMSim, SMLMSim.Core, SMLMSim.StaticSMLM, SMLMSim.InteractionDiffusion, SMLMSim.CameraImages]
Public = false
Order = [:constant, :type, :function, :macro]
Filter = f -> f !== Base.copy  # its methods for the emitters are public, on the API page
```
