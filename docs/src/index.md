# SBMLExporter.jl

SBMLExporter is a Julia package for exporting
[Catalyst.jl](https://github.com/SciML/Catalyst.jl) `ReactionSystem` models to the
[Systems Biology Markup Language (SBML)](https://sbml.org/), the standard exchange format
for models in systems biology.

## Major features

- Exports a Catalyst `ReactionSystem` as an SBML Level 3 Version 2 model, which simulates
  as the Catalyst model in both deterministic (ODE) and stochastic (jump) simulations.
- Support for a wide range of Catalyst features, such as reactions with arbitrary rate
  laws, equations, observables, hierarchical models, symbolic initial values, and events.
  An extensive feature list can be found [here](@ref support).
- Throws an informative error for model features that cannot be represented in SBML, or
  that would simulate differently once the SBML model is imported, explaining how the model
  can be rewritten.
- Validates exported models with `validate_SBML`, which imports the SBML model with
  [SBMLImporter.jl](https://github.com/sebapersson/SBMLImporter.jl) and checks that it
  simulates as the Catalyst model.
- Thoroughly tested by roundtrips with SBMLImporter.jl against both the
  [SBML test suite](https://github.com/sbmlteam/sbml-test-suite) and a large collection of
  published models.

::: tip Star us on GitHub!

If you find the package useful in your work please consider giving us a star on
[GitHub](https://github.com/sebapersson/SBMLExporter.jl). This will help us secure funding
in the future to continue maintaining the package.

:::

## Installation

SBMLExporter.jl is tested and supported on Linux, macOS and Windows. The easiest way to
install it is via the Julia package manager. In the Julia REPL, enter:

```julia
julia> ] add SBMLExporter
```

or alternatively

```julia
julia> using Pkg; Pkg.add("SBMLExporter")
```

SBMLExporter is compatible with Julia **1.10 and above**. For best performance, we strongly
recommend using the latest Julia version, which can be most reliably installed using
[juliaup](https://github.com/JuliaLang/juliaup).

If you encounter installation issues, please consult the
[troubleshooting guide](@ref install_fail).

## Getting help

If you have any problems using SBMLExporter, here are some helpful tips:

- Read the [FAQ](@ref FAQ) section in the online documentation.
- Read the [supported features](@ref support) page, which lists the model features that
  can be exported.
- Post your questions in the `#sciml-sysbio` channel on the
  [Julia Slack](https://julialang.org/slack/).
- If you encounter unexpected behavior or a bug, please see how to file an issue on the
  [Contributing page](@ref contribute).

## Citation

If you use SBMLExporter in work that is published, please cite the paper below:

```bibtex
@article{PEtabBioinformatics2025,
  title={PEtab.jl: advancing the efficiency and utility of dynamic modelling},
  author={Persson, Sebastian and Fr{\"o}hlich, Fabian and Grein, Stephan and Loman, Torkel and Ognissanti, Damiano and Hasselgren, Viktor and Hasenauer, Jan and Cvijovic, Marija},
  journal={Bioinformatics},
  volume={41},
  number={9},
  pages={btaf497},
  year={2025},
  publisher={Oxford University Press}
}
```
