# SBMLExporter.jl

_Julia Exporter of Catalyst.jl models to SBML_

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://sebapersson.github.io/SBMLExporter.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://sebapersson.github.io/SBMLExporter.jl/dev/)
[![Build Status](https://github.com/sebapersson/SBMLExporter.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/sebapersson/SBMLExporter.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)

[Tutorial](https://sebapersson.github.io/SBMLExporter.jl/stable/tutorial) |
[Documentation](https://sebapersson.github.io/SBMLExporter.jl/stable/) |
[Contributing](https://sebapersson.github.io/SBMLExporter.jl/stable/CONTRIBUTING)

SBMLExporter is a Julia package for exporting [Catalyst.jl](https://github.com/SciML/Catalyst.jl)
`ReactionSystem` models to the [Systems Biology Markup Language (SBML)](https://sbml.org/).

Major features are:

- Exports a Catalyst `ReactionSystem` as an SBML Level 3 Version 2 model, which simulates
  as the Catalyst model in both deterministic (ODE) and stochastic (jump) simulations.
- Support for a wide range of Catalyst features, such as reactions with arbitrary rate
  laws, equations, observables, hierarchical models, symbolic initial values, and events.
- Throws an informative error for model features that cannot be represented in SBML, or
  that would simulate differently once the SBML model is imported, explaining how the model
  can be rewritten.
- Validates exported models with `validate_SBML`, which imports the SBML model with
  [SBMLImporter.jl](https://github.com/sebapersson/SBMLImporter.jl) and checks that it
  simulates as the Catalyst model.
- Thoroughly tested by roundtrips with SBMLImporter.jl against both the
  [SBML test suite](https://github.com/sbmlteam/sbml-test-suite) and a large collection of
  published models.

## Installation

SBMLExporter can be installed with the Julia package manager using:

```julia
julia> import Pkg; Pkg.add("SBMLExporter")
```

SBMLExporter is compatible with Julia 1.10 and above. For additional installation details,
see the [documentation](https://sebapersson.github.io/SBMLExporter.jl/stable/).

## Quick start

```julia
using Catalyst, SBMLExporter
rn = @reaction_network begin
    @parameters k1 = 1.0 k2 = 0.5
    @species X(t) = 2.0 Y(t) = 0.0
    k1, 2X --> Y
    k2, Y --> 0
end
write_SBML("model.xml", rn)
```

To check that the exported model simulates as the Catalyst model (here over the time span
`(0.0, 10.0)`), use `validate_SBML`, which requires an ODE solver package:

```julia
using OrdinaryDiffEqDefault
validate_SBML(rn, (0.0, 10.0))
```

## Other SBML related Julia packages

1. [SBMLImporter.jl](https://github.com/sebapersson/SBMLImporter.jl) imports SBML models as
   Catalyst `ReactionSystem` models, and is used to test SBMLExporter.
2. [SBML.jl](https://github.com/LCSB-BioCore/SBML.jl) wraps a subset of the
   [libSBML](https://sbml.org/software/libsbml/) functionality, and is used by SBMLExporter
   for writing SBML models.
3. [SBMLToolkit.jl](https://github.com/SciML/SBMLToolkit.jl) imports SBML models as
   `ReactionSystem` models.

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
