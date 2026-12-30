# [Tutorial](@id tutorial)

This tutorial demonstrates how to export a Catalyst `ReactionSystem` to SBML with
SBMLExporter, and how to check that the exported model simulates as the original Catalyst
model. It also describes what happens when a model contains a feature that cannot be
exported.

## Copy-pastable tutorial

A detailed tutorial is given below. If you want to jump straight to the code, here is an
example exporting a simple gene expression model:

```@example 2
using Catalyst, SBMLExporter

rn = @reaction_network gene_expression begin
    @parameters kp = 2.0 km = 1.0 Kd = 3.0 dm = 0.5 threshold = 4.0
    @species mRNA(t) = 0.0 P(t) = 0.0
    @discretes dp(t) = 0.1
    @observables total ~ mRNA + P
    @continuous_events [P ~ threshold] => [dp => 3 * dp]
    hillr(P, km, Kd, 2), 0 --> mRNA
    dm, mRNA --> 0
    kp, mRNA --> mRNA + P
    dp, P --> 0
end

# Export the model to an SBML file
path_sbml = "gene_expression.xml"
path_sbml = joinpath(mktempdir(), "gene_expression.xml") # hide
write_SBML(path_sbml, rn)

# Check that the exported model simulates as the Catalyst model
using OrdinaryDiffEqDefault
validate_SBML(rn, (0.0, 20.0))
nothing # hide
```

## Input: a Catalyst ReactionSystem

SBMLExporter only requires one input: a Catalyst `ReactionSystem`. Models can be created
with the Catalyst DSL (`@reaction_network`) or programmatically. Initial and parameter
values are taken from the model, so every species and parameter needs a default value (e.g.,
`kp = 2.0` below).

To showcase the breadth of features that can be exported, this tutorial uses a gene
expression model where a protein `P` represses its own transcription, and where the protein
is degraded faster once its amount exceeds a threshold, encoded via `@continuous_events`.
The degradation rate `dp` is declared with `@discretes`, as its value is changed by the
event:

```@example 1
using Catalyst, SBMLExporter
rn = @reaction_network gene_expression begin
    @parameters kp = 2.0 km = 1.0 Kd = 3.0 dm = 0.5 threshold = 4.0
    @species mRNA(t) = 0.0 P(t) = 0.0
    @discretes dp(t) = 0.1
    @observables total ~ mRNA + P
    @continuous_events [P ~ threshold] => [dp => 3 * dp]
    hillr(P, km, Kd, 2), 0 --> mRNA
    dm, mRNA --> 0
    kp, mRNA --> mRNA + P
    dp, P --> 0
end
nothing # hide
```

## Exporting a model

The model is exported to a file with [`write_SBML`](@ref):

```julia
write_SBML("gene_expression.xml", rn)
```

When no path is given, the model is returned as a string:

```@example 1
sbml_str = write_SBML(rn)
nothing # hide
```

Catalyst models have no compartments. Therefore, all species are placed in a compartment
with size one, and are given in amounts.

The kinetic law of each reaction is its Catalyst ODE rate law (here `hillr` is written out),
the observable `total` becomes an assignment rule, and the continuous event becomes two SBML
events, one for `P` rising above the threshold and one for it falling below. For a full list
of exportable features, see the [supported features](@ref support) page.

## Validating the export

[`validate_SBML`](@ref) checks that the exported model is valid SBML, and that it simulates
as the Catalyst model once imported with SBMLImporter. It compares ODE simulations of the
two models over a time span, and checks that their reactions are equivalent. As simulations
require an ODE solver, here the default solver from OrdinaryDiffEqDefault is used:

```@example 1
using OrdinaryDiffEqDefault
validate_SBML(rn, (0.0, 20.0))
```

If the models differ, `validate_SBML` returns `false` together with a warning that lists the
differences.

## Features that cannot be exported

If a model contains a feature that cannot be represented in SBML, or that would simulate
differently once the SBML model is imported, `write_SBML` throws an error that explains how
the model can be rewritten. For example, Catalyst checks discrete event conditions after
each solver step, while SBML events fire once when their trigger becomes true. Therefore, a
discrete event with a species condition cannot be exported:

```@example 1
rn_discrete = @reaction_network begin
    @species X(t) = 1.0
    @discrete_events (X > 2.0) => [X => 0.5]
    1.0, 0 --> X
end
try
    write_SBML(rn_discrete)
catch err
    showerror(stdout, err)
end
```

Following the error message, the event can be written as a continuous event:

```@example 1
rn_continuous = @reaction_network begin
    @species X(t) = 1.0
    @continuous_events [X ~ 2.0] => [X => 0.5]
    1.0, 0 --> X
end
sbml = write_SBML(rn_continuous)
nothing # hide
```

Discrete events with the condition `t == c` are exported, but with a warning. In Catalyst,
such an event only fires if the solver steps to `t = c`, so the Catalyst model must be
simulated with `tstops = c`, while SBMLImporter adds the stop automatically:

```@example 1
rn_timed = @reaction_network begin
    @species X(t) = 1.0
    @discrete_events (t == 2.0) => [X => X + 1.0]
    0.5, X --> 0
end
sbml = write_SBML(rn_timed)
nothing # hide
```

## Next steps

For a full list of features that can and cannot be exported, and how they are exported, see
the [supported features](@ref support) page. For common questions, see the [FAQ](@ref FAQ).
The full documentation of `write_SBML` and `validate_SBML` can be found in the
[API](@ref API).
