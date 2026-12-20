# [Tutorial](@id tutorial)

This tutorial demonstrates how to export a Catalyst `ReactionSystem` to SBML with
SBMLExporter, and how to check that the exported model simulates as the Catalyst model. It
also describes what happens when a model contains a feature that cannot be exported.

## Copy-pastable tutorial

A detailed tutorial is given below. If you want to jump straight to the code, here is an
example exporting a gene expression model:

```@example 2
using Catalyst, SBMLExporter

rn = @reaction_network gene_expression begin
    @parameters kp = 2.0 km = 1.0 Kd = 3.0 dm = 0.5 dp = 0.1 threshold = 4.0
    @species mRNA(t) = 0.0 P(t) = 0.0
    @discretes dp_t(t) = 0.1
    @observables total ~ mRNA + P
    @continuous_events [P ~ threshold] => [dp_t => 3 * dp_t]
    hillr(P, km, Kd, 2), 0 --> mRNA
    dm, mRNA --> 0
    kp, mRNA --> mRNA + P
    dp_t, P --> 0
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
with the Catalyst DSL (`@reaction_network`), programmatically, or by importing an SBML
model with [SBMLImporter.jl](https://github.com/sebapersson/SBMLImporter.jl). Initial values
and parameter values are taken from the model, so every species and parameter needs a
value, given either as a default value or, for models imported with SBMLImporter, via the
`get_u0_map` and `get_parameter_map` metadata.

This tutorial uses a gene expression model where a protein `P` represses its own
transcription, and where the protein is degraded faster once its amount exceeds a
threshold:

```@example 1
using Catalyst, SBMLExporter
rn = @reaction_network gene_expression begin
    @parameters kp = 2.0 km = 1.0 Kd = 3.0 dm = 0.5 dp = 0.1 threshold = 4.0
    @species mRNA(t) = 0.0 P(t) = 0.0
    @discretes dp_t(t) = 0.1
    @observables total ~ mRNA + P
    @continuous_events [P ~ threshold] => [dp_t => 3 * dp_t]
    hillr(P, km, Kd, 2), 0 --> mRNA
    dm, mRNA --> 0
    kp, mRNA --> mRNA + P
    dp_t, P --> 0
end
nothing # hide
```

## Exporting a model

The model is exported to a file with [`write_SBML`](@ref):

```julia
write_SBML("gene_expression.xml", rn)
```

As in Julia's `write`, any `IO` stream can also be given instead of a file path. When no
destination is given, the model is returned as a string:

```@example 1
sbml = write_SBML(rn)
print(sbml[1:600])
```

Catalyst models have no compartments. Therefore, all species are placed in a compartment
with size one, and are given in amounts. The kinetic law of each reaction is its Catalyst
ODE rate law (here `hillr` is written out), the observable `total` becomes an assignment
rule, and the event becomes an SBML event. For a full list of exportable features, see the
[supported features](@ref support) page.

## Validating the export

[`validate_SBML`](@ref) checks that the exported model is valid SBML, and that it simulates
as the Catalyst model once imported with SBMLImporter. It compares ODE simulations of the
two models over a time span, and, reaction by reaction, the stoichiometries, ODE rate laws
and jump propensities, so that stochastic simulations also agree. As simulations require
an ODE solver, here the default solver from OrdinaryDiffEqDefault is used:

```@example 1
using OrdinaryDiffEqDefault
validate_SBML(rn, (0.0, 20.0))
```

If the models differ, `validate_SBML` returns `false` together with a warning that lists the
differences. Keyword arguments for the SBMLImporter import (e.g. `massaction = true`) can be
passed to `validate_SBML`, to validate the model as it is imported with these settings.

The exported model can also be imported and simulated directly. As the observable is
imported as an assignment rule, the system is simplified with `mtkcompile = true`:

```@example 1
using SBMLImporter
rn_imported, cb = load_SBML(sbml; model_as_string = true)
u0, ps = get_u0_map(rn_imported), get_parameter_map(rn_imported)
prob_imported = ODEProblem(rn_imported, u0, (0.0, 20.0), ps; mtkcompile = true)
sol_imported = solve(prob_imported; callback = cb)
nothing # hide
```

## Features that cannot be exported

If a model contains a feature that cannot be represented in SBML, or that would simulate
differently once the SBML model is imported, `write_SBML` throws an `SBMLSupport` error that
explains how the model can be rewritten. For example, Catalyst checks discrete event
conditions after each solver step, while SBML events fire once when their trigger becomes
true. Therefore, a discrete event with a species condition cannot be exported:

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

::: tip Avoiding the tstops warning

The warning is not given if the event time is in the model tstops (`@tstops 2.0`). It can
also be avoided by writing the event as a preset-time event (`[2.0] => [X => X + 1.0]`),
which Catalyst always fires.

:::

## Next steps

For a full list of features that can be exported, and how they are exported, see the
[supported features](@ref support) page. If exporting a model fails, please consult the
[FAQ](@ref FAQ) first. Additional options for `write_SBML` and `validate_SBML` are
documented in the [API](@ref API). For simulating SBML models in Julia, such as the exported
model, see the [SBMLImporter.jl documentation](https://sebapersson.github.io/SBMLImporter.jl/stable/).
