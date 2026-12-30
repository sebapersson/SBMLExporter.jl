# [Supported features](@id support)

SBMLExporter.jl exports Catalyst `ReactionSystem` models as SBML Level 3 Version 2 models.
This page provides an overview of how models are exported, which Catalyst features are
supported, and which features give an error, as well as how SBMLExporter is tested.

## Exported SBML model

Catalyst models have no compartments, therefore:

- All species are placed in one compartment, `default_compartment`, with size one.
- Species are given in amounts (`hasOnlySubstanceUnits="true"`).

The kinetic law of each reaction is its Catalyst ODE rate law (respecting
`combinatoric_ratelaws`). Therefore, the SBML model simulates as the Catalyst model in ODE
simulations.

Model ids are the Catalyst variable names, with sub-system namespaces (`₊`) written as `__`,
array elements written as `X_1` (for `X[1]`), Greek letters transliterated (`α` → `alpha`),
and other non-ASCII characters replaced by `_`. Ids that are SBML reserved words, or that
libsbml would read as a constant (e.g. `Pi` from `Pᵢ`, as libsbml reads `pi`, `true`,
`false` and `exponentiale` ignoring case), are given a `_` suffix.

## Supported features

- **Reactions** with mass-action or arbitrary rate laws, including the Catalyst functions
  `mm`, `mmr`, `hill`, `hillr` and `hillar`, which are written out.
- **Species** with numeric or symbolic initial values (the latter as SBML initial
  assignments), boundary condition species, and constant species.
- **Parameters**, including bindings and time-dependent (discrete) parameters.
- **Array variables** (e.g. `@species (X(t))[1:2]`), exported element by element.
- **Symbolic stoichiometries** that depend on constant parameters, e.g. `k, X --> n*Y`. For
  substrates, the rate law must generally be written out with `=>`, e.g.
  `k*X^n/factorial(n), n*X => Y` for `@parameters n::Int64`.
- **Equations**: `D(x) ~ f` is exported as a rate rule, and `x ~ f` (where `x` does not
  appear in `f`) as an assignment rule.
- **Observables** are exported as assignment rules.
- **Hierarchical models**, which are flattened before export.
- **Continuous events**, with `affect` (exported with an increasing trigger) and
  `affect_neg` (exported with a decreasing trigger).
- **Discrete events** at preset times (`[1.0, 2.0] => ...`) and with the condition `t == c`.
  In Catalyst, `t == c` events only fire if the solver steps to `t = c`, so a warning is
  given that Catalyst simulations need `tstops = c`, unless `c` is in the model tstops
  (`@tstops`). SBMLImporter adds the stop automatically.
- **Mathematical functions**: arithmetic, `exp`, `log` (including `log2`, `log10` and
  `log(b, x)`), `sqrt`, trigonometric and hyperbolic functions and their inverses, `abs`,
  `floor`, `ceil`, `sign`, `factorial`, `min`, `max`, comparisons, `&`, `|`, `!`, `xor`, and
  `ifelse` (exported as `piecewise`).
- **Models imported with SBMLImporter.jl**, whose initial values are stored in the
  `get_u0_map` and `get_parameter_map` metadata.

Events are exported with `persistent="true"`, `initialValue="true"` (an event does not fire
if its condition holds at the start of the simulation, as in Catalyst) and
`useValuesFromTriggerTime="true"`. `Pre(x)` in event affects refers to the value of `x`
before the event, which is the SBML semantics for event assignments. A continuous event
whose condition only depends on time crosses zero in one direction only (e.g. downwards for
`[5.0 ~ t]`), so only the affect for that direction is exported.

## Unsupported features

An `SBMLSupport` error is thrown for model features that cannot be represented in SBML, or
that would simulate differently once the SBML model is imported. The error message explains
how the model can be rewritten, where possible. Unsupported features are:

- Algebraic equations (equations that are neither `D(x) ~ f` nor `x ~ f`), and variables
  without an equation.
- Brownian motions, Poisson processes, non-reaction jumps, and reactions with noise scaling.
- Spatial models (independent variables other than time), and functional parameters.
- Stoichiometries that depend on time, species, variables or time-dependent parameters.
- Non-integer substrate stoichiometries with combinatoric rate laws, which Catalyst cannot
  simulate either.
- Reactions whose jump propensity would change on import, which is uncommon. These have a
  substrate stoichiometry other than one, and are either not mass action but written with
  `-->` (e.g. `k*X, 2X --> Y`), or have a mass action rate but are written with `=>` (e.g.
  `k*X^2, 2X => Y`). For consistent ODE and jump simulations upon import, rewrite the
  reaction as suggested in the error message (here `k*X*X^2/2, 2X => Y` and `2k, 2X --> Y`).
  Mass action reactions, e.g. `k, 2X --> Y`, are not affected.
- Variables without an initial value, or with the initial value `missing` (solved for at
  initialization). Note that ModelingToolkit drops the default values of variables whose
  names contain `₊` (its namespace separator), e.g. `@parameters k₊ = 1.0`, so such
  variables have no initial value.
- Mathematical functions other than those listed above (e.g. `mod` and `rem`).
- Periodic discrete events, and discrete events with conditions other than `t == c`.
  Catalyst checks discrete conditions after every solver step, while SBML events fire once
  when their trigger becomes true. Conditions on species can instead be written as
  continuous events.
- Continuous events whose condition only depends on time and is not linear in time.
- Functional and imperative affects, and event `initialize` and `finalize` affects.
- Event assignments to parameters that are not discrete (time-dependent) parameters.
  ModelingToolkit does not change such parameters at the event, while SBML events do.
  Declare them as discrete parameters, e.g. `@discretes k(t)`.
- Preset-time events at `t = 0` that change parameters. For simulations starting at `t = 0`,
  Catalyst applies these changes at the start, while SBML events cannot fire at the start of
  a simulation.
- Event affects that read the post-event value of a variable assigned by the same event
  (SBML evaluates all event assignments with pre-event values).
- Events that assign a variable that shares an observable or `x ~ f` equation with an
  unknown the event does not assign. ModelingToolkit then does not keep the other unknown
  fixed during the event, which the error resolves by adding `Y ~ Pre(Y)` (`Y => Y` in the
  DSL) to the affect.
- Events that fire at the same time and change the same variables (or variables the other
  event reads), as SBML does not define the order of simultaneous events. Pinned variables
  (`Y ~ Pre(Y)`) do not count, as a pin does not change the value.

## Testing

SBMLExporter is tested by exporting models, importing the SBML models with
[SBMLImporter.jl](https://github.com/sebapersson/SBMLImporter.jl), and comparing simulations
of the imported model with the original model. The same check can be run for any model with
[`validate_SBML`](@ref). Tested are:

- Catalyst models covering each supported feature, including a matrix of event triggers and
  affects.
- The SBML semantic and stochastic test suites (see below).
- All models from the SBMLImporter tests: large models, published models (including events),
  and models with local kinetic law parameters, both inlined and promoted to model
  parameters.

### Semantic test suite coverage

The
[SBML semantic test suite](https://github.com/sbmlteam/sbml-test-suite/tree/release/cases/semantic)
evaluates the correctness of deterministic ODE model simulations. Each test case is imported
with SBMLImporter, exported, and imported again, and the roundtrip simulation is compared
against both the first import and the test suite reference results. SBMLImporter imports
events as callbacks and not as part of the `ReactionSystem`, so for test cases with events,
the imported events are added to the `ReactionSystem` as Catalyst events before exporting.

Of the 1821 test cases, SBMLImporter (v4.4.1) imports 1265. Of these:

- 1082 are roundtripped (148 of them with events).
- 166 give an export error, as they have algebraic equations (99), time-dependent
  stoichiometries (58), or species in concentrations whose jump propensities would change
  after export (9). For the latter, SBMLImporter imports mass action kinetic laws as rate
  laws used as written (`=>`).
- 17 have events that cannot be written as Catalyst events (16 fire at the start of the
  simulation, and one has a constant trigger).

### Stochastic test suite coverage

The
[SBML stochastic test suite](https://github.com/sbmlteam/sbml-test-suite/tree/release/cases/stochastic)
evaluates the correctness of stochastic simulations. Each test case is roundtripped as for
the semantic test suite, and the roundtrip model is simulated with Gillespie's algorithm and
compared against the reference mean and standard deviation. All 37 test cases that
SBMLImporter passes are roundtripped.

## Support for additional features

If SBMLExporter lacks support for a feature you would like to have, please file an issue on
[GitHub](https://github.com/sebapersson/SBMLExporter.jl).
