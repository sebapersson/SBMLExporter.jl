# Breaking updates and feature summaries across releases

## SBMLExporter 0.1.0

Initial release. Exports Catalyst `ReactionSystem` models to SBML with `write_SBML`,
supporting reactions (including parameter stoichiometries), species, parameters, array
variables, equations, observables, hierarchical models, and events. Model features that
cannot be exported, or that would make ODE or jump simulations of the imported model differ
from the Catalyst model, throw an informative `SBMLSupport` error. Exported models can be
checked with `validate_SBML`, which imports the model with SBMLImporter.jl and compares
simulations and reactions against the Catalyst model.
