_reactionsystem_to_SBML(rn::ReactionSystem)::SBML.Model = first(_export_model(rn))

function _export_model(rn::ReactionSystem)::Tuple{SBML.Model, ExportInfo}
    # Metadata, such as the SBMLImporter u0 map, is read before flattening
    defaults = _get_defaults(rn)
    rn = _prepare_reactionsystem(rn)
    merge!(defaults, _get_defaults(rn))
    _check_model(rn)

    taken = Set{String}()
    ids = _get_ids(rn, taken)
    ctx = ExportContext(Symbolics.unwrap(Catalyst.get_iv(rn)), ids, defaults)

    compartment_id = _sanitize_id("default_compartment", taken)
    compartment = SBML.Compartment(; constant = true, size = 1.0, spatial_dimensions = 3)
    compartments = Dict(compartment_id => compartment)

    initial_assignments = Dict{String, SBML.Math}()
    sbml_species = _get_species(rn, ctx, initial_assignments, compartment_id)
    rule_targets = _get_rule_targets(rn)
    sbml_parameters = _get_parameters(rn, ctx, initial_assignments, rule_targets)
    rules = _get_rules(rn, ctx)
    _check_variable_equations(rn)
    sbml_reactions, reaction_ids = _get_reactions(rn, ctx, taken, initial_assignments)
    events, event_times = _get_events(rn, ctx, taken)

    # The model id must also differ from the ids of species, parameters etc.
    name = string(nameof(rn))
    model = SBML.Model(;
        id = _sanitize_id(name, taken), name, parameters = sbml_parameters,
        compartments, species = sbml_species, reactions = sbml_reactions, rules,
        initial_assignments, events
    )
    return model, ExportInfo(rn, ids, reaction_ids, event_times)
end

# Flatten hierarchical models, so variables, events and observables of sub-systems are
# namespaced and part of the model. Catalyst.expand_registered_functions is not applied to
# the model, as it drops event options such as initialize, instead registered functions
# (e.g. mm) are expanded when exporting math
function _prepare_reactionsystem(rn::ReactionSystem)::ReactionSystem
    return Catalyst.complete(Catalyst.flatten(rn))
end
