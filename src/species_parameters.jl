# Catalyst has no compartments, hence all species are placed in one compartment of size
# one and are given in amounts. Kinetic laws are then equal to Catalyst rate laws
function _get_species(
        rn::ReactionSystem, ctx::ExportContext,
        initial_assignments::Dict{String, SBML.Math},
        compartment_id::String
    )::Dict{String, SBML.Species}
    sbml_species = Dict{String, SBML.Species}()
    for s in _scalarize(species(rn))
        id = ctx.ids[s]
        value = _default(ctx, s)
        amount = _initial_value!(initial_assignments, id, value, s, ctx)
        sbml_species[id] = SBML.Species(;
            name = _name(s), compartment = compartment_id, initial_amount = amount,
            only_substance_units = true, boundary_condition = Catalyst.isbc(s),
            constant = false
        )
    end
    # Constant species are parameters in Catalyst
    for p in _scalarize(parameters(rn))
        Catalyst.isconstant(p) || continue
        id = ctx.ids[p]
        value = _default(ctx, p)
        amount = _initial_value!(initial_assignments, id, value, p, ctx)
        sbml_species[id] = SBML.Species(;
            name = _name(p), compartment = compartment_id, initial_amount = amount,
            only_substance_units = true, boundary_condition = true, constant = true
        )
    end
    return sbml_species
end

function _get_parameters(
        rn::ReactionSystem, ctx::ExportContext,
        initial_assignments::Dict{String, SBML.Math},
        rule_targets::Set{Any}
    )::Dict{String, SBML.Parameter}
    sbml_parameters = Dict{String, SBML.Parameter}()
    for p in _scalarize(parameters(rn))
        Catalyst.isconstant(p) && continue
        id = ctx.ids[p]
        value = _initial_value!(initial_assignments, id, _default(ctx, p), p, ctx)
        # Only time-dependent parameters (discretes) can be changed by events
        constant = !_is_time_dependent(p)
        sbml_parameters[id] = SBML.Parameter(; name = _name(p), value, constant)
    end
    # Non-species unknowns (e.g. from @equations) are non-constant SBML parameters
    for v in _scalarize(nonspecies(rn))
        id = ctx.ids[v]
        # Values of assignment rule targets are given by the rule
        if v in rule_targets
            value = nothing
        else
            value = _initial_value!(initial_assignments, id, _default(ctx, v), v, ctx)
        end
        sbml_parameters[id] = SBML.Parameter(; name = _name(v), value, constant = false)
    end
    # Observables are non-constant parameters given by assignment rules
    for eq in MT.get_observed(rn)
        id = ctx.ids[Symbolics.unwrap(eq.lhs)]
        sbml_parameters[id] = SBML.Parameter(; name = _name(eq.lhs), constant = false)
    end
    return sbml_parameters
end

# A numeric value is returned, while a symbolic value becomes an initial assignment
function _initial_value!(
        initial_assignments::Dict{String, SBML.Math}, id::String, value, x,
        ctx::ExportContext
    )::Union{Nothing, Float64}
    if isnothing(value)
        name = _name(x)
        # ModelingToolkit drops the default values of variables with ₊ (its namespace
        # separator) in their names, e.g. @parameters k₊ = 1.0
        if occursin('₊', name) && MT.hasdefault(x) && !isnothing(MT.getdefault(x))
            throw(SBMLSupport("$(name) has a default value, but the ReactionSystem does \
                not store it, as ModelingToolkit drops the default values of variables \
                whose names contain ₊ (its namespace separator). Catalyst therefore cannot \
                simulate the model without a value for $(name) either. Use a name \
                without ₊, e.g. kp instead of k₊."))
        end
        if _is_array_element(_unwrap(x))
            array = _name(arguments(_unwrap(x))[1])
            throw(SBMLSupport("$(name) has no initial value. SBML models must define an \
                initial value for every species, variable and parameter, so give the \
                array $(array) default values, e.g. `$(array)[1:2] = [1.0, 2.0]` in \
                `@parameters` or `@species`."))
        end
        throw(SBMLSupport("$(name) has no initial value. SBML models must define an \
            initial value for every species, variable and parameter, so give $(name) a \
            default value, e.g. `@species $(name)(t) = 1.0` or \
            `@parameters $(name) = 1.0`."))
    end
    if ismissing(value)
        throw(SBMLSupport("$(_name(x)) has the initial value `missing`, i.e. it is solved \
            for when the model is initialized, which cannot be represented in SBML. Give \
            $(_name(x)) an initial value instead."))
    end
    value isa Real && return Float64(value)
    initial_assignments[id] = _to_math(value, ctx)
    return nothing
end
