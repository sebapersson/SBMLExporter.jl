# Non-reaction equations become SBML rules:
# - D(x) ~ f  ->  rate rule for x
# - x ~ f     ->  assignment rule for x, if x does not appear in f
# Observables become assignment rules. Algebraic equations are not supported
function _get_rules(rn::ReactionSystem, ctx::ExportContext)::Vector{SBML.Rule}
    rules = SBML.Rule[]
    for eq in nonreactions(rn)
        lhs, rhs = _unwrap(eq.lhs), _unwrap(eq.rhs)
        # Catalyst only allows differential equations for non-species and boundary species
        if _is_differential(lhs)
            x = only(arguments(lhs))
            push!(rules, SBML.RateRule(ctx.ids[x], _to_math(rhs, ctx)))
        elseif _is_assignment(lhs, rhs, rn)
            push!(rules, SBML.AssignmentRule(ctx.ids[lhs], _to_math(rhs, ctx)))
        else
            throw(SBMLSupport("The equation $eq is algebraic, and algebraic equations \
                (SBML algebraic rules) are not supported. Equations must be on the form \
                `D(x) ~ f` (rate rule) or `x ~ f` where x is a non-species variable that \
                does not appear in f (assignment rule)."))
        end
    end
    for eq in MT.get_observed(rn)
        id = ctx.ids[Symbolics.unwrap(eq.lhs)]
        push!(rules, SBML.AssignmentRule(id, _to_math(eq.rhs, ctx)))
    end
    return rules
end

function _is_assignment(lhs, rhs, rn::ReactionSystem)::Bool
    _is_variable(lhs) || return false
    any(isequal(lhs), Symbolics.unwrap.(nonspecies(rn))) || return false
    return !(lhs in _get_vars(rhs))
end

# Variables that are the target of assignment rules (x ~ f)
function _get_rule_targets(rn::ReactionSystem)::Set{Any}
    targets = Set{Any}()
    for eq in nonreactions(rn)
        lhs, rhs = _unwrap(eq.lhs), _unwrap(eq.rhs)
        _is_assignment(lhs, rhs, rn) && push!(targets, lhs)
    end
    return targets
end

# Assignment-type equations (x ~ f and observables), used to express variables in terms
# of unknowns and parameters
function _get_assignment_subs(rn::ReactionSystem)::Dict{Any, Any}
    subs = Dict{Any, Any}()
    for eq in nonreactions(rn)
        lhs, rhs = _unwrap(eq.lhs), _unwrap(eq.rhs)
        _is_assignment(lhs, rhs, rn) && (subs[lhs] = rhs)
    end
    for eq in MT.get_observed(rn)
        subs[_unwrap(eq.lhs)] = _unwrap(eq.rhs)
    end
    return subs
end

# A variable without a differential or assignment equation makes the model unbalanced
# (more unknowns than equations), so Catalyst cannot simulate it, while in SBML it would
# keep its initial value
function _check_variable_equations(rn::ReactionSystem)::Nothing
    targets = _get_rule_targets(rn)
    for eq in nonreactions(rn)
        lhs = _unwrap(eq.lhs)
        _is_differential(lhs) && push!(targets, _unwrap(only(arguments(lhs))))
    end
    for v in _scalarize(nonspecies(rn))
        v in targets && continue
        x = _name(v)
        throw(SBMLSupport("The variable $(x) has no equation, neither `D($(x)) ~ f` nor \
            `$(x) ~ f`. The model therefore has more unknowns than equations and cannot be \
            simulated. If $(x) is constant, declare it as a parameter \
            (`@parameters $(x)`)."))
    end
    return nothing
end
