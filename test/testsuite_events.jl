#=
    SBMLImporter returns events as callbacks and not as part of the ReactionSystem. To
    roundtrip test cases with events, the events SBMLImporter parses are added to the
    imported ReactionSystem as Catalyst events, with the semantics of the SBMLImporter
    callbacks:

    - A trigger a ≥ b (or a > b) fires when a - b crosses zero upwards, and a ≤ b (or a < b)
      when it crosses zero downwards. Triggers that only depend on time and parameters
      become continuous events in time, which the exporter writes as time triggers.
    - Event assignments use values from before the event (Pre), and all other unknowns
      keep their values (as in SBML).

    Reaction ids, rateOf and species references in events are replaced by SBMLImporter when
    parsing. Events that cannot be represented in Catalyst throw an EventConversionError,
    e.g. events assigning a parameter, or events that fire at the start of the simulation.
=#

struct EventConversionError <: Exception
    msg::String
end

# Whether the trigger fires when crossing upwards
const TRIGGER_OPERATORS = Dict(
    :≥ => true, :> => true, :>= => true, :≤ => false, :< => false, :<= => false,
)

function add_sbml_events(rn, sbml::String; import_kwargs...)
    model_SBML = SBMLImporter.parse_SBML(sbml, false; import_kwargs...)
    t = SBMLExporter._unwrap(Catalyst.get_iv(rn))
    # Unknowns given by x ~ f equations are observables
    subs = SBMLExporter._get_assignment_subs(rn)
    model_unknowns = filter(u -> !haskey(subs, u), SBMLExporter._unwrap.(unknowns(rn)))
    vars = Dict{Symbol, Any}(:t => t)
    for x in [unknowns(rn); parameters(rn)]
        vars[Symbolics.tosymbol(x; escape = false)] = SBMLExporter._unwrap(x)
    end
    events, t0_triggers = MT.SymbolicContinuousCallback[], Any[]
    for event in values(model_SBML.events)
        callback, trigger = _get_event(event, vars, model_unknowns, subs, t)
        push!(events, callback)
        # Fires at the start of the simulation if the trigger then holds
        event.trigger_initial_value || push!(t0_triggers, trigger)
    end
    return (Catalyst.Setfield.@set rn.continuous_events = events), t0_triggers
end

# Catalyst events cannot fire at the start of the simulation
function check_t0_triggers(rn, t0_triggers, tmax::Float64)::Nothing
    isempty(t0_triggers) && return nothing
    sys = MT.mtkcompile(ode_model(rn))
    u0, ps = get_u0_map(rn), get_parameter_map(rn)
    prob = ODEProblem(sys, merge(Dict(u0), Dict(ps)), (0.0, tmax))
    integrator = SciMLBase.init(prob, Rodas4P())
    for trigger in t0_triggers
        SciMLBase.SymbolicIndexingInterface.getsym(integrator, trigger)(integrator) < 0 &&
            continue
        throw(EventConversionError("The trigger $(trigger) ≥ 0 holds at the start of \
            the simulation, and the event has initialValue = false"))
    end
    return nothing
end

function _get_event(event, vars, model_unknowns, subs, t)
    if event.is_ifelse
        throw(EventConversionError("$(event.name) is a piecewise expression that \
            SBMLImporter imports as a callback (ifelse_to_callback = true)"))
    end
    # SBMLImporter has already replaced reaction ids (with the kinetic law), rateOf (with
    # the rate expression) and species reference ids (with the stoichiometry)
    trigger = Meta.parse(event.trigger)
    if !(
            Meta.isexpr(trigger, :call) && length(trigger.args) == 3 &&
                haskey(TRIGGER_OPERATORS, trigger.args[1])
        )
        throw(EventConversionError("$(event.name) has the trigger $(event.trigger)"))
    end
    a, b = _to_symbolic(trigger.args[2], vars), _to_symbolic(trigger.args[3], vars)
    condition = TRIGGER_OPERATORS[trigger.args[1]] ? a ~ b : b ~ a

    pre = Dict(u => MT.Pre(u) for u in model_unknowns)
    affect = MT.Equation[]
    for formula in event.formulas
        assignment = Meta.parse(replace(formula, "integrator.t" => "t"))
        lhs = get(vars, assignment.args[1], nothing)
        if !any(isequal(lhs), model_unknowns)
            throw(EventConversionError("$(event.name) assigns $(assignment.args[1]), \
                which is not a species or a variable with a rate rule"))
        end
        rhs = SBMLExporter._expand(_to_symbolic(assignment.args[2], vars), subs)
        push!(affect, lhs ~ Symbolics.substitute(rhs, pre))
    end
    # Unknowns not assigned keep their values, also when they appear in an observable
    # together with an assigned unknown
    for u in model_unknowns
        any(eq -> isequal(eq.lhs, u), affect) && continue
        push!(affect, u ~ MT.Pre(u))
    end
    callback = MT.SymbolicContinuousCallback(
        [condition], affect; affect_neg = nothing, iv = t
    )
    return callback, condition.lhs - condition.rhs
end

function _to_symbolic(ex, vars::Dict{Symbol, Any})
    ex isa Number && return ex
    if ex isa Symbol
        haskey(vars, ex) && return vars[ex]
        ex in (:π, :pi) && return π
        throw(EventConversionError("Unknown identifier $(ex)"))
    end
    if Meta.isexpr(ex, :call)
        f = Core.eval(SBMLImporter, ex.args[1])
        return f([_to_symbolic(arg, vars) for arg in ex.args[2:end]]...)
    end
    throw(EventConversionError("Cannot convert $(ex)"))
end
