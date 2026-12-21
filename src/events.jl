#=
    Catalyst (ModelingToolkit) events are exported as SBML events. Every exported event
    must simulate as in Catalyst when imported (e.g. with SBMLImporter), otherwise an
    SBMLSupport error is thrown:

    - Continuous events: the condition lhs ~ rhs becomes the trigger lhs - rhs > 0 for
      `affect` (upcrossing) and lhs - rhs < 0 for `affect_neg` (downcrossing).
    - Discrete events at preset times [t1, t2] and with condition t == c become triggers
      time >= ti. Other discrete conditions are checked after every solver step in
      Catalyst, but only when switching from false to true in SBML, and are not supported.
    - Event assignments use pre-event values (Pre(x)), as in SBML.
=#

# Event that fires at a known time, used to detect interacting simultaneous events
struct TimedEvent
    time::Float64
    label::String
    reads::Set{Any}
    writes::Set{Any}
end

# Returns the SBML events, and the times of discrete events with the condition t == c
function _get_events(rn::ReactionSystem, ctx::ExportContext, taken::Set{String})
    subs = _get_assignment_subs(rn)
    model_unknowns = Set{Any}(_scalarize([species(rn); nonspecies(rn)]))
    events = Pair{Union{Nothing, String}, SBML.Event}[]
    timed_events = TimedEvent[]
    condition_times = Float64[]

    for (i, ev) in enumerate(MT.get_continuous_events(rn))
        label = "Continuous event $(i) ($(_event_string(ev)))"
        _check_init_final(ev, label)
        for cond in ev.conditions
            expr = _unwrap(cond.lhs - cond.rhs)
            time_only, time, upward = _get_event_time(expr, ctx, model_unknowns, label)
            affects = ((ev.affect, "gt", ""), (ev.affect_neg, "lt", "_neg"))
            for (affect, cmp, suffix) in affects
                isnothing(affect) && continue
                # As time increases, a time-only condition only crosses zero in one
                # direction, e.g. downwards for 5 ~ t
                time_only && (cmp == "gt") != upward && continue
                assignments, reads, writes = _get_event_assignments(
                    affect, label, ctx, subs, model_unknowns
                )
                math = SBML.MathApply(cmp, [_to_math(expr, ctx), SBML.MathVal(0)])
                id = _sanitize_id("E$(i)$(suffix)", taken)
                push!(events, id => _sbml_event(math, assignments))
                isnothing(time) && continue
                push!(timed_events, TimedEvent(time, label, reads, writes))
            end
        end
    end

    model_tstops = _get_model_tstops(rn, ctx)
    for (i, ev) in enumerate(MT.get_discrete_events(rn))
        label = "Discrete event $(i) ($(_event_string(ev)))"
        _check_init_final(ev, label)
        assignments, reads, writes = _get_event_assignments(
            ev.affect, label, ctx, subs, model_unknowns
        )
        times = _get_discrete_event_times(ev.conditions, ctx.t, model_unknowns, label)
        changed_parameters = sort([_name(x) for x in writes if !(x in model_unknowns)])
        for (j, time) in pairs(times)
            time_value = _eval_time(time, ctx)
            # Catalyst applies parameter changes of preset-time events at the start of
            # a simulation that starts at the event time, while SBML events cannot fire
            # at the start (t = 0)
            if ev.conditions isa AbstractVector && time_value == 0 &&
                    !isempty(changed_parameters)
                throw(SBMLSupport("$(label) fires at t = 0 and changes \
                    $(join(changed_parameters, ", ")). For simulations starting at \
                    t = 0, Catalyst applies these changes at the start of the simulation, \
                    while SBML events cannot fire at the start (time 0) of a simulation. \
                    Use the values after the event as initial values instead, or let the \
                    event fire after t = 0."))
            end
            if !(ev.conditions isa AbstractVector) && !(time_value in model_tstops)
                @warn "$(label) has the condition `t == $(time)`. In Catalyst, this event \
                    only fires if the solver steps to t = $(time), so simulations of the \
                    Catalyst model need `tstops = $(time)` (or the event can be written as \
                    `[$(time)] => ...`). In the exported SBML the event always fires, and \
                    SBMLImporter adds the stop time automatically."
            end
            math = SBML.MathApply("geq", [SBML.MathTime("time"), _to_math(time, ctx)])
            suffix = length(times) > 1 ? "_$(j)" : ""
            id = _sanitize_id("D$(i)$(suffix)", taken)
            push!(events, id => _sbml_event(math, assignments))
            isnothing(time_value) && continue
            push!(timed_events, TimedEvent(time_value, label, reads, writes))
            ev.conditions isa AbstractVector || push!(condition_times, time_value)
        end
    end
    _check_simultaneous_events(timed_events)
    return events, condition_times
end

function _sbml_event(math::SBML.Math, assignments::Vector{SBML.EventAssignment})
    trigger = SBML.Trigger(; persistent = true, initial_value = true, math)
    return SBML.Event(;
        use_values_from_trigger_time = true, trigger, event_assignments = assignments
    )
end

function _event_string(ev)::String
    affect = ev.affect isa MT.SymbolicAffect ? join(string.(ev.affect.affect), ", ") : "..."
    return "$(ev.conditions) => [$(affect)]"
end

function _check_init_final(ev, label::String)::Nothing
    for field in (:initialize, :finalize)
        hasproperty(ev, field) || continue
        isnothing(getproperty(ev, field)) && continue
        throw(SBMLSupport("$(label) has an `$(field)` affect, which cannot be \
            represented in SBML."))
    end
    return nothing
end

# X ~ Pre(X) only pins X, which is the SBML default
function _is_pin(eq)::Bool
    rhs = _unwrap(eq.rhs)
    return _is_pre(rhs) && isequal(only(arguments(rhs)), _unwrap(eq.lhs))
end

# Returns the event assignments, and the variables the assignments read and write (pins
# neither read nor change a value)
function _get_event_assignments(
        affect, label::String, ctx::ExportContext, subs::Dict{Any, Any},
        model_unknowns::Set{Any}
    )
    if !(affect isa MT.SymbolicAffect)
        throw(SBMLSupport("$(label) has a functional or imperative affect \
            ($(typeof(affect))). Only symbolic affects (equations such as \
            `X ~ Pre(X) + 1`, or `X => X + 1` in the DSL) can be exported to SBML."))
    end
    eqs = affect.affect
    writes = Set{Any}(_unwrap(eq.lhs) for eq in eqs)
    for x in writes
        if !_is_variable(x) || haskey(subs, x) || !haskey(ctx.ids, x)
            throw(SBMLSupport("$(label) assigns $(x), but events can only assign \
                species, variables with a differential equation, or discrete \
                parameters."))
        end
    end
    # ModelingToolkit ignores event assignments to parameters that are not discrete
    # (time-dependent) parameters, while SBML events change them
    for eq in eqs
        x = _unwrap(eq.lhs)
        (x in model_unknowns || _is_time_dependent(x) || _is_pin(eq)) && continue
        throw(SBMLSupport("$(label) assigns the parameter $(_name(x)), which is not a \
            discrete parameter. When simulating the Catalyst model, the event does not \
            change $(_name(x)), while the SBML event would. Declare $(_name(x)) as a \
            discrete parameter, e.g. `@discretes $(_name(x))(t)` (when creating the event \
            with SymbolicDiscreteCallback, also pass `discrete_parameters = \
            [$(_name(x))]`)."))
    end

    reads = Set{Any}()
    for eq in eqs
        rhs = _expand(eq.rhs, subs)
        _is_pin(eq) || union!(reads, _get_vars(rhs))
        # Non-Pre values are values after the event in ModelingToolkit, but in SBML all
        # assignments use values from before the event
        post = intersect(_get_vars(rhs; include_pre = false), writes)
        isempty(post) && continue
        x = _name(first(post))
        throw(SBMLSupport("In $(label), the assignment $(eq) uses the value of $(x) after \
            the event, as $(x) is not wrapped in Pre and is also assigned by the event. In \
            SBML, event assignments use values from before the event. Use Pre($(x)) to \
            refer to the value before the event."))
    end
    _check_event_observables(writes, label, subs, model_unknowns)

    assignments = SBML.EventAssignment[]
    for eq in filter(!_is_pin, eqs)
        variable = ctx.ids[_unwrap(eq.lhs)]
        push!(assignments, SBML.EventAssignment(; variable, math = _to_math(eq.rhs, ctx)))
    end
    changes = Set{Any}(_unwrap(eq.lhs) for eq in eqs if !_is_pin(eq))
    return assignments, reads, changes
end

# ModelingToolkit adds observed (and x ~ f) equations to the event affect, and any unknown
# not assigned by the event may change to satisfy them, while in SBML they do not change
function _check_event_observables(
        writes::Set{Any}, label::String, subs::Dict{Any, Any}, model_unknowns::Set{Any}
    )::Nothing
    for (lhs, rhs) in subs
        xs = _get_vars(_expand(rhs, subs))
        any(in(writes), xs) || continue
        free = sort([_name(x) for x in xs if x in model_unknowns && !(x in writes)])
        isempty(free) && continue
        assigned = sort([_name(x) for x in xs if x in writes])
        fix = join(["$(x) ~ Pre($(x))" for x in free], ", ")
        fix_dsl = join(["$(x) => $(x)" for x in free], ", ")
        free_str = join(free, ", ")
        throw(SBMLSupport("$(label) assigns $(join(assigned, ", ")), which appears \
            together with $(free_str) in `$(lhs) ~ $(rhs)`. When simulating the Catalyst \
            model, ModelingToolkit can change $(free_str) at this event to satisfy this \
            equation, while in SBML they keep their values. To keep the values, add \
            `$(fix)` to the event affect (`$(fix_dsl)` in the DSL)."))
    end
    return nothing
end

# Continuous events with a time-only condition fire at a known time. Returns whether the
# condition only depends on time, the event time if it can be evaluated, and whether the
# condition crosses zero upwards as time increases
function _get_event_time(expr, ctx::ExportContext, model_unknowns::Set{Any}, label)
    xs = _get_vars(expr)
    any(in(model_unknowns), xs) && return false, nothing, true
    a, b, islinear = Symbolics.linear_expansion(expr, ctx.t)
    a, b = _unwrap(a), _unwrap(b)
    if !islinear || isequal(a, 0) || !isempty(_get_vars(a))
        throw(SBMLSupport("$(label) has a condition that only depends on time, but is not \
            linear in time. Such events can only be exported if the event time can be \
            solved for, as in `t ~ c`."))
    end
    return true, _eval_time(_unwrap(-b / a), ctx), a > 0
end

function _get_discrete_event_times(conditions, t, model_unknowns::Set{Any}, label)
    if conditions isa AbstractVector
        if !all(c -> _unwrap(c) isa Real, conditions)
            throw(SBMLSupport("$(label) has non-numeric preset event times."))
        end
        return Any[_unwrap(c) for c in conditions]
    end
    if conditions isa Real
        throw(SBMLSupport("$(label) is periodic, which is not supported. Write it with \
            preset times, e.g. `[1.0, 2.0, 3.0] => ...`."))
    end
    c = _unwrap(conditions)
    if iscall(c) && operation(c) === (==)
        lhs, rhs = arguments(c)
        time = isequal(_unwrap(lhs), t) ? _unwrap(rhs) :
            isequal(_unwrap(rhs), t) ? _unwrap(lhs) : nothing
        if !isnothing(time) && !any(in(model_unknowns), _get_vars(time)) &&
                !isequal(time, t)
            return Any[time]
        end
    end
    throw(SBMLSupport("$(label) has the condition $(c). Catalyst checks discrete event \
        conditions after every solver step and fires the event each time it holds, \
        whereas SBML events fire once when the condition becomes true, so the simulations \
        would differ. Only conditions on the form `t == c` and preset times \
        (`[t1, t2] => ...`) are supported. For conditions on species, use a continuous \
        event (e.g. `[X ~ 2.0] => ...`)."))
end

# Numeric value of a time expression given parameter values, or nothing
function _eval_time(time, ctx::ExportContext)::Union{Nothing, Float64}
    time = _unwrap(time)
    time isa Real && return Float64(time)
    values = ctx.defaults
    for _ in 1:(length(values) + 1)
        time = _unwrap(Symbolics.substitute(time, values))
        time isa Real && return Float64(time)
    end
    return nothing
end

function _get_model_tstops(rn::ReactionSystem, ctx::ExportContext)::Vector{Float64}
    :tstops in fieldnames(typeof(rn)) || return Float64[]
    tstops = Float64[]
    for ts in MT.get_tstops(rn)
        value = _eval_time(ts, ctx)
        isnothing(value) || push!(tstops, value)
    end
    return tstops
end

# SBML does not define the order of simultaneous events without priorities, while
# Catalyst applies them in the order they are given. Simultaneous events that change the
# same variables, or variables the other event reads, can therefore not be exported
function _check_simultaneous_events(timed_events::Vector{TimedEvent})::Nothing
    for (i, ev1) in pairs(timed_events), ev2 in timed_events[(i + 1):end]
        ev1.label == ev2.label && continue
        ev1.time == ev2.time || continue
        isempty(intersect(ev1.writes, union(ev2.reads, ev2.writes))) &&
            isempty(intersect(ev2.writes, ev1.reads)) && continue
        throw(SBMLSupport("$(ev1.label) and $(ev2.label) both fire at t = $(ev1.time) \
            and change variables the other event uses. Catalyst applies them in the order \
            they are given, whereas the order is undefined for SBML events. Merge them \
            into one event."))
    end
    return nothing
end
