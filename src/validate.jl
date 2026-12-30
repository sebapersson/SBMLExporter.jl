"""
    validate_SBML(rn::ReactionSystem, tspan, alg = nothing; kwargs...)::Bool

Check that the SBML export of `rn` is a valid SBML model which, once imported with
[SBMLImporter.jl](https://github.com/sebapersson/SBMLImporter.jl), simulates as `rn`.

`rn` is exported as with [`write_SBML`](@ref), and the following is checked:

1. The SBML model passes the libSBML consistency check.
2. The ODE solutions of `rn` and of the imported model over the time span `tspan`, computed
   with the ODE solver `alg`, agree for every species, variable and observable.
3. Every reaction of the imported model has the same net stoichiometry, ODE rate law and
   jump propensity as the corresponding reaction of `rn`, compared along the ODE solution
   (until the solutions of the two models differ). Stochastic (jump and SDE) simulations of
   the imported model therefore also agree with those of `rn`.

Returns `true` if all checks pass, otherwise `false` together with a warning that lists what
differs. As for `write_SBML`, an `SBMLSupport` error is thrown if `rn` cannot be exported.

!!! note
    Simulations require an ODE solver. If `alg` is not provided, the default ODE solver is
    used, which requires OrdinaryDiffEqDefault.jl (or DifferentialEquations.jl) to be
    loaded.

A discrete event with the condition `t == c` only fires in a Catalyst simulation that
stops at `t = c` (see the [supported features](@ref support) page). Therefore, `c` is added
to the `tstops` when simulating `rn`.

## Keyword arguments
- `abstol::Real = 1e-10`, `reltol::Real = 1e-10`: Absolute and relative tolerances of the
  ODE solver.
- `atol::Real = 1e-8`, `rtol::Real = 1e-6`: Absolute and relative tolerances for comparing
  values between the two models.
- `import_kwargs...`: Other keyword arguments are passed to `SBMLImporter.load_SBML`, to
  validate the model as it is imported with these settings. For example, with
  `massaction = true`, SBMLImporter imports `=>` reactions whose rate is a mass action jump
  propensity (e.g. `k*X*(X-1)/2, 2X => Y`) as mass action reactions, which changes their ODE
  rate law. Further, `ifelse` conditions that SBMLImporter cannot solve for the time of
  (e.g. `sin(t) > 0.5`) can only be imported with `ifelse_to_callback = false`.

## Example
```julia
using Catalyst, SBMLExporter, OrdinaryDiffEqDefault
rn = @reaction_network begin
    @parameters k1 = 1.0 k2 = 0.5
    @species X(t) = 2.0 Y(t) = 0.0
    k1, 2X --> Y
    k2, Y --> 0
end
validate_SBML(rn, (0.0, 10.0))
```
"""
function validate_SBML(
        rn::ReactionSystem, tspan, alg = nothing; abstol::Real = 1.0e-10,
        reltol::Real = 1.0e-10, atol::Real = 1.0e-8, rtol::Real = 1.0e-6, import_kwargs...
    )::Bool
    model, info = _export_model(rn)
    sbml = _sbml_string(model)
    mismatches = ["libSBML consistency check: $(err)" for err in _sbml_errors(sbml)]
    imported = try
        SBMLImporter.load_SBML(sbml; import_kwargs..., model_as_string = true)
    catch err
        err isa InterruptException && rethrow()
        push!(mismatches, "SBMLImporter cannot import the model: \
            $(sprint(showerror, err)). Keyword arguments for `load_SBML` (e.g. \
            `ifelse_to_callback = false`) can be passed to `validate_SBML`.")
        nothing
    end
    if !isnothing(imported)
        rn_imp, cb = imported
        tspan = (Float64(tspan[1]), Float64(tspan[2]))
        _compare_simulations!(
            mismatches, rn, info, rn_imp, cb, tspan, alg, abstol, reltol, atol, rtol
        )
    end
    isempty(mismatches) && return true
    @warn "The SBML export of the model does not pass validation:\n" *
        join("- " .* mismatches, "\n")
    return false
end

function _compare_simulations!(
        mismatches::Vector{String}, rn::ReactionSystem, info::ExportInfo,
        rn_imp::ReactionSystem, cb, tspan::Tuple{Float64, Float64}, alg, abstol::Real,
        reltol::Real, atol::Real, rtol::Real
    )::Nothing
    ts = _comparison_times(tspan)
    sol = _solve_catalyst(rn, info, tspan, alg; abstol, reltol, saveat = ts)
    sol_imp = _solve_imported(rn_imp, cb, tspan, alg; abstol, reltol, saveat = ts)
    for (sol_i, label) in ((sol, "Catalyst model"), (sol_imp, "imported model"))
        SciMLBase.successful_retcode(sol_i) && continue
        push!(mismatches, "The ODE simulation of the $(label) failed (retcode \
            $(sol_i.retcode)).")
    end
    SciMLBase.successful_retcode(sol) && SciMLBase.successful_retcode(sol_imp) ||
        return nothing
    n = _compare_variables!(mismatches, sol, sol_imp, rn_imp, info, ts, atol, rtol)
    # Reactions are compared where the models are in the same state, which is until the
    # solutions differ
    n > 0 || return nothing
    _compare_reactions!(mismatches, sol, sol_imp, rn_imp, info, ts[1:n], atol, rtol)
    return nothing
end

_solve(prob, ::Nothing; kwargs...) = SciMLBase.solve(prob; kwargs...)
_solve(prob, alg; kwargs...) = SciMLBase.solve(prob, alg; kwargs...)

function _solve_catalyst(rn::ReactionSystem, info::ExportInfo, tspan, alg; kwargs...)
    # Values file parsers, such as SBMLImporter, store as metadata. Other values are the
    # default values of the model
    u0 = something(Catalyst.get_u0_map(rn), [])
    ps = something(Catalyst.get_parameter_map(rn), [])
    # mtkcompile is needed for models with x ~ f equations, but fails for models with
    # boundary condition species without equations (which are constant)
    mtkcompile = !isempty(_get_rule_targets(info.rn))
    prob = SciMLBase.ODEProblem(info.rn, u0, tspan, ps; mtkcompile)
    return _solve(prob, alg; tstops = info.event_times, kwargs...)
end

function _solve_imported(rn_imp::ReactionSystem, cb, tspan, alg; kwargs...)
    sys = MT.mtkcompile(Catalyst.ode_model(rn_imp))
    op = merge(Dict(Catalyst.get_u0_map(rn_imp)), Dict(Catalyst.get_parameter_map(rn_imp)))
    prob = SciMLBase.ODEProblem(sys, op, tspan)
    return _solve(prob, alg; callback = cb, kwargs...)
end

# Time points where the simulations are compared. Solutions are saved twice at event times,
# before and after the event, but SBMLImporter callbacks do not save the value after the
# event. The time points therefore avoid round numbers, where events often fire
function _comparison_times(tspan::Tuple{Float64, Float64})::Vector{Float64}
    t0, tf = tspan
    return [t0; [t0 + (tf - t0) * (i + 0.5137) / 101 for i in 0:100]]
end

# Returns the number of time points, from the start, where the solutions are equal
function _compare_variables!(
        mismatches::Vector{String}, sol, sol_imp, rn_imp::ReactionSystem, info::ExportInfo,
        ts::Vector{Float64}, atol::Real, rtol::Real
    )::Int64
    rn = info.rn
    observables = [_unwrap(eq.lhs) for eq in MT.get_observed(rn)]
    xs = [_scalarize([species(rn); nonspecies(rn)]); observables]
    xs_imp = [getproperty(rn_imp, Symbol(info.ids[x])) for x in xs]
    labels = [_name(x) for x in xs]
    v, v_imp = _values(sol, xs, ts), _values(sol_imp, xs_imp, ts)
    errors = _compare!(mismatches, labels, v, v_imp, ts, atol, rtol)
    first_different = findfirst(k -> !all(≤(1), errors[:, k]), eachindex(ts))
    return isnothing(first_different) ? length(ts) : first_different - 1
end

# Reactions are matched by their SBML ids, which SBMLImporter stores as reaction metadata
function _compare_reactions!(
        mismatches::Vector{String}, sol, sol_imp, rn_imp::ReactionSystem, info::ExportInfo,
        ts::Vector{Float64}, atol::Real, rtol::Real
    )::Nothing
    rn = info.rn
    combinatoric = Symbolics.unwrap(Catalyst.get_combinatoric_ratelaws(rn))
    combinatoric_imp = Symbolics.unwrap(Catalyst.get_combinatoric_ratelaws(rn_imp))
    imported = Dict{String, Any}()
    for rx in reactions(rn_imp)
        Catalyst.hasmetadata(rx, :id) || continue
        imported[Catalyst.getmetadata(rx, :id)] = rx
    end
    names = Dict(id => _name(x) for (x, id) in info.ids)

    labels, xs, xs_imp = String[], Any[], Any[]
    for (i, rx) in enumerate(reactions(rn))
        stoich = _net_stoichiometry(rx, x -> info.ids[_unwrap(x)])
        rx_imp = get(imported, info.reaction_ids[i], nothing)
        # SBMLImporter does not import reactions that only change boundary condition species
        if isnothing(rx_imp)
            isempty(stoich) && continue
            push!(mismatches, "Reaction $(rx) is not in the imported model.")
            continue
        end
        stoich_imp = _net_stoichiometry(rx_imp, _name)
        if !issetequal(keys(stoich), keys(stoich_imp))
            changed = join(sort([names[id] for id in keys(stoich)]), ", ")
            changed_imp = join(sort(collect(keys(stoich_imp))), ", ")
            push!(mismatches, "Reaction $(rx) changes $(changed), while the imported \
                reaction $(rx_imp) changes $(changed_imp).")
            continue
        end
        for id in sort(collect(keys(stoich)))
            push!(labels, "The net stoichiometry of $(names[id]) in reaction $(rx)")
            push!(xs, stoich[id])
            push!(xs_imp, stoich_imp[id])
        end
        push!(labels, "The ODE rate law of reaction $(rx)")
        push!(xs, oderatelaw(rx; combinatoric_ratelaw = combinatoric))
        push!(xs_imp, oderatelaw(rx_imp; combinatoric_ratelaw = combinatoric_imp))
        _has_jump_propensity(rx) || continue
        push!(labels, "The jump propensity of reaction $(rx)")
        push!(xs, Catalyst.jumpratelaw(rx; combinatoric_ratelaw = combinatoric))
        push!(xs_imp, Catalyst.jumpratelaw(rx_imp; combinatoric_ratelaw = combinatoric_imp))
    end
    v, v_imp = _values(sol, xs, ts), _values(sol_imp, xs_imp, ts)
    _compare!(mismatches, labels, v, v_imp, ts, atol, rtol)
    return nothing
end

# Net stoichiometry of each species the reaction changes, keyed by name(species). Reactions
# do not change boundary condition and constant species
function _net_stoichiometry(rx, name::Function)::Dict{String, Any}
    out = Dict{String, Any}()
    for (x, n) in rx.netstoich
        (_is_boundary(x) || _is_zero(n)) && continue
        out[name(x)] = _unwrap(n)
    end
    return out
end

# Catalyst has no jump propensity for symbolic substrate stoichiometries of non-integer type
function _has_jump_propensity(rx)::Bool
    rx.only_use_rate && return true
    return all(rx.substoich) do n
        n = _unwrap(n)
        return n isa Number || Symbolics.symtype(n) <: Integer
    end
end

# Values of the expressions xs (numbers, or expressions of the model variables, parameters
# and time) at the time points ts of the solution sol. Row j holds the values of xs[j]
function _values(sol, xs::Vector, ts::Vector{Float64})::Matrix{Float64}
    xs = Any[_unwrap(x) for x in xs]
    out = zeros(length(xs), length(ts))
    symbolic = findall(x -> !(x isa Number), xs)
    for j in setdiff(eachindex(xs), symbolic)
        out[j, :] .= xs[j]
    end
    isempty(symbolic) && return out
    # Expressions are evaluated together with an unknown, so that expressions of parameters
    # (and discretes) only are also evaluated at the solution time points
    us = MT.unknowns(sol.prob.f.sys)
    extra = isempty(us) ? Any[] : Any[first(us)]
    getter = SII.getsym(sol, [xs[symbolic]; extra])
    for (k, t) in pairs(ts)
        # If the solution is saved twice at t (at an event), the value after the event
        i = findlast(==(t), sol.t)
        out[symbolic, k] .= getter(sol, i)[1:length(symbolic)]
    end
    return out
end

# Adds a mismatch for each row of v (values of the Catalyst model) that differs from v_imp
# (values of the imported model). Returns the errors, which are at most one for equal values
function _compare!(
        mismatches::Vector{String}, labels::Vector{String}, v::Matrix{Float64},
        v_imp::Matrix{Float64}, ts::Vector{Float64}, atol::Real, rtol::Real
    )::Matrix{Float64}
    errors = map((a, b) -> _error(a, b, atol, rtol), v, v_imp)
    for (j, label) in pairs(labels)
        k = argmax(errors[j, :])
        errors[j, k] ≤ 1 && continue
        t = round(ts[k]; sigdigits = 4)
        push!(mismatches, "$(label) differs, e.g. at t = $(t) it is $(v[j, k]) for the \
            Catalyst model and $(v_imp[j, k]) for the imported model.")
    end
    return errors
end

# A NaN error (from NaN values) is larger than any number for argmax
_error(a, b, atol, rtol) = isequal(a, b) ? 0.0 : abs(a - b) / (atol + rtol * abs(a))

# Errors (not warnings, e.g. on missing units) from the libSBML consistency check
function _sbml_errors(sbml::String)::Vector{String}
    errors = String[]
    check = doc -> begin
        ccall(SBML.sbml(:SBMLDocument_checkConsistency), Cuint, (SBML.VPtr,), doc)
        n = ccall(SBML.sbml(:SBMLDocument_getNumErrors), Cuint, (SBML.VPtr,), doc)
        for i in 1:n
            err = ccall(
                SBML.sbml(:SBMLDocument_getError), SBML.VPtr, (SBML.VPtr, Cuint), doc,
                i - 1
            )
            severity = SBML.get_string(err, :XMLError_getSeverityAsString)
            severity in ("Error", "Fatal") || continue
            push!(errors, strip(SBML.get_string(err, :XMLError_getMessage)))
        end
    end
    SBML.readSBMLFromString(sbml, check)
    return errors
end
