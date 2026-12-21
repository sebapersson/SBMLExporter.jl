using Catalyst, OrdinaryDiffEqRosenbrock, SBML, SBMLExporter, SBMLImporter, Test
import ModelingToolkitBase as MT
import SciMLBase
import Symbolics

const SOLVER_TOLERANCES = (abstol = 1.0e-10, reltol = 1.0e-10)

# Errors (not warnings, e.g. on missing units) from the libsbml consistency check
sbml_errors(sbml::String)::Vector{String} = SBMLExporter._sbml_errors(sbml)

# SBML id of each exported species, variable and parameter, keyed by Catalyst name
function get_sbml_ids(sbml::String)::Dict{String, String}
    model = SBML.readSBMLFromString(sbml)
    ids = Dict{String, String}()
    for (id, x) in [collect(model.species); collect(model.parameters)]
        ids[x.name] = id
    end
    return ids
end

function solve_catalyst(rn, tspan, saveat; tstops = Float64[])
    # mtkcompile is needed for models with x ~ f equations
    prob = ODEProblem(rn, [], tspan, []; mtkcompile = true)
    return solve(prob, Rodas5P(); SOLVER_TOLERANCES..., saveat, tstops)
end

function solve_sbml(sbml::String, tspan, saveat; import_kwargs...)
    rn, cb = load_SBML(sbml; model_as_string = true, import_kwargs...)
    sys = MT.mtkcompile(ode_model(rn))
    u0, ps = get_u0_map(rn), get_parameter_map(rn)
    prob = ODEProblem(sys, merge(Dict(u0), Dict(ps)), tspan)
    sol = solve(prob, Rodas5P(); SOLVER_TOLERANCES..., saveat, callback = cb)
    return rn, sol
end

# Value at each t in ts. Event times are avoided in ts, as SBMLImporter callbacks do not
# save the post-event value at the event time
_values_at(sol, ts, x) = [sol[x][findlast(==(t), sol.t)] for t in ts]

"""
    test_roundtrip(rn; tspan, tstops, rtol, atol, import_kwargs...)

Export `rn`, check the SBML with libsbml, import it with SBMLImporter (keyword arguments
`import_kwargs` are passed to `load_SBML`), and test that the ODE solution of every unknown
and observable equals that of `rn`. `validate_SBML`, which checks the same (and the
reactions) with its own implementation, must agree.
"""
function test_roundtrip(
        rn; tspan = (0.0, 10.0), tstops = Float64[], rtol = 1.0e-6, atol = 1.0e-8,
        import_kwargs...
    )::Nothing
    sbml = write_SBML(rn)
    @test isempty(sbml_errors(sbml))
    ts = [tspan[1]; collect((tspan[1] + 0.0137):0.2531:tspan[2])]
    sol = solve_catalyst(rn, tspan, ts; tstops)
    rn_imp, sol_imp = solve_sbml(sbml, tspan, ts; import_kwargs...)
    @test SciMLBase.successful_retcode(sol)
    @test SciMLBase.successful_retcode(sol_imp)

    ids = get_sbml_ids(sbml)
    xs = [unknowns(rn); [eq.lhs for eq in MT.observed(rn)]]
    for x in xs
        id = ids[SBMLExporter._name(x)]
        x_imp = getproperty(rn_imp, Symbol(id))
        v1, v2 = _values_at(sol, ts, x), _values_at(sol_imp, ts, x_imp)
        err = maximum(abs.(v1 .- v2) ./ (atol .+ rtol .* abs.(v1)))
        if !(err ≤ 1)
            @info "Roundtrip mismatch for $(x)" err v1 v2
        end
        @test err ≤ 1
    end
    @test validate_SBML(rn, tspan, Rodas5P(); rtol, atol, import_kwargs...)
    return nothing
end
