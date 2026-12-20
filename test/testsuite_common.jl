#=
    Helpers for the SBML test-suite roundtrips: SBML -> SBMLImporter -> SBMLExporter ->
    SBMLImporter. Adapted from the SBMLImporter test-suite helpers, whose lists of
    unsupported test cases are copied to testsuite_support.jl
=#

using CSV, DataFrames, Downloads
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "testsuite_support.jl"))

const TESTSUITE_URL =
    "https://raw.githubusercontent.com/sbmlteam/sbml-test-suite/master/cases"

# Downloads are cached in the directory given by SBML_TESTSUITE_CACHE, if it is set
function download_string(url::String)::String
    cache_dir = get(ENV, "SBML_TESTSUITE_CACHE", "")
    isempty(cache_dir) && return String(take!(Downloads.download(url, IOBuffer())))
    path = joinpath(cache_dir, replace(url, TESTSUITE_URL * "/" => "", "/" => "_"))
    isfile(path) || write(path, String(take!(Downloads.download(url, IOBuffer()))))
    return read(path, String)
end

get_test_case(i::Integer)::String = lpad(string(i), 5, "0")

function get_case_url(test_case::String, suite::String)::String
    return "$(TESTSUITE_URL)/$(suite)/$(test_case)/$(test_case)"
end

# The model in the highest SBML level and version available
function get_sbml_string(test_case::String, suite::String)::String
    base_url = get_case_url(test_case, suite)
    for level_version in ["l3v2", "l3v1", "l2v5", "l2v4", "l2v3", "l2v2", "l2v1"]
        try
            return download_string("$(base_url)-sbml-$(level_version).xml")
        catch
            continue
        end
    end
    error("No SBML file found for test case $(test_case)")
end

function get_results(test_case::String, suite::String)::DataFrame
    results_str = download_string(get_case_url(test_case, suite) * "-results.csv")
    results = CSV.read(IOBuffer(results_str), DataFrame)
    rename!(results, Symbol.(replace.(string.(names(results)), " " => "")))
    return results
end

function get_time_points(results::DataFrame)::Vector{Float64}
    return Float64.("Time" in names(results) ? results[!, :Time] : results[!, :time])
end

# Settings for the semantic test-suite, which has a standard format
function read_semantic_settings(test_case::String)
    settings_str = download_string(get_case_url(test_case, "semantic") * "-settings.txt")
    settings = Dict{String, String}()
    for line in split(settings_str, '\n')
        occursin(':', line) || continue
        key, value = split(line, ':'; limit = 2)
        settings[strip(key)] = strip(value)
    end
    parse_list(x) = filter(!isempty, String.(replace.(split(x, ','), " " => "")))
    amount = parse_list(get(settings, "amount", ""))
    concentration = parse_list(get(settings, "concentration", ""))
    abstol = parse(Float64, settings["absolute"])
    reltol = parse(Float64, settings["relative"])
    return amount, concentration, abstol, reltol
end

has_events(cb)::Bool = !isempty(cb.continuous_callbacks) || !isempty(cb.discrete_callbacks)

function solve_imported(rn, cb, ts::Vector{Float64}, solver)
    sys = MT.mtkcompile(ode_model(rn))
    u0, ps = get_u0_map(rn), get_parameter_map(rn)
    prob = ODEProblem(sys, merge(Dict(u0), Dict(ps)), (0.0, maximum(ts)); jac = true)
    return solve(
        prob, solver; abstol = 1.0e-12, reltol = 1.0e-12, saveat = ts, callback = cb
    )
end

# Test that the solution of the imported model (sol1) equals that of the exported and
# re-imported model (sol2), for each unknown of the imported model
function test_same_solution(
        sol1, sol2, sbml_export::String, label; rtol = 1.0e-6, atol = 1.0e-8
    )::Nothing
    @test SciMLBase.successful_retcode(sol1)
    @test SciMLBase.successful_retcode(sol2)
    ids = get_sbml_ids(sbml_export)
    for x in unknowns(sol1.prob.f.sys)
        id = ids[string(Symbolics.getname(x))]
        v1, v2 = sol1[x], sol2[Symbol(id)]
        ok = all(abs.(v1 .- v2) .<= atol .+ rtol .* abs.(v1))
        ok || @info "Roundtrip mismatch $(label) $(x)" maximum(abs.(v1 .- v2))
        @test ok
    end
    return nothing
end

# Value of a species or parameter id in a solution, or nothing
function get_value(sol, id::String)
    sys = sol.prob.f.sys
    if any(x -> string(Symbolics.getname(x)) == id, MT.parameters(sys))
        return fill(sol.prob.ps[Symbol(id)], length(sol.t))
    end
    try
        return sol[Symbol(id)]
    catch
        return nothing
    end
end

#=
    Test the roundtrip solution against the test-suite reference results. Adapted from
    check_semantic_test_case in the SBMLImporter tests. The exported model has all species
    in amounts in a unit volume, but keeps the values of the first import (amounts or
    concentrations as in the original model), hence units are taken from the original
=#
function test_reference_results(test_case::String, sbml::String, sol)::Nothing
    results = get_results(test_case, "semantic")
    amount, concentration, abstol, reltol = read_semantic_settings(test_case)
    model_SBML = SBMLImporter.parse_SBML(
        sbml, false; model_as_string = true, inline_assignment_rules = false
    )
    libsbml_model = SBML.readSBMLFromString(sbml)
    for component in filter(x -> !(x in ["time", "Time"]), names(results))
        expected = Float64.(results[!, component])
        value = get_value(sol, component)
        if isnothing(value)
            @info "Reference component $(component) of $(test_case) not in the solution"
            @test !isnothing(value)
            continue
        end
        c = 1.0
        if haskey(libsbml_model.species, component) && component in [amount; concentration]
            compartment = libsbml_model.species[component].compartment
            unit = model_SBML.species[component].unit
            if unit == :Concentration && !(component in amount)
                c = 1.0
            else
                volume = get_value(sol, compartment)
                c = isnothing(volume) ? 1.0 : volume
            end
            if component in amount && unit == :Amount
                c = 1.0
            elseif component in amount
                c = 1 ./ c
            end
        end
        diff = abs.(value ./ c .- expected)
        ok = all(diff .<= abstol .+ reltol .* abs.(expected) .|| isnan.(expected))
        ok || @info "Reference mismatch $(test_case) $(component)" maximum(diff)
        @test ok
    end
    return nothing
end
