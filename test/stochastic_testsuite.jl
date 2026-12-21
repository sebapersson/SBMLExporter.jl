#=
    SBML stochastic test-suite roundtrip. Each test case is imported with SBMLImporter,
    exported, imported again, and simulated with SSA. The simulated mean and standard
    deviation are compared against the test-suite reference results, as in the
    SBMLImporter stochastic tests (from which the scoring is adapted). This tests that the
    exported kinetic laws give the same jump propensities. Events, which SBMLImporter
    imports as callbacks, are added to the imported ReactionSystem as Catalyst events
    before exporting (see testsuite_events.jl).

    A subset of the test cases can be run by setting TESTSUITE_CASES, e.g. to "1:10".
=#

include(joinpath(@__DIR__, "testsuite_common.jl"))
include(joinpath(@__DIR__, "testsuite_events.jl"))
using JumpProcesses, StableRNGs

# As the scores below are random, a correct simulator will occasionally fail a time point.
# As time points are correlated, a single excursion often spans a few consecutive time
# points, hence up to three failing time points per variable and score are allowed
const MAX_FAILING_TIME_POINTS = 3
const SEED = 1
# The skewed distribution of dsmts-001-03 (case 00003) makes the standard deviation test
# invalid for large t, as its normality assumption does not hold (DSMTS user guide)
const SD_TEST_NOT_APPLICABLE = ["00003"]

function read_stochastic_settings(test_case::String)
    url = get_case_url(test_case, "stochastic") * "-settings.txt"
    settings = Dict{String, String}()
    for line in split(download_string(url), '\n')
        occursin(':', line) || continue
        key, value = split(line, ':'; limit = 2)
        settings[strip(key)] = strip(value)
    end
    parse_list(x) = filter(!isempty, String.(strip.(split(x, ','))))
    parse_range(x) = parse.(Float64, split(replace(x, r"\(|\)| " => ""), ","))
    variables = replace.(parse_list(settings["variables"]), " " => "")
    output = parse_list(settings["output"])
    return variables, output, parse_range(settings["meanRange"]),
        parse_range(settings["sdRange"])
end

# Number of time points where the score is outside the range. If sigma is zero the
# simulated value must equal the expected value
function n_failing_time_points(score, x_sim, x_expected, sigma, range)::Int64
    n_failing = 0
    for i in eachindex(x_sim)
        if sigma[i] == 0
            n_failing += !isapprox(x_sim[i], x_expected[i]; atol = 1.0e-8)
            continue
        end
        n_failing += !(range[1] < score(x_sim[i], x_expected[i], sigma[i]) < range[2])
    end
    return n_failing
end

function test_stochastic_roundtrip(test_case::String; nsolve::Integer = 20000)::Nothing
    variables, output, mean_range, sd_range = read_stochastic_settings(test_case)
    results = get_results(test_case, "stochastic")
    ts = get_time_points(results)

    # Some test cases do not follow mass-action kinetics (as in the SBMLImporter tests)
    massaction = !(test_case in ["00011"])
    sbml = get_sbml_string(test_case, "stochastic")
    import_kwargs = (; model_as_string = true, inline_assignment_rules = false)
    rn1, cb1 = load_SBML(sbml; massaction, import_kwargs...)
    rn_export = rn1
    if has_events(cb1)
        rn_export, t0_triggers = add_sbml_events(rn1, sbml; import_kwargs...)
        check_t0_triggers(rn1, t0_triggers, maximum(ts))
    end
    sbml_export = write_SBML(rn_export)
    @test isempty(sbml_errors(sbml_export))
    rn, cb = load_SBML(sbml_export; massaction, import_kwargs...)
    @test has_events(cb) == has_events(cb1)

    u0, ps = get_u0_map(rn), get_parameter_map(rn)
    jprob = JumpProblem(rn, u0, (0.0, maximum(ts)), ps; save_positions = (false, false))
    sol = solve(
        EnsembleProblem(jprob), SSAStepper(), EnsembleSerial(); trajectories = nsolve,
        saveat = ts, callback = cb, rng = StableRNG(SEED)
    )
    sim_mean, sim_var = SciMLBase.EnsembleAnalysis.timepoint_meanvar(sol, ts)
    ids = get_sbml_ids(sbml_export)
    sys_unknowns = string.(Symbolics.getname.(unknowns(jprob.prob.f.sys)))
    for variable in variables
        i = findfirst(==(ids[variable]), sys_unknowns)
        mean, sd = sim_mean[i, :], sqrt.(sim_var[i, :])
        expected_mean = Float64.(results[!, variable * "-mean"])
        expected_sd = Float64.(results[!, variable * "-sd"])
        @testset "$(variable)" begin
            if variable * "-mean" in output
                z_score(x, mu, sigma) = sqrt(nsolve) * (x - mu) / sigma
                n_failing = n_failing_time_points(
                    z_score, mean, expected_mean, expected_sd, mean_range
                )
                @test n_failing ≤ MAX_FAILING_TIME_POINTS
            end
            if variable * "-sd" in output && !(test_case in SD_TEST_NOT_APPLICABLE)
                y_score(s, sigma, _) = sqrt(nsolve / 2) * (s^2 / sigma^2 - 1)
                n_failing = n_failing_time_points(
                    y_score, sd, expected_sd, expected_sd, sd_range
                )
                @test n_failing ≤ MAX_FAILING_TIME_POINTS
            end
        end
    end
    return nothing
end

cases_not_passing = reduce(vcat, values(get_stochastic_not_pass()))
@testset "Stochastic test-suite roundtrip" begin
    for i in eval(Meta.parse(get(ENV, "TESTSUITE_CASES", "1:39")))
        test_case = get_test_case(i)
        test_case in cases_not_passing && continue
        @info "Test case $(test_case)"
        @testset "$(test_case)" begin
            # Many simulations are needed for a good mean estimate (large amounts)
            nsolve = test_case == "00005" ? 70000 : 20000
            test_stochastic_roundtrip(test_case; nsolve)
        end
    end
end
