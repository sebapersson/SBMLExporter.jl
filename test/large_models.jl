#=
    Models copied from the SBMLImporter tests (test/Models): large, published, and kinetic
    law parameter models. Each model is imported with SBMLImporter, exported, and imported
    again. Tested are the export time for large models, that the jump rate laws are
    preserved (mass-action jumps of egfr_net), and for the other models that the roundtrip
    ODE solution equals the import solution.
=#

include(joinpath(@__DIR__, "testsuite_common.jl"))
include(joinpath(@__DIR__, "testsuite_events.jl"))
using JumpProcesses
using OrdinaryDiffEqBDF: FBDF

const MODELS_DIR = joinpath(@__DIR__, "Models")

function test_large_export(file::String, time_limit::Real; import_kwargs...)
    rn1, _ = load_SBML(joinpath(MODELS_DIR, file); import_kwargs...)
    b = @elapsed sbml = write_SBML(rn1)
    @info "Export time $(file)" b
    @test b ≤ time_limit
    rn2, _ = load_SBML(sbml; model_as_string = true, import_kwargs...)
    @test length(reactions(rn2)) == length(reactions(rn1))
    @test length(species(rn2)) == length(species(rn1))
    return rn2
end

@testset "Large models" begin
    # 1265 species and 1000+ reactions
    test_large_export("large_model1.xml", 60; inline_assignment_rules = true)
    # ≈ 58,000 reactions
    test_large_export("fceri_gamma2.xml", 600; inline_assignment_rules = true)
    # Exported rate laws must be recognized as mass action
    rn = test_large_export(
        "egfr_net.xml", 60; massaction = true, inline_assignment_rules = true
    )
    jprob = JumpProblem(rn, get_u0_map(rn), (0.0, 1.0), get_parameter_map(rn))
    @test length(jprob.massaction_jump.net_stoch) == 3749
end

const PUBLISHED_MODELS = [
    "model_Bachmann_MSB2011.xml", "model_Beer_MolBioSystems2014.xml",
    "model_Boehm_JProteomeRes2014.xml", "model_Brannmark_JBC2010.xml",
    "model_Fujita_SciSignal2010.xml", "model_Isensee_JCB2018.xml",
    "model_Smith_BMCSystBiol2013.xml", "model_Weber_BMC2015.xml",
    "BIOMD0000000627_url.xml", "EDES_1_0.xml", "brusselator.xml",
]

const IMPORT_KWARGS = (; ifelse_to_callback = false, inline_assignment_rules = false)

# Time points for models with events, so that all events fire (default 0 to 10). In
# Smith, the insulin stimulation ends at t = 15, and is repeated from t = 2880 to 2895
const TIME_POINTS = Dict(
    "model_Smith_BMCSystBiol2013.xml" => collect(0.0:5.0:3000.0),
)
# FBDF is unstable at the insulin restimulation of Smith
const SOLVERS = Dict("model_Smith_BMCSystBiol2013.xml" => Rodas4P())

function test_model_roundtrip(file::String; import_kwargs = IMPORT_KWARGS)::Nothing
    ts = get(TIME_POINTS, file, collect(0.0:0.5:10.0))
    sbml = read(joinpath(MODELS_DIR, file), String)
    rn1, cb1 = load_SBML(sbml; model_as_string = true, import_kwargs...)
    # Events are imported as callbacks, and are added as Catalyst events
    rn_export = rn1
    if has_events(cb1)
        rn_export, t0_triggers = add_sbml_events(
            rn1, sbml; model_as_string = true, import_kwargs...
        )
        check_t0_triggers(rn1, t0_triggers, maximum(ts))
    end
    sbml_export = write_SBML(rn_export)
    @test isempty(sbml_errors(sbml_export))
    rn2, cb2 = load_SBML(sbml_export; model_as_string = true, import_kwargs...)
    @test has_events(cb2) == has_events(cb1)
    solver = get(SOLVERS, file, FBDF())
    sol1 = solve_imported(rn1, cb1, ts, solver)
    sol2 = solve_imported(rn2, cb2, ts, solver)
    test_same_solution(sol1, sol2, sbml_export, file; rtol = 1.0e-5)
    return nothing
end

@testset "Published models" begin
    for file in PUBLISHED_MODELS
        @testset "$(file)" begin
            test_model_roundtrip(file)
        end
    end
end

# Models from the SBMLImporter kinetic law parameter tests. Local kinetic law parameters are
# either inlined, or promoted to model parameters (the _fail model cannot be promoted)
const KINETICLAW_PARAMETER_MODELS = [
    ("brusselator_kinetic_parameters.xml", :inline),
    ("brusselator_kinetic_parameters.xml", :promote),
    ("brusselator_kinetic_parameters_fail.xml", :inline),
    ("repeated_kinetic_parameters.xml", :inline),
    ("repeated_kinetic_parameters.xml", :promote_qualified),
]

@testset "Kinetic law parameters" begin
    for (file, inline_kineticlaw_parameters) in KINETICLAW_PARAMETER_MODELS
        @testset "$(file) $(inline_kineticlaw_parameters)" begin
            import_kwargs = (; IMPORT_KWARGS..., inline_kineticlaw_parameters)
            test_model_roundtrip(file; import_kwargs)
        end
    end
end
