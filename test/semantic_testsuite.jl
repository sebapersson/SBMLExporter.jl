#=
    SBML semantic test-suite roundtrip. Each test case is imported with SBMLImporter,
    exported, and imported again. The roundtrip is compared against the first import, and
    against the test-suite reference results. SBMLImporter returns events as callbacks and
    not as part of the ReactionSystem, so for test cases with events, the events are added
    to the imported ReactionSystem as Catalyst events (see testsuite_events.jl).

    A subset of the test cases can be run by setting TESTSUITE_CASES, e.g. to "1:100", and
    downloads are cached in the directory SBML_TESTSUITE_CACHE, if it is set.
=#

include(joinpath(@__DIR__, "testsuite_common.jl"))
include(joinpath(@__DIR__, "testsuite_events.jl"))
using OrdinaryDiffEqBDF: FBDF

# Test cases not roundtripped, as SBMLImporter cannot import them (01596 is expected to
# throw in the SBMLImporter tests), or as the roundtrip hits an SBMLImporter issue
const SKIPPED_CASES = Dict(
    "01596" => "SBMLImporter cannot solve for the event time",
)
# The first import of these cases has a zero kinetic law, which SBMLImporter < 4.4.1
# imports as a NaN rate
if pkgversion(SBMLImporter) < v"4.4.1"
    SKIPPED_CASES["01459"] = "SBMLImporter imports a zero kinetic law as a NaN rate"
    SKIPPED_CASES["01460"] = "SBMLImporter imports a zero kinetic law as a NaN rate"
end

# Test cases with events that cannot be added to the Catalyst model (see
# testsuite_events.jl), and are therefore not roundtripped
const T0_EVENT = "Fires at t = 0 (initialValue = false), which Catalyst events cannot"
const EVENTS_NOT_CONVERTED = Dict(
    "00928" => T0_EVENT,
    "00995" => T0_EVENT,
    "00996" => T0_EVENT,
    "01284" => "Has a constant trigger (3 != 0)",
    "01510" => T0_EVENT,
    "01527" => T0_EVENT,
    "01663" => T0_EVENT,
    "01684" => T0_EVENT,
    "01685" => T0_EVENT,
    "01686" => T0_EVENT,
    "01693" => T0_EVENT,
    "01694" => T0_EVENT,
    "01695" => T0_EVENT,
    "01696" => T0_EVENT,
    "01697" => T0_EVENT,
    "01698" => T0_EVENT,
    "01699" => T0_EVENT,
)

# Test cases with species in concentrations (hasOnlySubstanceUnits = false), for which
# SBMLImporter imports kinetic laws on mass action form as rate laws used as written (=>).
# As the exported species are in amounts, SBMLImporter would import these kinetic laws as
# mass action reactions, whose jump propensities differ, so exporting must throw
const JUMP_PROPENSITY_CASES = [
    "00004", "00014", "00021", "00126", "00127", "00260", "00261", "00263", "00264",
]

# Unsupported feature of an imported model, for which exporting must throw. SBMLImporter
# imports compartment sizes and conversion factors into the stoichiometry, which is
# supported as long as the stoichiometry is constant
function get_unsupported_feature(rn)::Union{Nothing, Symbol}
    ps = SBMLExporter._unwrap.(parameters(rn))
    constant_parameters = Set(p for p in ps if !SBMLExporter.iscall(p))
    for rx in reactions(rn), n in [rx.substoich; rx.prodstoich]
        xs = SBMLExporter._get_vars(n)
        all(in(constant_parameters), xs) || return :time_dependent_stoichiometry
    end
    for eq in filter(eq -> eq isa MT.Equation, Catalyst.equations(rn))
        lhs = SBMLExporter._unwrap(eq.lhs)
        SBMLExporter._is_differential(lhs) && continue
        SBMLExporter._is_assignment(lhs, SBMLExporter._unwrap(eq.rhs), rn) && continue
        return :algebraic_equation
    end
    return nothing
end

# Simulations fail with Rodas4P (as in the SBMLImporter tests)
const FBDF_TESTS = [
    "00028", "00173", "00269", "01260", "01504", "01505", "01506", "01669", "01670",
    "01671", "00946",
]

const IMPORT_KWARGS = (;
    model_as_string = true, ifelse_to_callback = false, inline_assignment_rules = false,
)

function get_species_reference_ids(model::SBML.Model)::Set{String}
    ids = Set{String}()
    for reaction in values(model.reactions), sr in [reaction.reactants; reaction.products]
        isnothing(sr.id) || push!(ids, sr.id)
    end
    return ids
end

# Exporting the re-imported model should give the same model, except that SBMLImporter
# imports the compartment as a parameter. Math is not compared, as SBMLImporter may rewrite
# expressions (e.g. factorial as gamma)
function test_fixed_point(sbml1::String, sbml2::String)::Nothing
    m1, m2 = SBML.readSBMLFromString(sbml1), SBML.readSBMLFromString(sbml2)
    @test Set(keys(m1.species)) == Set(keys(m2.species))
    @test Set(keys(m2.parameters)) == union(keys(m1.parameters), keys(m1.compartments))
    @test length(m1.reactions) == length(m2.reactions)
    @test Set(r.variable for r in m1.rules) == Set(r.variable for r in m2.rules)
    @test length(m1.events) == length(m2.events)
    # Species reference ids contain the reaction index, and the reaction order can change
    refs1, refs2 = get_species_reference_ids(m1), get_species_reference_ids(m2)
    @test length(refs1) == length(refs2)
    ias1 = setdiff(Set(keys(m1.initial_assignments)), refs1)
    @test ias1 == setdiff(Set(keys(m2.initial_assignments)), refs2)
    for (id, sp) in m1.species
        @test isequal(sp.initial_amount, m2.species[id].initial_amount)
    end
    # SBMLImporter can import an assignment rule with a constant right-hand side as a
    # variable with a zero rate rule, which is then exported with a value
    for (id, p) in m1.parameters
        isnothing(p.value) && continue
        @test isequal(p.value, m2.parameters[id].value)
    end
    return nothing
end

# The imported model, with any events added as Catalyst events
function get_export_model(rn, cb, sbml::String, ts::Vector{Float64})
    has_events(cb) || return rn
    rn_events, t0_triggers = add_sbml_events(rn, sbml; IMPORT_KWARGS...)
    check_t0_triggers(rn, t0_triggers, maximum(ts))
    return rn_events
end

function test_semantic_roundtrip(test_case::String)::Symbol
    ts = get_time_points(get_results(test_case, "semantic"))
    sbml = get_sbml_string(test_case, "semantic")
    rn1, cb1 = load_SBML(sbml; IMPORT_KWARGS...)
    unsupported = get_unsupported_feature(rn1)
    if !isnothing(unsupported)
        @test_throws SBMLExporter.SBMLSupport write_SBML(rn1)
        return unsupported
    end

    local rn_export
    try
        rn_export = get_export_model(rn1, cb1, sbml, ts)
    catch e
        e isa EventConversionError || rethrow()
        @info "$(test_case): events not added to the Catalyst model. $(e.msg)"
        @test haskey(EVENTS_NOT_CONVERTED, test_case)
        return :events_not_converted
    end
    # If the events can now be converted, the case should be removed from the list
    @test !haskey(EVENTS_NOT_CONVERTED, test_case)
    if test_case in JUMP_PROPENSITY_CASES
        @test_throws "imports it as a mass action reaction" write_SBML(rn_export)
        return :jump_propensity
    end
    sbml_export = write_SBML(rn_export)
    @test isempty(sbml_errors(sbml_export))
    rn2, cb2 = load_SBML(sbml_export; IMPORT_KWARGS...)
    @test has_events(cb2) == has_events(cb1)
    test_fixed_point(sbml_export, write_SBML(get_export_model(rn2, cb2, sbml_export, ts)))

    solver = test_case in FBDF_TESTS ? FBDF() : Rodas4P()
    sol1 = solve_imported(rn1, cb1, ts, solver)
    sol2 = solve_imported(rn2, cb2, ts, solver)
    test_same_solution(sol1, sol2, sbml_export, test_case)
    test_reference_results(test_case, sbml, sol2)
    return has_events(cb1) ? :tested_events : :tested
end

function get_cases()
    cases = get(ENV, "TESTSUITE_CASES", "1:1821")
    return eval(Meta.parse(cases))
end

not_imported = reduce(vcat, values(get_semantic_not_pass()))
outcomes = Dict{Symbol, Int}()
@testset "Semantic test-suite roundtrip" begin
    for i in get_cases()
        test_case = get_test_case(i)
        if test_case in not_imported || haskey(SKIPPED_CASES, test_case)
            outcomes[:not_imported] = get(outcomes, :not_imported, 0) + 1
            continue
        end
        @info "Test case $(test_case)"
        @testset "$(test_case)" begin
            outcome = test_semantic_roundtrip(test_case)
            outcomes[outcome] = get(outcomes, outcome, 0) + 1
        end
    end
end
@info "Semantic test-suite outcomes" outcomes
