#=
    validate_SBML. Roundtrip tests (test_roundtrip) also check that validate_SBML passes for
    every roundtrip model
=#

include(joinpath(@__DIR__, "common.jl"))

@testset "Models that pass validation" begin
    # Discretes, variables, observables, boundary condition and constant species, events
    # (with a t == c event, for which tstops are added), parameter stoichiometries, and a
    # reaction that only involves a boundary condition species (not imported)
    rn = @reaction_network begin
        @species X(t) = 7.0 Y(t) = 3.0 Z(t) = 0.0 B(t) = 2.0 [isbcspecies = true]
        @discretes K(t) = 1.0
        @variables V(t) = 1.0
        @parameters k1 = 0.3 k2 = 0.2 n::Int64 = 2 C = 1.5 [isconstantspecies = true]
        @observables Xtot ~ X + Y
        @equations D(V) ~ -k2 * V
        @discrete_events begin
            [1.0] => [K => 2.0]
            (t == 2.5) => [X => X + 1.0, Y => Y]
        end
        @continuous_events [Y ~ 4.0] => [Z => Z + 1.0]
        k1, 2X --> Y
        k2 * K, Y --> X
        k2 * V, Z --> n * Y
        k1 * B, B + X --> B + Z
        k2, 0 --> Z
        mm(X, k1, k2), X => Z
        k1, B --> B
        k1 * C, C + X --> Y
    end
    @test_logs (:warn, r"tstops") match_mode = :any begin
        @test validate_SBML(rn, (0.0, 5.0), Rodas5P())
    end

    # A model imported with SBMLImporter, which stores its values as metadata
    rn = @reaction_network begin
        @species X(t) = 10.0 Y(t) = 0.0
        @parameters k = 0.1
        k, 2X --> Y
    end
    rn_imported, _ = load_SBML(write_SBML(rn); model_as_string = true)
    @test validate_SBML(rn_imported, (0.0, 5.0), Rodas5P())
end

@testset "Models that fail validation" begin
    # With massaction = true, SBMLImporter imports a mass action jump propensity used as
    # rate as a mass action reaction, whose ODE rate law differs
    rn = @reaction_network begin
        @species X(t) = 10.0 Y(t) = 0.0
        @parameters k = 0.1
        k * X * (X - 1) / 2, 2X => Y
    end
    @test validate_SBML(rn, (0.0, 5.0), Rodas5P())
    @test_logs (:warn, r"The ODE rate law of reaction") match_mode = :any begin
        @test !validate_SBML(rn, (0.0, 5.0), Rodas5P(); massaction = true)
    end
    # Only the ODE rate law differs, the reactions are compared where the models are in the
    # same state
    no_jump_mismatch = r"^The SBML export of the model does not pass validation:(?!.*jump)"s
    @test_logs (:warn, no_jump_mismatch) match_mode = :any begin
        validate_SBML(rn, (0.0, 5.0), Rodas5P(); massaction = true)
    end

    # SBMLImporter cannot rewrite an ifelse whose condition is nonlinear in t to a callback
    rn = @reaction_network begin
        @species X(t) = 0.0
        @parameters a = 0.5 b = 2.0
        ifelse(sin(t) > a, a, b), 0 --> X
    end
    @test_logs (:warn, r"SBMLImporter cannot import the model") match_mode = :any begin
        @test !validate_SBML(rn, (0.0, 5.0), Rodas5P())
    end
    @test validate_SBML(rn, (0.0, 5.0), Rodas5P(); ifelse_to_callback = false)

    # The solution blows up at t = 1
    rn = @reaction_network begin
        @species X(t) = 1.0
        X^2, 0 => X
    end
    @test_logs (:warn, r"simulation of the Catalyst model failed") match_mode = :any begin
        @test !validate_SBML(rn, (0.0, 2.0), Rodas5P())
    end

    # As write_SBML throws for models whose jump propensities change on import, the jump
    # propensity comparison is tested with a model that stands in for the imported model
    rn = @reaction_network begin
        @species X(t) = 10.0 Y(t) = 0.0
        @parameters k = 0.1
        k, 2X --> Y
    end
    rn_imported = @reaction_network begin
        @species X(t) = 10.0 Y(t) = 0.0
        @parameters k = 0.1
        k * X^2 / 2, 2X => Y
    end
    rx = only(reactions(rn_imported))
    rx = Reaction(
        rx.rate, rx.substrates, rx.products, rx.substoich, rx.prodstoich;
        only_use_rate = true, metadata = [:id => "R1"]
    )
    rn_imported = complete(ReactionSystem([rx], Catalyst.default_t(); name = :imported))
    _, info = SBMLExporter._export_model(rn)
    ts = SBMLExporter._comparison_times((0.0, 5.0))
    sol = SBMLExporter._solve_catalyst(rn, info, (0.0, 5.0), Rodas5P(); saveat = ts)
    u0 = [rn_imported.X => 10.0, rn_imported.Y => 0.0]
    prob = ODEProblem(rn_imported, u0, (0.0, 5.0), [rn_imported.k => 0.1])
    sol_imported = solve(prob, Rodas5P(); saveat = ts)
    mismatches = String[]
    SBMLExporter._compare_reactions!(
        mismatches, sol, sol_imported, rn_imported, info, ts, 1.0e-8, 1.0e-6
    )
    @test length(mismatches) == 1
    @test occursin("The jump propensity of reaction", only(mismatches))
end
