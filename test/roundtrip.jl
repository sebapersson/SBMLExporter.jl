#=
    Catalyst -> SBML -> SBMLImporter roundtrip for curated models covering the main
    features, compared against simulations of the Catalyst model
=#

include(joinpath(@__DIR__, "common.jl"))

@testset "Mass action, registered functions and time-dependent rates" begin
    rn = @reaction_network model1 begin
        @parameters k1 = 2.0 k2 = 0.5 Vmax = 1.0 Km = 0.3
        @species X(t) = 3.0 Y(t) = 1.0 Z(t) = 0.0
        k1, 2X --> Y
        mm(Y, Vmax, Km), Y => Z
        k2 * sin(t)^2 + exp(-k1), Z --> ∅
        hill(X, Vmax, Km, 2), ∅ --> X
        (0.3, 0.1), X + Y <--> 3Z
    end
    test_roundtrip(rn)
end

@testset "Equations, bindings, discretes and events" begin
    rn = @reaction_network model2 begin
        @parameters k1 = 2.0 kb = 2 * k1
        @discretes k2(t) = 0.5
        @species X(t) = 3.0 Y(t) = 1.0
        @variables V(t) = 1.0
        @equations D(V) ~ -k2 * V + 0.1 * Y
        @continuous_events [X ~ 2.0] => [X => X + 1.0]
        @discrete_events begin
            [5.0] => [Y => Y + k1]
            [1.0, 2.0] => [V => 2.0, k2 => 2 * k2]
        end
        k1 * V, X --> Y
        kb, Y --> 0
        k2, 0 --> X
    end
    test_roundtrip(rn)
end

@testset "Unicode names" begin
    rn = @reaction_network model3 begin
        @parameters kₚ = 1.0 kᵢ = 0.5
        @species G(t) = 10.0 Gᴾ(t) = 0.0
        kₚ * (sin(t) + 1), G --> Gᴾ
        kᵢ, Gᴾ --> G
    end
    test_roundtrip(rn)
    sbml = write_SBML(rn)
    @test get_sbml_ids(sbml)["Gᴾ"] == "GP"
    @test get_sbml_ids(sbml)["kₚ"] == "kp"
    # Pᵢ is transliterated to Pi, which libsbml would write as π, and the model id must
    # differ from the species ids
    rn = @reaction_network Pₐ begin
        @parameters k = 0.5 E = 2.0
        @species Pᵢ(t) = 3.0 Pₐ(t) = 0.0
        k * E, Pᵢ --> Pₐ
    end
    test_roundtrip(rn)
    @test get_sbml_ids(write_SBML(rn))["Pᵢ"] == "Pi_"
end

@testset "Array variables" begin
    rn = @reaction_network model_arrays begin
        @parameters k[1:2] = [1.0, 2.0] p = 0.5
        @species (X(t))[1:2] = [0.0, 2.0] Y(t) = 1.0
        (k[1], k[2]), X[1] <--> X[2]
        p * X[2], Y --> 0
    end
    test_roundtrip(rn)
    sbml = write_SBML(rn)
    @test get_sbml_ids(sbml)["X[1]"] == "X_1"
    @test get_sbml_ids(sbml)["k[2]"] == "k_2"
end

@testset "Symbolic initial values and piecewise rates" begin
    rn = @reaction_network model4 begin
        @parameters a = 2.0 b = 0.3
        @species A(t) = 2a B(t) = 0.0
        ifelse(t < 4.0, a, b), A --> B
        max(b, 0.1 * B), B --> ∅
    end
    test_roundtrip(rn; rtol = 1.0e-5)
end

@testset "Hierarchical model" begin
    t = Catalyst.default_t()
    @species S(t) = 1.0 P(t) = 5.0
    @parameters ks = 0.4 kp = 1.3
    @variables O(t)
    # mm in a sub-system tests that registered functions are expanded in all sub-systems
    inner = ReactionSystem(
        [Reaction(mm(S, ks, 0.5), [S], nothing)], t; name = :inner, observed = [O ~ 2S],
        continuous_events = [[S ~ 0.5] => [S ~ Pre(S) + 1.0]]
    )
    rxs = [Reaction(kp, [P], nothing)]
    outer = ReactionSystem(rxs, t; name = :outer, systems = [inner])
    test_roundtrip(complete(outer))
end

@testset "Observables and assignment equations" begin
    rn = @reaction_network model6 begin
        @parameters k1 = 2.0
        @species X(t) = 3.0 Y(t) = 1.0
        @variables V(t) = 1.0 W(t)
        @observables Xtot ~ X + 2Y
        @equations begin
            D(V) ~ -0.5 * V + 0.1 * Y
            W ~ V + X
        end
        k1 * V, X --> Y
        k1 * W, Y --> 0
    end
    test_roundtrip(rn)
end

@testset "Boundary and constant species" begin
    rn = @reaction_network model7 begin
        @parameters k1 = 1.0 C = 2.0 [isconstantspecies = true]
        @species B(t) = 3.0 [isbcspecies = true] X(t) = 0.0
        @equations D(B) ~ -0.1 * B
        k1, B + C --> B + C + X
        0.5, X --> 0
    end
    test_roundtrip(rn)
end

@testset "Non-combinatoric rate laws" begin
    rn = @reaction_network model8 begin
        @parameters k1 = 0.2 k2 = 0.5
        @species X(t) = 4.0 Y(t) = 0.0
        k1, 3X --> Y
        k2, Y --> 0
    end
    rn = complete(
        Catalyst.ReactionSystem(
            reactions(rn), Catalyst.get_iv(rn), unknowns(rn), parameters(rn);
            name = :model8, combinatoric_ratelaws = false,
            initial_conditions = MT.get_initial_conditions(rn)
        )
    )
    test_roundtrip(rn)
end

@testset "Jump propensities" begin
    # Reactions whose jump propensity SBMLImporter recovers, with and without mass action
    # detection (massaction = true). Reactions whose propensity would change give an error
    rn = @reaction_network jump begin
        @parameters k1 = 0.01 k2 = 0.02 k3 = 0.5 k4 = 3.0 k5 = 0.001 k6 = 0.2
        @discretes K(t) = 1.0
        @species X(t) = 50 Y(t) = 10 Z(t) = 0 B(t) = 6 [isbcspecies = true]
        @discrete_events [1.0] => [K => 2.0]
        # Mass action
        k1, 2X --> Y
        k2, X + Y --> Z
        k3, Z --> 0
        k4, 0 --> X
        (k5, k6), 3Z <--> X
        k1 * t, 2X --> Z
        # Rates that depend on species or discretes, with substrate stoichiometries of one
        k2 * X, Y --> Z
        k3 * K, X --> Y
        k1 * B, B + X --> B + Y
        # Rates used as written
        k1 * X^3 / 2, 2X => Y
        k2 * X * (X - 1) / 2, 2X => Z
        k3, 2Y => X
        k4 * K * X^2, 2X => Y
        0.0, 2X => Y
    end
    values = Dict(
        "X" => 7, "Y" => 4, "Z" => 5, "B" => 6, "K" => 2.0, "k1" => 0.01, "k2" => 0.02,
        "k3" => 0.5, "k4" => 3.0, "k5" => 0.001, "k6" => 0.2, "t" => 0.7,
    )
    function propensity(rx, rn)
        combinatoric = Symbolics.unwrap(Catalyst.combinatoric_ratelaws(rn))
        law = jumpratelaw(rx; combinatoric_ratelaw = combinatoric)
        variables = Symbolics.get_variables(law)
        substitutions = Dict(x => values[string(Symbolics.getname(x))] for x in variables)
        return Symbolics.value(Symbolics.substitute(law, substitutions))
    end
    for massaction in (true, false)
        rn_imp, _ = load_SBML(write_SBML(rn); massaction, model_as_string = true)
        for (i, rx) in enumerate(reactions(rn))
            rx_imp = only(
                filter(r -> Catalyst.getmetadata(r, :id) == "R$i", reactions(rn_imp))
            )
            # The first six reactions are imported as mass action reactions
            i ≤ 6 && @test ismassaction(rx_imp, rn_imp)
            @test propensity(rx, rn) ≈ propensity(rx_imp, rn_imp)
        end
    end
end

@testset "Parameter stoichiometry" begin
    t = Catalyst.default_t()
    @species X(t) = 3.0 Y(t) = 0.0 Z(t) = 1.0
    @parameters k1 = 0.5 k2 = 0.2 n = 2.0 m = 0.5 V = 2.0
    rxs = [
        Reaction(k1, [X], [Y], [n], [2m]),
        Reaction(k2, [Y], [Z], [1], [1 / V]),
        Reaction(k1 * Z, [Z], [X], [m], [1]; only_use_rate = true),
    ]
    rn = ReactionSystem(rxs, t; name = :stoich, combinatoric_ratelaws = false)
    test_roundtrip(complete(rn))
    # With combinatoric rate laws, symbolic stoichiometries are allowed for products and
    # for rate laws used as written
    rxs = [Reaction(k1, [X], [Y], [1], [n]), rxs[3]]
    test_roundtrip(complete(ReactionSystem(rxs, t; name = :stoich_comb)))
    # Integer stoichiometries with combinatoric rate laws, with the rate law written out (as
    # with -->, the jump propensity kp*binomial(A, m) would not be exported)
    rn = @reaction_network revsys begin
        @parameters m::Int64 = 2 n::Int64 = 3 k₋ = 0.5 kp = 1.0
        @species A(t) = 5.0 B(t) = 1.0
        kp * A^m / factorial(m), m * A => (m * n) * B
        k₋, B --> A
    end
    test_roundtrip(rn)
end

@testset "Write to file and IO" begin
    rn = @reaction_network begin
        @species X(t) = 1.0
        @parameters k = 0.5
        k, X --> 0
    end
    path = joinpath(mktempdir(), "model.xml")
    @test isnothing(write_SBML(path, rn))
    @test read(path, String) == write_SBML(rn)
    io = IOBuffer()
    @test isnothing(write_SBML(io, rn))
    @test String(take!(io)) == write_SBML(rn)
end
