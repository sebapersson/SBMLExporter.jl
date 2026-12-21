#=
    Features that cannot be exported, or that would simulate differently after import,
    must throw an informative SBMLSupport error
=#

include(joinpath(@__DIR__, "common.jl"))
using JumpProcesses: ConstantRateJump

const SBMLSupport = SBMLExporter.SBMLSupport
t = Catalyst.default_t()
D = Catalyst.default_time_deriv()

# Error message of write_SBML(rn)
function export_error(rn)::String
    try
        write_SBML(rn)
    catch err
        err isa SBMLSupport && return sprint(showerror, err)
        rethrow()
    end
    return ""
end

@testset "Algebraic equations" begin
    @species X(t) = 1.0
    @variables V(t) = 1.0
    @parameters k = 1.0
    rx = Reaction(k, [X], nothing)
    rn = complete(ReactionSystem([rx, 0 ~ V + X - 2.0], t; name = :alg1))
    @test occursin("algebraic", export_error(rn))
    # x ~ f is algebraic if x appears in f
    rn = complete(ReactionSystem([rx, V ~ V^2 + X], t; name = :alg2))
    @test occursin("algebraic", export_error(rn))
end

@testset "Unsupported model features" begin
    @species X(t) = 1.0
    @variables V(t) = 1.0
    @parameters k = 1.0 n = 2.0 missing_p = missing [guess = 1.0]
    @brownians B
    rx = Reaction(k, [X], nothing)
    rn = complete(ReactionSystem([rx, D(V) ~ -V + 0.1 * B], t; name = :brownian))
    @test occursin("Brownian", export_error(rn))
    jump = ConstantRateJump(k * X, [X ~ Pre(X) - 1])
    rn = complete(ReactionSystem([rx], t; name = :jumps, jumps = [jump]))
    @test occursin("ConstantRateJump", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 1.0
        @parameters k = 1.0
        k, X --> 0, [noise_scaling = 0.5]
    end
    @test occursin("noise scaling", export_error(rn))
    # Stoichiometries must be constant
    @discretes nd(t) = 2.0
    for n_rx in [nd, 1 + t]
        rx = Reaction(k, [X], nothing, [n_rx], nothing)
        rn = complete(
            ReactionSystem([rx], t; name = :stoich, combinatoric_ratelaws = false)
        )
        @test occursin("Only stoichiometries that depend on constant", export_error(rn))
    end
    # Catalyst requires integer substrate stoichiometries for combinatoric rate laws
    rx = Reaction(k, [X], nothing, [n], nothing)
    rn = complete(ReactionSystem([rx], t; name = :stoich_comb))
    @test occursin("k*X^n, n*X => Y", export_error(rn))
    @test occursin("replace n by an integer number", export_error(rn))
    rn = @reaction_network begin
        @species A(t) = 1.0 B(t) = 0.0
        @parameters k = 1.0
        k, 2.5A --> 3B
    end
    @test occursin("stoichiometry 2.5, which is not an integer", export_error(rn))
    # Every species and parameter needs a value
    rn = @reaction_network begin
        @species X(t)
        @parameters k = 1.0
        k, X --> 0
    end
    @test occursin("X has no initial value", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 1.0
        @parameters k
        k, X --> 0
    end
    @test occursin("k has no initial value", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 1.0
        @parameters k[1:2]
        (k[1], k[2]), X <--> 0
    end
    @test occursin("give the array k default values", export_error(rn))
    # ModelingToolkit drops defaults of names with ₊, the namespace separator
    rn = @reaction_network begin
        @species X(t) = 1.0
        @parameters k₊ = 1.0
        k₊, X --> 0
    end
    @test occursin("names contain ₊", export_error(rn))
    rn = complete(ReactionSystem([Reaction(missing_p, [X], nothing)], t; name = :miss))
    @test occursin("initial value `missing`", export_error(rn))
    # Variables need an equation, otherwise Catalyst cannot simulate the model
    rn = @reaction_network begin
        @species X(t) = 1.0
        @variables V(t) = 1.0 λ(t) = 0.3
        @equations D(V) ~ X - λ * V
        (V, 0.5), 0 <--> X
    end
    @test occursin("variable λ has no equation", export_error(rn))
    # Functions without an SBML equivalent
    rn = @reaction_network begin
        @species X(t) = 1.0
        mod(t, 2.0), X --> 0
    end
    @test occursin("cannot be exported to SBML", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 1.0
        atan(t, 2.0), X --> 0
    end
    @test occursin("takes one argument", export_error(rn))
    rn = @reaction_network begin
        @ivs t x
        @species X(t, x) = 1.0
        @parameters k = 1.0
        k, X --> 0
    end
    @test occursin("spatial independent variables x", export_error(rn))
    f(x) = 2.0 + sin(x)
    @parameters (pIn::typeof(f))(..)
    rn = complete(ReactionSystem([Reaction(pIn(t), nothing, [X])], t; name = :fparam))
    @test occursin("pIn is a function", export_error(rn))
end

@testset "Jump propensities that change on import" begin
    # The exported kinetic law is the ODE rate law, which SBMLImporter uses as jump
    # propensity unless it imports the reaction as a mass action reaction
    models = [
        @reaction_network(
            begin
                @species X(t) = 7.0 Y(t) = 0.0
                @parameters k = 0.1
                k * X, 2X --> Y
            end
        ),
        @reaction_network(
            begin
                @species X(t) = 7.0 Y(t) = 0.0
                @parameters v = 1.0 K = 3.0
                hill(X, v, K, 2), 2X --> Y
            end
        ),
        @reaction_network(
            begin
                @species X(t) = 7.0 Y(t) = 0.0
                @variables V(t) = 1.0
                @parameters k = 0.1
                @equations D(V) ~ -V
                k * V, 2X --> Y
            end
        ),
        @reaction_network(
            begin
                @species X(t) = 7.0 Y(t) = 0.0
                @discretes K(t) = 1.0
                @parameters k = 0.1
                @discrete_events [1.0] => [K => 2.0]
                k * K, 2X --> Y
            end
        ),
        @reaction_network(
            begin
                @species X(t) = 7.0 Y(t) = 0.0
                @parameters k = 0.1 n::Int64 = 2
                k, n * X --> Y
            end
        ),
        @reaction_network(
            begin
                @species X(t) = 7.0 Y(t) = 0.0
                @parameters k = 0.1 m::Int64 = 2
                k, 2X --> m * Y
            end
        ),
        @reaction_network(
            begin
                @combinatoric_ratelaws false
                @species X(t) = 7.0 Y(t) = 0.0
                @parameters k = 0.1
                k, 2.5X --> Y
            end
        ),
        @reaction_network(
            begin
                @species B(t) = 6.0 [isbcspecies = true] X(t) = 7.0 Y(t) = 0.0
                @parameters k = 0.1
                k, B + 2X --> B + Y
            end
        ),
        @reaction_network(
            begin
                @species Y(t) = 0.0
                @parameters k = 0.1 C = 3.0 [isconstantspecies = true]
                k, 2C --> Y
            end
        ),
    ]
    @species X(t) = 7.0 Y(t) = 4.0 Z(t) = 0.0
    @parameters k = 0.1
    @variables Xtot(t)
    rx = Reaction(k * Xtot, [X], [Z], [2], [1])
    obs = ReactionSystem([rx], t, [X, Y, Z], [k]; observed = [Xtot ~ X + Y], name = :obs)
    push!(models, complete(obs))
    for rn in models
        @test occursin("differs from its ODE rate law", export_error(rn))
    end
    # The error suggests the reaction with => and the ODE rate law
    @test occursin("`(1//2)*(X(t)^3)*k, 2*X => Y`", export_error(models[1]))
    @test occursin("`((X(t)^n)*k) / factorial(n), n*X => Y`", export_error(models[5]))
    # With integer numbers as stoichiometries, the reaction is a mass action reaction
    @test occursin("replace n by integer numbers", export_error(models[5]))
    @test occursin("replace m by integer numbers", export_error(models[6]))
    @test !occursin("integer numbers", export_error(models[1]))
    # With =>, a rate on mass action form is imported as a mass action reaction
    rn = @reaction_network begin
        @species X(t) = 7.0 Y(t) = 0.0
        @parameters k = 0.1
        k * X^2, 2X => Y
    end
    @test occursin("mass action reaction with rate constant 2k", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 7.0 Y(t) = 4.0 Z(t) = 0.0
        @parameters k1 = 0.1 k2 = 0.2
        k1 * t * X^2 * Y + k2 * t * X^2 * Y, 2X + Y => Z
    end
    @test occursin("rate constant 2(k1 + k2)*t", export_error(rn))
end

@testset "Discrete event conditions" begin
    rn = @reaction_network begin
        @species X(t) = 1.0
        @discrete_events 2.0 => [X => X + 1.0]
        0.5, X --> 0
    end
    @test occursin("periodic", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 5.0
        @discrete_events (X < 4.0) => [X => X + 1.0]
        0.5, X --> 0
    end
    @test occursin("fires the event each time it holds", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 5.0
        @discrete_events ((t == 2.0) & (X < 4.0)) => [X => X + 1.0]
        0.5, X --> 0
    end
    @test occursin("fires the event each time it holds", export_error(rn))
    # t == c fires in SBML, but in Catalyst only with tstops, hence a warning
    rn = @reaction_network begin
        @species X(t) = 5.0
        @discrete_events (t == 2.0) => [X => X + 1.0]
        0.5, X --> 0
    end
    @test_logs (:warn, r"tstops = 2.0") write_SBML(rn)
    test_roundtrip(rn; tstops = [2.0])
    # No warning when the model has the stop time
    rn = @reaction_network begin
        @species X(t) = 5.0
        @tstops 2.0
        @discrete_events (t == 2.0) => [X => X + 1.0]
        0.5, X --> 0
    end
    @test_logs write_SBML(rn)
    # For simulations starting at t = 0, Catalyst changes parameters of preset-time events
    # at t = 0, but not species
    rn = @reaction_network begin
        @species X(t) = 1.0
        @discretes kd(t) = 1.0
        @discrete_events [0.0] => [kd => 3.0]
        kd, 0 --> X
    end
    @test occursin("fires at t = 0 and changes kd", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 1.0
        @discrete_events [0.0, 2.0] => [X => X + 10.0]
        1.0, 0 --> X
    end
    test_roundtrip(rn)
end

@testset "Continuous event conditions" begin
    rn = @reaction_network begin
        @species X(t) = 5.0
        @continuous_events [sin(t) ~ 0.5] => [X => X + 1.0]
        0.5, X --> 0
    end
    @test occursin("not linear in time", export_error(rn))
end

@testset "Event affects" begin
    @species X(t) = 1.0 Y(t) = 0.0
    @parameters k = 1.0
    rxs = [Reaction(k, [X], [Y])]
    ev = MT.SymbolicContinuousCallback([X ~ 0.5], [X ~ 2.0]; initialize = [Y ~ 1.0])
    rn = complete(ReactionSystem(rxs, t; name = :init, continuous_events = [ev]))
    @test occursin("`initialize` affect", export_error(rn))
    # In ModelingToolkit X is the post-event value, in SBML the pre-event value
    ev = MT.SymbolicDiscreteCallback([1.0] => [X ~ 2.0, Y ~ X])
    rn = complete(ReactionSystem(rxs, t; name = :post, discrete_events = [ev]))
    @test occursin("uses the value of X after the event", export_error(rn))
    # ModelingToolkit ignores event assignments to parameters that are not discrete
    ev = MT.SymbolicDiscreteCallback([1.0] => [k ~ 0.0])
    rn = complete(ReactionSystem(rxs, t; name = :plain_d, discrete_events = [ev]))
    @test occursin("assigns the parameter k, which is not a discrete", export_error(rn))
    rn = @reaction_network begin
        @parameters k = 1.0
        @species X(t) = 0.0
        @continuous_events [X ~ 0.5] => [k => 0.0]
        k, 0 --> X
    end
    @test occursin("assigns the parameter k, which is not a discrete", export_error(rn))
end

@testset "Events and observables" begin
    # ModelingToolkit can change Y at the event, as it appears with X in Xtot
    rn = @reaction_network begin
        @species X(t) = 3.0 Y(t) = 0.0
        @observables Xtot ~ X + Y
        @discrete_events [1.0] => [X => 2.5]
        1.0, X --> Y
    end
    msg = export_error(rn)
    @test occursin("Y ~ Pre(Y)", msg) && occursin("Y => Y", msg)
    # Pinning Y gives the same simulation in Catalyst and SBML
    rn = @reaction_network begin
        @species X(t) = 3.0 Y(t) = 0.0
        @observables Xtot ~ X + Y
        @discrete_events [1.0] => [X => 2.5, Y => Y]
        1.0, X --> Y
    end
    test_roundtrip(rn; tspan = (0.0, 3.0))
    # Observables with only the assigned variable are fine
    rn = @reaction_network begin
        @species X(t) = 3.0 Y(t) = 0.0
        @observables X2 ~ 2X
        @discrete_events [1.0] => [X => 2.5]
        1.0, X --> Y
    end
    test_roundtrip(rn; tspan = (0.0, 3.0))
    # Equations on the form x ~ f behave as observables
    rn = @reaction_network begin
        @species X(t) = 3.0 Y(t) = 0.0
        @variables W(t)
        @equations W ~ X + Y
        @discrete_events [1.0] => [X => 2.5]
        1.0, X --> Y
    end
    @test occursin("Y ~ Pre(Y)", export_error(rn))
end

@testset "Simultaneous events" begin
    # Interacting events at the same time have an undefined order in SBML
    rn = @reaction_network begin
        @species X(t) = 1.0
        @discrete_events begin
            [2.0] => [X => X + 1.0]
            [2.0] => [X => 2X]
        end
        0.5, X --> 0
    end
    @test occursin("both fire at t = 2.0", export_error(rn))
    rn = @reaction_network begin
        @species X(t) = 1.0 Y(t) = 1.0
        @parameters tswitch = 2.0
        @discrete_events begin
            [2.0] => [X => X + Y]
            (t == tswitch) => [Y => 2Y]
        end
        0.5, X --> 0
        0.5, Y --> 0
    end
    @test occursin("both fire at t = 2.0", export_error(rn))
    # Non-interacting simultaneous events are fine
    rn = @reaction_network begin
        @species X(t) = 1.0 Y(t) = 1.0
        @discrete_events begin
            [2.0] => [X => X + 1.0]
            [2.0] => [Y => 2Y]
        end
        0.5, X --> 0
        0.5, Y --> 0
    end
    test_roundtrip(rn; tspan = (0.0, 5.0))
    # Pinning a variable (Y => Y) does not change it
    rn = @reaction_network begin
        @species X(t) = 1.0 Y(t) = 1.0
        @discrete_events begin
            [2.0] => [X => X + 1.0, Y => Y]
            [2.0] => [Y => 2Y]
        end
        0.5, X --> 0
        0.5, Y --> 0
    end
    test_roundtrip(rn; tspan = (0.0, 5.0))
end
