#=
    Events are where Catalyst and SBML semantics differ most, and SBML test-suite models
    with events cannot be roundtripped (SBMLImporter returns events as callbacks). Events
    are therefore tested by a matrix of trigger and affect types, where each model is
    exported, imported with SBMLImporter and compared against the Catalyst simulation.
    With CORE_ONLY, each trigger is tested with one affect.
=#

include(joinpath(@__DIR__, "common.jl"))

const CORE_ONLY = get(ENV, "CORE_ONLY", "false") == "true"

t = Catalyst.default_t()
D = Catalyst.default_time_deriv()
@species A(t) = 5.0 B(t) = 1.0 C(t) = 0.0
@variables V(t) = 1.0
@parameters k1 = 0.5 k2 = 0.3 k3 = 0.2 p = 3.0 tp = 3.5
@discretes kd(t) = 1.0

# A decays towards 2 (crossing 3 downwards), B increases (crossing 2 upwards) and V
# increases (crossing 1.2 upwards)
const BASE_EQUATIONS = [
    Reaction(kd, nothing, [A]), Reaction(k1, [A], [B]), Reaction(k2, [B], [C]),
    Reaction(k3, [C], nothing), D(V) ~ -0.2 * V + 0.1 * B,
]

_discretes(affect) = any(eq -> isequal(eq.lhs, kd), affect) ? [kd] : []

function _continuous(condition; kwargs...)
    return affect -> MT.SymbolicContinuousCallback(
        condition, affect; discrete_parameters = _discretes(affect), kwargs...
    )
end
function _discrete(condition)
    return affect -> MT.SymbolicDiscreteCallback(
        condition => affect; discrete_parameters = _discretes(affect)
    )
end

# name => (event constructor, tstops for the Catalyst simulation)
const TRIGGERS = [
    "species, both directions" => (_continuous([A ~ 3.0]), Float64[]),
    "species, upwards only" => (_continuous([B ~ 2.0]; affect_neg = nothing), Float64[]),
    "species, own downward affect" =>
        (_continuous([A ~ 3.0]; affect_neg = [C ~ Pre(C) + 0.5]), Float64[]),
    "parameter threshold" => (_continuous([A ~ p]), Float64[]),
    "equation variable" => (_continuous([V ~ 1.2]), Float64[]),
    "continuous in time" => (_continuous([t ~ 2.5]), Float64[]),
    "continuous in time, reversed" => (_continuous([2.5 ~ t]), Float64[]),
    "preset time" => (_discrete([2.5]), Float64[]),
    "preset times" => (_discrete([1.5, 4.5]), Float64[]),
    "t == c" => (_discrete(t == 3.5), [3.5]),
    "t == parameter" => (_discrete(t == tp), [3.5]),
]

const AFFECTS = [
    "set" => [A ~ 4.0],
    "increment" => [B ~ Pre(B) + 1.0],
    "from other species" => [C ~ Pre(A) + Pre(B)],
    "swap" => [A ~ Pre(B), B ~ Pre(A)],
    "discrete parameter" => [kd ~ 2 * Pre(kd)],
    "equation variable" => [V ~ Pre(V) + 0.5],
    "several" => [A ~ 1.0, C ~ 2 * Pre(C)],
]

function event_model(name, events; equations = BASE_EQUATIONS)
    continuous = filter(ev -> ev isa MT.SymbolicContinuousCallback, events)
    discrete = filter(ev -> ev isa MT.SymbolicDiscreteCallback, events)
    rn = ReactionSystem(
        equations, t, [A, B, C, V], [k1, k2, k3, p, tp, kd]; name,
        continuous_events = continuous, discrete_events = discrete
    )
    return complete(rn)
end

function test_event_roundtrip(rn, tstops)
    # t == c events warn that Catalyst needs tstops
    if isempty(tstops)
        test_roundtrip(rn; tstops)
    else
        @test_logs (:warn, r"tstops") match_mode = :any test_roundtrip(rn; tstops)
    end
    return nothing
end

@testset "Event matrix" begin
    for (i, (trigger_name, (event, tstops))) in enumerate(TRIGGERS)
        for (j, (affect_name, affect)) in enumerate(AFFECTS)
            # Core tests cover each trigger and affect at least once
            CORE_ONLY && j != mod1(i, length(AFFECTS)) && continue
            @testset "$(trigger_name) => $(affect_name)" begin
                rn = event_model(Symbol(:events_, i, :_, j), [event(affect)])
                test_event_roundtrip(rn, tstops)
            end
        end
    end
end

@testset "Several events" begin
    events = [
        _continuous([A ~ 3.0])([B ~ Pre(B) + 1.0]),
        _discrete([2.5])([kd ~ 2 * Pre(kd)]),
        _discrete(t == 3.5)([A ~ 1.0, C ~ 2 * Pre(C)]),
        _continuous([V ~ 1.2]; affect_neg = nothing)([V ~ Pre(V) + 0.5]),
    ]
    test_event_roundtrip(event_model(:several, events), [3.5])
end

@testset "Events and piecewise rates" begin
    equations = [BASE_EQUATIONS; Reaction(ifelse(t < 4.0, k1, 2k1), [B], [A])]
    rn = event_model(:piecewise, [_discrete([2.5])([A ~ Pre(A) + 1.0])]; equations)
    test_event_roundtrip(rn, Float64[])
end

@testset "Repeated firing" begin
    # A is reset above 3 every time it decays to 3
    rn = event_model(:repeated, [_continuous([A ~ 3.0]; affect_neg = nothing)([A ~ 4.0])])
    rn_neg = event_model(:repeated_neg, [_continuous([A ~ 3.0])([A ~ 4.0])])
    test_event_roundtrip(rn, Float64[])
    test_event_roundtrip(rn_neg, Float64[])
end
