#=
    Every supported function is exported and simulates as in Catalyst. Each species has a
    rate with a different function, so a single model covers all functions
=#

include(joinpath(@__DIR__, "common.jl"))

@testset "Math functions" begin
    t = Catalyst.default_t()
    @parameters a = 0.5 b = 2.0
    s = 0.5 + 0.4 * sin(t) # In (0, 1) for arc functions
    rates = [
        exp(-a * t), log(b + t), log10(b + t), log2(b + t), log(b, b + t), sqrt(b + t),
        sin(t) + 1.5, cos(t) + 1.5, tan(s), sec(s), csc(s), cot(s), sinh(s), cosh(s),
        tanh(s), 1 / sech(s), 1 / csch(s), coth(s), asin(s), acos(s), atan(s), asec(1 + s),
        acsc(1 + s), acot(s), asinh(s), acosh(1 + s), atanh(s / 2), 1 / asech(s),
        acsch(s), acoth(1 + s), abs(sin(t)), floor(t), ceil(t), (b + t)^a,
        (b + t)^(1 // 3), -a + b, max(a, sin(t)), min(b, a + t), max(a, sin(t), cos(t)),
        ifelse(t < b, a, b), ifelse((t > a) & (t < 3b), a, b),
        ifelse((t < a) | (t > 3b), a, b), ifelse(!(t > b), a, b), ifelse(t >= b, a, b),
        ifelse(t <= b, a, b), ifelse(t != b, a, b), factorial(3) * a, π * a,
        sign(sin(t)) + b,
    ]
    xs = [only(@species $(Symbol(:X, i))(t) = 0.0) for i in eachindex(rates)]
    rxs = [Reaction(rate, nothing, [x]) for (rate, x) in zip(rates, xs)]
    rn = complete(ReactionSystem(rxs, t; name = :math))
    # SBMLImporter can only rewrite piecewise to events (ifelse_to_callback) if the event
    # time can be solved for, which is not the case for e.g. max(a, sin(t))
    test_roundtrip(rn; tspan = (0.0, 5.0), rtol = 1.0e-5, ifelse_to_callback = false)
end
