# Julia functions with a direct SBML (MathML) equivalent, as named by SBML.jl
const FUNCTIONS_SBML = Dict{Any, String}(
    (+) => "+", (*) => "*", (/) => "/", (^) => "^", (-) => "-", exp => "exp",
    sin => "sin", cos => "cos", tan => "tan", sec => "sec", csc => "csc",
    cot => "cot", sinh => "sinh", cosh => "cosh", tanh => "tanh", sech => "sech",
    csch => "csch", coth => "coth", asin => "arcsin", acos => "arccos", atan => "arctan",
    asec => "arcsec", acsc => "arccsc", acot => "arccot", asinh => "arcsinh",
    acosh => "arccosh", atanh => "arctanh", asech => "arcsech", acsch => "arccsch",
    acoth => "arccoth", abs => "abs", floor => "floor", ceil => "ceiling",
    factorial => "factorial", (<) => "lt", (<=) => "leq", (>) => "gt", (>=) => "geq",
    (==) => "eq", (!=) => "neq", (&) => "and", (|) => "or", (!) => "not", xor => "xor",
)

# SBML functions that take more than one argument, all other SBML functions are unary
const NARY_SBML = [
    "+", "*", "/", "^", "-", "lt", "leq", "gt", "geq", "eq", "neq", "and", "or",
    "xor",
]

const NEGATED_COMPARISONS = Dict{Any, String}(
    (<) => "geq", (<=) => "gt", (>) => "leq", (>=) => "lt", (==) => "neq", (!=) => "eq",
)

# Negations are written without SBML not, by negating comparisons and applying De Morgan's
# laws, as SBMLImporter cannot import not applied to comparisons
function _negation_to_math(x, ctx::ExportContext)::SBML.Math
    x = _unwrap(x)
    x isa Bool && return SBML.MathConst(x ? "false" : "true")
    if iscall(x)
        op, args = operation(x), arguments(x)
        if haskey(NEGATED_COMPARISONS, op)
            return SBML.MathApply(NEGATED_COMPARISONS[op], [_to_math(a, ctx) for a in args])
        end
        op === (!) && return _to_math(only(args), ctx)
        negated_args = [_negation_to_math(a, ctx) for a in args]
        op === (&) && return SBML.MathApply("or", negated_args)
        op === (|) && return SBML.MathApply("and", negated_args)
    end
    return SBML.MathApply("not", [_to_math(x, ctx)])
end

const CATALYST_FUNCTIONS = (
    Catalyst.mm, Catalyst.mmr, Catalyst.hill, Catalyst.hillr, Catalyst.hillar,
)

function _to_math(x, ctx::ExportContext)::SBML.Math
    x = _unwrap(x)
    x isa Bool && return SBML.MathConst(x ? "true" : "false")
    x isa Integer && return SBML.MathVal(Int(x))
    if x isa Rational
        num, den = SBML.MathVal(Int(numerator(x))), SBML.MathVal(Int(denominator(x)))
        return SBML.MathApply("/", [num, den])
    end
    x isa Real && return SBML.MathVal(Float64(x))
    isequal(x, ctx.t) && return SBML.MathTime("time")
    if _is_variable(x)
        if !haskey(ctx.ids, x)
            throw(SBMLSupport("Variable $x is not a species, variable, parameter or \
                observable of the model, and can therefore not be exported."))
        end
        return SBML.MathIdent(ctx.ids[x])
    end
    if !iscall(x)
        throw(SBMLSupport("Expression $x of type $(typeof(x)) cannot be exported to SBML."))
    end
    op, args = operation(x), arguments(x)
    # Catalyst functions (e.g. mm and hill) are written out
    if op in CATALYST_FUNCTIONS
        return _to_math(Catalyst.expand_registered_functions(x), ctx)
    end
    # Pre(x) in event affects is the value at trigger time, which is the SBML semantics
    # for event assignments (useValuesFromTriggerTime = true)
    _is_pre(x) && return _to_math(only(args), ctx)
    # Symbolics stores constants such as π as identity(π)
    op === identity && return _to_math(only(args), ctx)
    op === (!) && return _negation_to_math(only(args), ctx)
    margs = [_to_math(arg, ctx) for arg in args]
    if op === ifelse
        return SBML.MathApply("piecewise", [margs[2], margs[1], margs[3]])
    end
    if op === log && length(margs) == 1
        return SBML.MathApply("ln", margs)
    end
    if op === log && length(margs) == 2
        lnx, lnb = SBML.MathApply("ln", [margs[2]]), SBML.MathApply("ln", [margs[1]])
        return SBML.MathApply("/", [lnx, lnb])
    end
    # libsbml requires the base for log
    op === log10 && return SBML.MathApply("log", [SBML.MathVal(10); margs])
    if op === log2
        ln2 = SBML.MathApply("ln", [SBML.MathVal(2)])
        return SBML.MathApply("/", [SBML.MathApply("ln", margs), ln2])
    end
    op === sqrt && return SBML.MathApply("root", margs)
    # min and max are written as piecewise, as SBML before Level 3 Version 2 lacks them
    if op === max || op === min
        cmp = op === max ? "geq" : "leq"
        out = margs[1]
        for b in margs[2:end]
            out = SBML.MathApply("piecewise", [out, SBML.MathApply(cmp, [out, b]), b])
        end
        return out
    end
    # SBMLImporter imports SBML factorial(x) as gamma(1 + x)
    if op === SpecialFunctions.gamma
        return SBML.MathApply("factorial", [_to_math(only(args) - 1, ctx)])
    end
    # Nested, as SBMLImporter does not support piecewise with more than three arguments
    if op === sign
        x1 = only(margs)
        gt0 = SBML.MathApply("gt", [x1, SBML.MathVal(0)])
        lt0 = SBML.MathApply("lt", [x1, SBML.MathVal(0)])
        neg = SBML.MathApply("piecewise", [SBML.MathVal(-1), lt0, SBML.MathVal(0)])
        return SBML.MathApply("piecewise", [SBML.MathVal(1), gt0, neg])
    end
    if !haskey(FUNCTIONS_SBML, op)
        throw(SBMLSupport("Function $op in $x cannot be exported to SBML. Supported \
            functions are ifelse, log, log2, sqrt, min, max, sign, gamma and \
            $(join(sort(string.(keys(FUNCTIONS_SBML))), ", "))."))
    end
    fn = FUNCTIONS_SBML[op]
    if !(fn in NARY_SBML) && length(margs) != 1
        throw(SBMLSupport("Function $op in $x is called with $(length(margs)) arguments, \
            while its SBML equivalent $fn takes one argument."))
    end
    return SBML.MathApply(fn, margs)
end
