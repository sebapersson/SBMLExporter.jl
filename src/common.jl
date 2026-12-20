# SymbolicUtils v4 stores numbers as symbolic Const nodes
function _unwrap(x)
    x = Symbolics.unwrap(x)
    return SymbolicUtils.isconst(x) ? SymbolicUtils.unwrap_const(x) : x
end

_is_array_element(x)::Bool = iscall(x) && operation(x) === getindex

# Array elements are named as in Catalyst, e.g. X[1]
function _name(x)::String
    x = _unwrap(x)
    if _is_array_element(x)
        array, indices = arguments(x)[1], _unwrap.(arguments(x)[2:end])
        return "$(_name(array))[$(join(indices, ", "))]"
    end
    return string(Symbolics.getname(x))
end

# A variable is a symbol (parameter), a symbol called with the independent variable, or an
# element of an array variable (e.g. X[1] of @species (X(t))[1:2])
function _is_variable(x)::Bool
    x = _unwrap(x)
    issym(x) && return true
    iscall(x) || return false
    op, args = operation(x), arguments(x)
    issym(op) && return length(args) == 1
    _is_array_element(x) || return false
    return _is_variable(args[1]) && all(i -> _unwrap(i) isa Integer, args[2:end])
end

# Array variables (e.g. @parameters k[1:2]) are exported as their elements
function _scalarize(xs)::Vector{Any}
    out = Any[]
    for x in Symbolics.unwrap.(xs)
        if Symbolics.symtype(x) <: AbstractArray
            append!(out, Symbolics.unwrap.(vec(collect(Symbolics.scalarize(x)))))
        else
            push!(out, x)
        end
    end
    return out
end

# Time-dependent parameters (e.g. @discretes p(t)), which events can change
function _is_time_dependent(p)::Bool
    p = _unwrap(p)
    _is_array_element(p) && return _is_time_dependent(arguments(p)[1])
    return iscall(p)
end

_is_zero(x)::Bool = (x = _unwrap(x); x isa Number && iszero(x))

_is_differential(x)::Bool = iscall(x) && operation(x) isa Symbolics.Differential

_is_pre(x)::Bool = iscall(x) && operation(x) isa MT.Pre

# Collect the variables in x. Variables inside Pre(...) are only collected if
# include_pre = true, as Pre(x) refers to the value before an event
function _get_vars(x; include_pre::Bool = true)::Set{Any}
    out = Set{Any}()
    _get_vars!(out, _unwrap(x), include_pre)
    return out
end
function _get_vars!(out::Set{Any}, x, include_pre::Bool)::Nothing
    x = _unwrap(x)
    x isa Number && return nothing
    if _is_variable(x)
        push!(out, x)
        return nothing
    end
    iscall(x) || return nothing
    _is_pre(x) && !include_pre && return nothing
    for arg in arguments(x)
        _get_vars!(out, arg, include_pre)
    end
    return nothing
end

# Initial (default) values of all variables. Bindings take precedence over initial
# conditions, which take precedence over the u0 and parameter maps file parsers such as
# SBMLImporter store as metadata (Catalyst.get_u0_map, Catalyst.get_parameter_map)
function _get_defaults(rn::ReactionSystem)::Dict{Any, Any}
    defaults = Dict{Any, Any}()
    sources = [
        something(Catalyst.get_parameter_map(rn), []),
        something(Catalyst.get_u0_map(rn), []),
        MT.get_initial_conditions(rn), MT.get_bindings(rn),
    ]
    for source in sources, (x, value) in source
        x, value = Symbolics.unwrap(x), _unwrap(value)
        defaults[x] = value
        # The values of array variables are given to their elements
        if Symbolics.symtype(x) <: AbstractArray && value isa AbstractArray
            for (xi, vi) in zip(_scalarize([x]), vec(value))
                defaults[xi] = _unwrap(vi)
            end
        end
    end
    return defaults
end

_default(ctx::ExportContext, x) = get(ctx.defaults, Symbolics.unwrap(x), nothing)

# Substitute assignment-type equations (observables) recursively, so an expression is
# written in terms of unknowns and parameters
function _expand(x, subs::Dict{Any, Any})
    x = _unwrap(x)
    isempty(subs) && return x
    for _ in 1:(length(subs) + 1)
        x_new = _unwrap(Symbolics.substitute(x, subs))
        isequal(x_new, x) && return x
        x = x_new
    end
    return x
end
