# Model features without an SBML equivalent
function _check_model(rn::ReactionSystem)::Nothing
    sivs = Catalyst.get_sivs(rn)
    if !isempty(sivs)
        throw(SBMLSupport("The model has the spatial independent variables \
            $(join(_name.(sivs), ", ")), which cannot be represented in SBML."))
    end
    for p in parameters(rn)
        Symbolics.symtype(Symbolics.unwrap(p)) <: SymbolicUtils.FnType || continue
        throw(SBMLSupport("The parameter $(_name(p)) is a function (a functional \
            parameter), which cannot be represented in SBML."))
    end
    if !isempty(MT.get_brownians(rn))
        throw(SBMLSupport("The model has Brownian noise terms (@brownians), which \
            cannot be represented in SBML."))
    end
    if :poissonians in fieldnames(typeof(rn)) && !isempty(getfield(rn, :poissonians))
        throw(SBMLSupport("The model has Poisson noise terms, which cannot be \
            represented in SBML."))
    end
    if !isempty(MT.get_jumps(rn))
        throw(SBMLSupport("The model has jumps that are not reactions (e.g. \
            ConstantRateJump or VariableRateJump), which cannot be represented in SBML. \
            Write them as reactions instead."))
    end
    return nothing
end
