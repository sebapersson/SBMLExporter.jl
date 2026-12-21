function _get_reactions(
        rn::ReactionSystem, ctx::ExportContext, taken::Set{String},
        initial_assignments::Dict{String, SBML.Math}
    )::Tuple{Dict{String, SBML.Reaction}, Vector{String}}
    combinatoric = Symbolics.unwrap(Catalyst.get_combinatoric_ratelaws(rn))
    constant_parameters = Set(
        p for p in _scalarize(parameters(rn)) if !_is_time_dependent(p)
    )
    # What the rate constant of a mass action reaction can depend on in SBMLImporter
    rate_constants = Set{Any}(p for p in constant_parameters if !Catalyst.isconstant(p))
    push!(rate_constants, Symbolics.unwrap(Catalyst.get_iv(rn)))
    sbml_reactions = Dict{String, SBML.Reaction}()
    # The id of each reaction, in the order of reactions(rn)
    reaction_ids = String[]
    for (i, rx) in enumerate(reactions(rn))
        _check_reaction(rx, combinatoric, constant_parameters)
        _check_jump_propensity(rx, combinatoric, rate_constants)
        id = _sanitize_id("R$(i)", taken)
        push!(reaction_ids, id)
        reactants = _get_species_references(
            rx.substrates, rx.substoich, "$(id)_reactant", ctx, taken, initial_assignments
        )
        products = _get_species_references(
            rx.products, rx.prodstoich, "$(id)_product", ctx, taken, initial_assignments
        )
        # The Catalyst ODE rate law, which for amounts in a unit volume equals the SBML
        # kinetic law
        ratelaw = oderatelaw(rx; combinatoric_ratelaw = combinatoric)
        sbml_reactions[id] = SBML.Reaction(;
            reactants, products, reversible = false, kinetic_math = _to_math(ratelaw, ctx)
        )
    end
    return sbml_reactions, reaction_ids
end

# A symbolic stoichiometry is given by an initial assignment to the species reference id,
# hence it is constant, as in Catalyst
function _get_species_references(
        xs, stoichs, prefix::String, ctx::ExportContext, taken::Set{String},
        initial_assignments::Dict{String, SBML.Math}
    )::Vector{SBML.SpeciesReference}
    species_references = SBML.SpeciesReference[]
    for (x, n) in zip(xs, stoichs)
        species = ctx.ids[Symbolics.unwrap(x)]
        n = _unwrap(n)
        if n isa Real
            stoichiometry = Float64(n)
            ref = SBML.SpeciesReference(; species, stoichiometry, constant = true)
        else
            id = _sanitize_id("$(prefix)_$(species)_stoichiometry", taken)
            initial_assignments[id] = _to_math(n, ctx)
            ref = SBML.SpeciesReference(; id, species, constant = true)
        end
        push!(species_references, ref)
    end
    return species_references
end

function _check_reaction(rx, combinatoric::Bool, constant_parameters::Set)::Nothing
    for n in [rx.substoich; rx.prodstoich]
        _unwrap(n) isa Real && continue
        # SBML stoichiometries given by initial assignments are constant
        not_constant = [x for x in _get_vars(n) if !(x in constant_parameters)]
        isempty(not_constant) && continue
        throw(SBMLSupport("Reaction $rx has the stoichiometry $n, which depends on \
            $(join(_name.(not_constant), ", ")). Only stoichiometries that depend on \
            constant parameters are supported, not stoichiometries that depend on time, \
            species, variables or time-dependent parameters."))
    end
    # As in Catalyst.oderatelaw, combinatoric rate laws require integer substrate
    # stoichiometries, as the rate law is divided by factorial(n). Symbolic stoichiometries
    # must have an integer type (e.g. @parameters n::Int64). Without =>, the jump
    # propensity of a reaction with a non-integer or symbolic substrate stoichiometry
    # cannot be exported (_check_jump_propensity), hence the advice to use =>
    for n in _unwrap.(combinatoric ? rx.substoich : [])
        if n isa Number
            n isa Integer && continue
            fix = "use integer stoichiometries, or `combinatoric_ratelaws = false` for the \
                model (`@combinatoric_ratelaws false` in the DSL) with the reaction \
                written with `=>` and its rate law written out (e.g. \
                `k*X^2.5, 2.5X => Y`)"
        else
            (rx.only_use_rate || Symbolics.symtype(n) <: Integer) && continue
            fix = "replace $(n) by an integer number (e.g. `3X` instead of `n*X`), write \
                the reaction with `=>` and its rate law written out (e.g. \
                `k*X^n, n*X => Y`), or use `combinatoric_ratelaws = false` for the model \
                (`@combinatoric_ratelaws false` in the DSL)"
        end
        throw(SBMLSupport("Reaction $rx has the substrate stoichiometry $n, which is not \
            an integer. With combinatoric rate laws, Catalyst requires integer substrate \
            stoichiometries, as the rate law is divided by the factorial of the \
            stoichiometry. To export the model, $(fix)."))
    end
    if Catalyst.hasnoisescaling(rx)
        throw(SBMLSupport("Reaction $rx has noise scaling, which only affects SDE \
            (chemical Langevin) simulations and cannot be represented in SBML."))
    end
    return nothing
end

# In jump simulations, Catalyst uses the propensity jumpratelaw(rx), e.g. k*X*(X-1)/2 for
# k, 2X --> Y, while the rate is used as written for reactions with =>. SBMLImporter imports
# a kinetic law as a mass action reaction, with the Catalyst propensity, if it is the ODE
# rate law of one: a rate constant that depends only on constant parameters and time, times
# the substrates, with integer stoichiometries (boundary condition and constant species are
# not substrates in SBMLImporter). Otherwise, the kinetic law is used as propensity. For
# jump simulations of the exported model to match, these propensities must be equal
function _check_jump_propensity(rx, combinatoric::Bool, rate_constants::Set)::Nothing
    substoich = _unwrap.(rx.substoich)
    integer_stoichiometries = all(
        n -> n isa Number && isinteger(n), [substoich; _unwrap.(rx.prodstoich)]
    )
    rate = Catalyst.expand_registered_functions(_unwrap(rx.rate))
    if rx.only_use_rate
        integer_stoichiometries || return nothing
        substrates = [
            (x, Int(n)) for (x, n) in zip(rx.substrates, substoich)
                if !_is_boundary(x)
        ]
        any(((_, n),) -> n > 1, substrates) || return nothing
        _is_zero(rate) && return nothing
        c = Symbolics.simplify(rate / prod(_unwrap(x)^n for (x, n) in substrates))
        _depends_only_on(c, rate_constants) || return nothing
        coefficient = combinatoric ? prod(factorial(n) for (_, n) in substrates) : 1
        c_massaction = Symbolics.simplify(c * coefficient)
        propensity = c * prod(_falling_factorial(x, n) for (x, n) in substrates)
        throw(SBMLSupport("Reaction $rx uses its rate as written (`=>`), but the rate \
            has the form of a mass action ODE rate law, so SBMLImporter imports it as a \
            mass action reaction with rate constant $(c_massaction), which in jump \
            simulations has the propensity $(propensity). As Catalyst instead uses the \
            rate as propensity, jump simulations of the exported model would differ, while \
            ODE simulations would match. To export the model, write the reaction as a mass \
            action reaction (`-->`) with rate constant $(c_massaction), which has the same \
            ODE rate law."))
    end
    all(n -> isequal(n, 1), substoich) && return nothing
    # Catalyst has no jump propensity for symbolic stoichiometries of non-integer type
    any(n -> !(n isa Number) && !(Symbolics.symtype(n) <: Integer), substoich) &&
        return nothing
    if integer_stoichiometries && !any(_is_boundary, rx.substrates) &&
            _depends_only_on(rate, rate_constants)
        return nothing
    end
    propensity = Catalyst.jumpratelaw(rx; combinatoric_ratelaw = combinatoric)
    ode_ratelaw = oderatelaw(rx; combinatoric_ratelaw = combinatoric)
    sides = replace(chopprefix(string(rx), "$(rx.rate), "), " --> " => " => ")
    # With integer numbers as stoichiometries, the reaction would be a mass action reaction
    symbolic = unique([n for n in [substoich; _unwrap.(rx.prodstoich)] if !(n isa Number)])
    integer_fix = ""
    if !isempty(symbolic) && !any(_is_boundary, rx.substrates) &&
            _depends_only_on(rate, rate_constants)
        integer_fix = " Alternatively, replace $(join(symbolic, ", ")) by integer \
            numbers (e.g. `3X` instead of `n*X`), which makes the reaction a mass action \
            reaction."
    end
    throw(SBMLSupport("Reaction $rx has the jump propensity $(propensity) in Catalyst, \
        which differs from its ODE rate law $(ode_ratelaw). The ODE rate law is exported \
        as the SBML kinetic law, which SBMLImporter uses as propensity, as the reaction \
        is not a mass action reaction (with a rate that depends only on constant \
        parameters and time, integer stoichiometries, and no boundary condition or \
        constant species as substrates). Jump simulations of the exported model would \
        therefore differ, while ODE simulations would match. To export the model, write \
        the reaction with `=>`, which uses the rate as written in both ODE and jump \
        simulations, e.g. `$(ode_ratelaw), $(sides)` keeps the ODE rate law.\
        $(integer_fix)"))
end

_is_boundary(x)::Bool = Catalyst.isbc(x) || Catalyst.isconstant(x)

# x*(x - 1)*...*(x - n + 1)
_falling_factorial(x, n::Integer) = prod(_unwrap(x) - i for i in 0:(n - 1))

_depends_only_on(x, variables::Set)::Bool = all(in(variables), _get_vars(x))
