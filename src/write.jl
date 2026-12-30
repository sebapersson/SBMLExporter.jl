"""
    write_SBML(path::AbstractString, rn::ReactionSystem)::Nothing
    write_SBML(io::IO, rn::ReactionSystem)::Nothing
    write_SBML(rn::ReactionSystem)::String

Export the Catalyst `ReactionSystem` `rn` as an SBML (Level 3 Version 2) model, either to
the file `path`, to the stream `io`, or returned as a string.

An `SBMLSupport` error is thrown if `rn` contains a feature that cannot be represented in
SBML, or that would simulate differently once the SBML model is imported. For how models are
exported, and a full list of features that can and cannot be exported, see the
[supported features](@ref support) page.

To check that the exported model simulates as `rn`, use [`validate_SBML`](@ref).

## Example
```julia
using Catalyst, SBMLExporter
rn = @reaction_network begin
    @parameters k1 = 1.0 k2 = 0.5
    @species X(t) = 2.0 Y(t) = 0.0
    k1, 2X --> Y
    k2, Y --> 0
end
# Write to file
write_SBML("model.xml", rn)
# Get as string
sbml_str = write_SBML(rn)
```
"""
function write_SBML(path_or_io::Union{AbstractString, IO}, rn::ReactionSystem)::Nothing
    # Written by Julia, as libsbml writes CRLF line endings on Windows. This way, the file
    # has the same content on all platforms
    write(path_or_io, write_SBML(rn))
    return nothing
end
write_SBML(rn::ReactionSystem)::String = _sbml_string(_reactionsystem_to_SBML(rn))

function _sbml_string(model::SBML.Model)::String
    return _write_sbml(model) do doc
        unsafe_string(ccall(SBML.sbml(:writeSBMLToString), Cstring, (SBML.VPtr,), doc))
    end
end

#=
    SBML requires species that appear in a kinetic law, but are not reactants or products,
    to be listed as reaction modifiers. SBML.Reaction has no modifiers, therefore the
    modifiers are added to the libsbml document created by SBML.jl before it is written.
    Mirrors SBML.writeSBML
=#
function _write_sbml(write_doc::Function, model::SBML.Model)
    doc = SBML._create_doc(model)
    try
        model_ptr = SBML.model_to_sbml!(doc, model)
        _add_modifiers!(model_ptr, model)
        return write_doc(doc)
    finally
        ccall(SBML.sbml(:SBMLDocument_free), Cvoid, (SBML.VPtr,), doc)
    end
end

function _add_modifiers!(model_ptr::SBML.VPtr, model::SBML.Model)::Nothing
    for (id, reaction) in model.reactions
        modifiers = _get_modifiers(reaction, model)
        isempty(modifiers) && continue
        reaction_ptr = ccall(
            SBML.sbml(:Model_getReactionById), SBML.VPtr, (SBML.VPtr, Cstring), model_ptr,
            id
        )
        for species_id in modifiers
            modifier_ptr = ccall(
                SBML.sbml(:Reaction_createModifier), SBML.VPtr, (SBML.VPtr,), reaction_ptr
            )
            res = ccall(
                SBML.sbml(:SpeciesReference_setSpecies), Cint, (SBML.VPtr, Cstring),
                modifier_ptr, species_id
            )
            res == 0 || error("Setting modifier $(species_id) of reaction $(id) failed")
        end
    end
    return nothing
end

function _get_modifiers(reaction::SBML.Reaction, model::SBML.Model)::Vector{String}
    isnothing(reaction.kinetic_math) && return String[]
    ids = Set{String}()
    _get_math_ids!(ids, reaction.kinetic_math)
    in_reaction = Set(sr.species for sr in [reaction.reactants; reaction.products])
    return sort([id for id in ids if haskey(model.species, id) && !(id in in_reaction)])
end

_get_math_ids!(ids::Set{String}, math::SBML.MathIdent) = push!(ids, math.id)
function _get_math_ids!(ids::Set{String}, math::SBML.MathApply)
    for arg in math.args
        _get_math_ids!(ids, arg)
    end
    return ids
end
_get_math_ids!(ids::Set{String}, ::SBML.Math) = ids
