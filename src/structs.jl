"""
    SBMLSupport(msg::String)

Error thrown when a `ReactionSystem` contains a feature that cannot be exported to SBML,
or that would simulate differently once the SBML file is imported (for example with
SBMLImporter.jl).
"""
struct SBMLSupport <: Exception
    msg::String
end

function Base.showerror(io::IO, err::SBMLSupport)
    print(io, "SBMLSupport: ", err.msg)
    return nothing
end

# The SBML ids and the initial (default) values of the variables of a ReactionSystem
struct ExportContext
    t::Any
    ids::Dict{Any, String}
    defaults::Dict{Any, Any}
end

# What validate_SBML needs to match the imported model to the exported one: the exported
# (flattened) ReactionSystem, the SBML ids of its variables and reactions, and the times of
# its discrete events with the condition t == c
struct ExportInfo
    rn::ReactionSystem
    ids::Dict{Any, String}
    reaction_ids::Vector{String}
    event_times::Vector{Float64}
end
