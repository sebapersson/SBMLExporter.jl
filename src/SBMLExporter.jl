module SBMLExporter

using Catalyst: Catalyst, ReactionSystem, @reaction_network, species, nonspecies, reactions,
    nonreactions, parameters, oderatelaw
import ModelingToolkitBase as MT
using PrecompileTools: @setup_workload, @compile_workload
using SBML: SBML
using SBMLImporter: SBMLImporter
import SciMLBase
import SpecialFunctions
import SymbolicIndexingInterface as SII
import SymbolicUtils
using SymbolicUtils: iscall, operation, arguments, issym
import Symbolics
import Unicode

include("structs.jl")

# SBML reserved words and SBMLImporter keywords that cannot be used as SBML ids
const FORBIDDEN_IDS = ["true", "false", "time", "pi", "Inf", "NaN", "Differential"]

include("checks.jl")
include("common.jl")
include("events.jl")
include("ids.jl")
include("math.jl")
include("model.jl")
include("reactions.jl")
include("rules.jl")
include("species_parameters.jl")
include("validate.jl")
include("write.jl")

@setup_workload begin
    rn = @reaction_network begin
        @parameters k1 = 1.0 k2 = 0.5
        @species X(t) = 2.0 Y(t) = 0.0
        @continuous_events [X ~ 1.0] => [X => X + 1.0]
        k1, 2X --> Y
        mm(Y, k1, k2), Y --> 0
    end
    @compile_workload begin
        write_SBML(rn)
    end
end

export write_SBML, validate_SBML

end
