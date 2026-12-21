const GREEK_LETTERS = Dict{Char, String}(
    'α' => "alpha", 'β' => "beta", 'γ' => "gamma", 'δ' => "delta", 'ε' => "epsilon",
    'ϵ' => "epsilon", 'ζ' => "zeta", 'η' => "eta", 'θ' => "theta", 'ι' => "iota",
    'κ' => "kappa", 'λ' => "lambda", 'μ' => "mu", 'ν' => "nu", 'ξ' => "xi",
    'ο' => "omicron", 'π' => "pi", 'ρ' => "rho", 'σ' => "sigma", 'τ' => "tau",
    'υ' => "upsilon", 'φ' => "phi", 'ϕ' => "phi", 'χ' => "chi", 'ψ' => "psi",
    'ω' => "omega", 'Γ' => "Gamma", 'Δ' => "Delta", 'Θ' => "Theta", 'Λ' => "Lambda",
    'Ξ' => "Xi", 'Π' => "Pi", 'Σ' => "Sigma", 'Φ' => "Phi", 'Ψ' => "Psi", 'Ω' => "Omega",
)

# When writing math, libsbml turns names equal to these constants, ignoring case, into the
# constants (e.g. Pi becomes π), so they cannot be used as ids
const LIBSBML_CONSTANTS = ["exponentiale", "false", "pi", "true"]

# SBML ids (SIds) are ASCII [A-Za-z_][A-Za-z0-9_]*, while Catalyst allows unicode names
# (kₚ, α), hierarchical names (sys₊X) and arrays (X[1]). Unique ids are guaranteed via taken
function _sanitize_id(name::String, taken::Set{String})::String
    # Hierarchical separator and array elements, e.g. X[1, 2] -> X_1_2
    id = replace(name, "₊" => "__", ", " => "_", "[" => "_", "]" => "")
    # Transliterate, e.g. kₚ -> kp, Gᴾ -> GP and α -> alpha
    id = Unicode.normalize(id; compat = true)
    id = join(get(GREEK_LETTERS, c, string(c)) for c in id)
    id = map(c -> (isascii(c) && (isletter(c) || isdigit(c) || c == '_')) ? c : '_', id)
    # Julia (and thereby SBMLImporter) cannot read all-underscore names, which e.g. emoji
    # names become
    if all(==('_'), id)
        id *= "x"
    end
    if isdigit(id[1])
        id = "_" * id
    end
    if id in FORBIDDEN_IDS || lowercase(id) in LIBSBML_CONSTANTS
        id *= "_"
    end
    base, i = id, 1
    while id in taken
        id = "$(base)_$(i)"
        i += 1
    end
    push!(taken, id)
    return id
end

function _get_ids(rn::ReactionSystem, taken::Set{String})::Dict{Any, String}
    ids = Dict{Any, String}()
    for x in _scalarize([species(rn); nonspecies(rn); parameters(rn)])
        ids[x] = _sanitize_id(_name(x), taken)
    end
    for eq in MT.get_observed(rn)
        ids[Symbolics.unwrap(eq.lhs)] = _sanitize_id(_name(eq.lhs), taken)
    end
    return ids
end
