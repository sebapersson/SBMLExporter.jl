using SafeTestsets

core_only = get(ENV, "CORE_ONLY", "false") == "true"

@safetestset "Aqua Quality Check" begin
    include("aqua.jl")
end

@safetestset "SBML ids" begin
    include("ids.jl")
end

@safetestset "Math" begin
    include("math.jl")
end

@safetestset "Roundtrip" begin
    include("roundtrip.jl")
end

@safetestset "Unsupported features" begin
    include("errors.jl")
end

# With CORE_ONLY, a subset of the event matrix is tested
@safetestset "Events" begin
    include("events.jl")
end

@safetestset "Validation" begin
    include("validate.jl")
end

if !core_only
    @safetestset "Large and published models" begin
        include("large_models.jl")
    end

    @safetestset "SBML semantic test-suite" begin
        include("semantic_testsuite.jl")
    end

    @safetestset "SBML stochastic test-suite" begin
        include("stochastic_testsuite.jl")
    end
end
