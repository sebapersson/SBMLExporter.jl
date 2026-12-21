using SBMLExporter, Test

sanitize(name, taken = Set{String}()) = SBMLExporter._sanitize_id(name, taken)

@testset "SBML ids" begin
    @test sanitize("X") == "X"
    @test sanitize("k_1") == "k_1"
    # Hierarchical names and unicode
    @test sanitize("inner₊X") == "inner__X"
    @test sanitize("kₚ") == "kp"
    @test sanitize("Gᴾ") == "GP"
    @test sanitize("α") == "alpha"
    @test sanitize("kα₁") == "kalpha1"
    @test sanitize("X★") == "X_"
    # Ids cannot start with a digit, nor be SBML reserved words
    @test sanitize("1X") == "_1X"
    @test sanitize("time") == "time_"
    @test sanitize("pi") == "pi_"
    # libsbml writes names equal to its constants, ignoring case, as the constants
    @test sanitize("Pᵢ") == "Pi_"
    @test sanitize("TRUE") == "TRUE_"
    @test sanitize("ExponentialE") == "ExponentialE_"
    # Array elements, and names that Julia cannot read (all underscores)
    @test sanitize("X[1]") == "X_1"
    @test sanitize("k[1, 2]") == "k_1_2"
    @test sanitize("😀") == "_x"
    # Unique ids
    taken = Set{String}()
    @test sanitize("kₚ", taken) == "kp"
    @test sanitize("kp", taken) == "kp_1"
    @test sanitize("kp", taken) == "kp_2"
end
