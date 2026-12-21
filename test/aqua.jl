using Aqua
using SBMLExporter

@testset "Aqua" begin
    Aqua.test_ambiguities(SBMLExporter, recursive = false)
    Aqua.test_undefined_exports(SBMLExporter)
    Aqua.test_unbound_args(SBMLExporter)
    Aqua.test_stale_deps(SBMLExporter)
    Aqua.test_deps_compat(SBMLExporter)
    Aqua.find_persistent_tasks_deps(SBMLExporter)
    Aqua.test_piracies(SBMLExporter)
    Aqua.test_project_extras(SBMLExporter)
end
