using SBMLExporter
using Documenter
using DocumenterVitepress

DocMeta.setdocmeta!(SBMLExporter, :DocTestSetup, :(using SBMLExporter); recursive = true)

makedocs(;
    modules = [SBMLExporter],
    sitename = "SBMLExporter.jl",
    repo = Remotes.GitHub("sebapersson", "SBMLExporter.jl"),
    authors = "Sebastian Persson, and contributors",
    checkdocs = :exports,
    warnonly = false,
    format = DocumenterVitepress.MarkdownVitepress(
        repo = "https://github.com/sebapersson/SBMLExporter.jl",
    ),
    pages = [
        "Home" => "index.md",
        "Tutorial" => "tutorial.md",
        "API" => "API.md",
        "Supported features" => "support.md",
        "FAQ" => "FAQ.md",
        "Contributing" => "CONTRIBUTING.md",
    ],
)

DocumenterVitepress.deploydocs(
    repo = "github.com/sebapersson/SBMLExporter.jl.git",
    target = "build", # this is where Vitepress stores its output
    devbranch = "main",
    branch = "gh-pages",
    push_preview = true,
)
