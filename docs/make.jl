# ------------------------------------------------------------------------------
# documentation
# ------------------------------------------------------------------------------

using Documenter, DocumenterCitations, DocumenterTools, Markdown, Pulvis
DocMeta.setdocmeta!(Pulvis, :DocTestSetup, :(using Pulvis, LinearAlgebra); recursive = true)

# The DOCSARGS environment variable can be used to pass additional arguments to make.jl.
# This is useful on CI, if you need to change the behavior of the build slightly but you
# can not change the .travis.yml or make.jl scripts any more (e.g. for a tag build).
if haskey(ENV, "DOCSARGS")
    for arg ∈ split(ENV["DOCSARGS"])
        (arg in ARGS) || push!(ARGS, arg)
    end
end

# ------------------------------------------------------------------------------
# make
# ------------------------------------------------------------------------------

bib = CitationBibliography(joinpath(@__DIR__, "src/references.bib"))
makedocs(
    bib;
    modules = [LFAToolkit],
    clean = false,
    strict = true,
    sitename = "Pulvis.jl",
    authors = "Jeremy L Thompson",
    format = Documenter.HTML(;
        # Use clean URLs, unless built as a "local" build
        prettyurls = !("local" in ARGS),
        canonical = "https://jeremylt.github.io/Pulvis.jl/stable/",
        highlights = ["yaml"],
    ),
    pages = [
        "Introduction" => "index.md",
        "Mathematical Background" => "background.md",
        "Examples" => "examples.md",
        "Public API" => "public.md",
        "Private API" => "private.md",
        "Release Notes" => "release_notes.md",
        "References" => "references.md",
    ],
)

# ------------------------------------------------------------------------------
# deploy
# ------------------------------------------------------------------------------

deploydocs(;
    repo = "github.com/jeremylt/Pulvis.jl.git",
    devbranch = "main",
    target = "build",
    push_preview = true,
)

# ------------------------------------------------------------------------------
