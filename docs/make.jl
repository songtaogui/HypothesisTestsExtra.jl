using Documenter
using DocumenterVitepress
using HypothesisTestsExtra
using DataFrames
using CategoricalArrays

html_validation = get(ENV, "HTE_DOCS_HTML", "false") == "true"
documentation_format = html_validation ? Documenter.HTML(prettyurls=false) :
    DocumenterVitepress.MarkdownVitepress(
        repo = "github.com/songtaogui/HypothesisTestsExtra.jl",
        devbranch = "master",
        devurl = "dev"
    )

makedocs(
    sitename = "HypothesisTestsExtra.jl",
    modules  = [HypothesisTestsExtra, Base.get_extension(HypothesisTestsExtra, :HypothesisTestsExtraDataFramesExt)],
    build = get(ENV, "HTE_DOCS_BUILD", joinpath(@__DIR__, "build")),
    format = documentation_format,
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "Quick start" => "man/getstarted.md",
            "Additional Test methods" => "man/newtests.md",
            "Post-Hoc Analysis Guide" => "man/posthoc_theory.md",
            "DataFrame Integration" => "man/dataframes.md",
            "v0.4.0 Validation and Migration" => "man/v0.4.0.md",
        ],
        "API Reference" => "lib/public.md"
    ],
    warnonly=true,
)

if !html_validation && get(ENV, "HTE_DOCS_DEPLOY", "false") == "true"
    DocumenterVitepress.deploydocs(;
        repo = "github.com/songtaogui/HypothesisTestsExtra.jl",
        target = joinpath(@__DIR__, "build"),
        branch = "gh-pages",
        devbranch = "master",
        push_preview = true,
    )
end
