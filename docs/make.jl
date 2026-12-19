using BayesianWorkflowTuringPlutoSupport, Documenter

# Activates the CmdStan extension, so its docstrings are included as well.
using CmdStan

makedocs(
    sitename = "BayesianWorkflowTuringPlutoSupport.jl",
    authors = "Rob Goedman and contributors.",
    modules = [BayesianWorkflowTuringPlutoSupport, Base.get_extension(BayesianWorkflowTuringPlutoSupport, :CmdStanExt)],
    checkdocs = :exports,
    repo = Remotes.GitHub("BayesianWorkflowCmdStanJulia", "BayesianWorkflowTuringPlutoSupport.jl"),
    format = Documenter.HTML(prettyurls = haskey(ENV, "GITHUB_ACTIONS"), edit_link = "main"),
    pages = [
        "Home" => "index.md",
        "Contents" => "contents.md",
        "Example" => "example.md",
        "Functions" => "functions.md",
    ],
)

deploydocs(
    repo = "github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl.git",
    devbranch = "main",
    push_preview = true,
)
