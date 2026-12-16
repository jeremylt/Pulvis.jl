# ------------------------------------------------------------------------------
# formatter
# ------------------------------------------------------------------------------

using Pkg
Pkg.add("JuliaFormatter")
using JuliaFormatter

# ------------------------------------------------------------------------------
# run JuliaFormatter
# ------------------------------------------------------------------------------

format([
        "src",
        "test",
        "examples",
        # "docs"
    ],
    align_assignment = true,
    always_use_return = true,
    always_for_in = true,
    for_in_replacement = "∈",
    format_docstrings = false,
    separate_kwargs_with_semicolon = true,
    whitespace_ops_in_indices = true,
    whitespace_typedefs = true,
)

# ------------------------------------------------------------------------------
