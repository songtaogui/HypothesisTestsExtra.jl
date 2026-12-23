# Documentation dependencies

Commit `package.json` and `package-lock.json` together. DocumenterVitepress uses
these files instead of generating a temporary frontend dependency manifest.

The current theme uses VitePress 1.6.4. Both the Nolebase enhanced-readabilities
plugin and its transitive `@nolebase/ui` dependency are pinned to 2.15.0, which
supports VitePress 1. Newer Nolebase releases can require VitePress 2; update
these packages together with the theme rather than using `--force` or
`--legacy-peer-deps` to bypass peer dependency checks.

After changing frontend dependencies, validate a clean `npm ci` in this directory
and a full `julia --project=docs docs/make.jl` build from the repository root.
The `HTE_DOCS_HTML=true` validation mode does not exercise the VitePress frontend.
