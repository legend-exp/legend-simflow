# AGENTS.md — Documentation

Sphinx-based. Build: `cd docs && make`. Config in `docs/source/conf.py`. See
`Makefile` for other useful targets.

## Structure

`docs/source/developer.md`: developer guide (environment, tests, code style,
docs build, new tier scripts, Numba caches, Git workflow).

User manual pages, in `docs/source/manual/` (`index.md` holds the toctree):

- `impurity-tuning.md`: tuning of the HPGe impurity profiles on data, a subpage
  of `par.md`;
- `meta.md`: overview of the input metadata that configures the production
  (layout, settings files, validity-based directories), with the subpages
  `meta-simulations.md` (simulations, geometry, run lists), `meta-steps.md`
  (step settings), `meta-hpge.md` (HPGe parameters) and `meta-pulse-shapes.md`
  (pulse-shape and impurity-tuning settings);
- `output.md`: description of the outputs of the production, format and
  contents, organized by step;
- `vtx.md`, `stp.md`, `par.md`, `opt.md`, `hit.md`, `evt.md` (with `cvt`),
  `pdf.md`: one page per workflow step, subpages of `pipeline.md`;
- `pipeline.md`: description of the workflow steps and what they do. No details
  about the output formats here, they go in `output.md`;
- `prod.md`: Simflow execution modes and configuration;
- `analysis.md`: how to read and analyse the output (LH5 files, TCM, `par`
  folder, event selections on simulations and data, pdfs);
- `setup.md`: high level setup of the Simflow, installation and main
  configuration file.
- `sites.md`: Computing site execution tips.
- `tips.md`: Collection of tips&tricks.
- `validation.md`: how to validate the output of the Simflow.

## Conventions

- Source in `docs/source/`, user manual under `manual/`
- `docs/tools/generate_rule_docs.py` generates the Snakemake rule reference from
  the rule docstrings
- Pages written in Markdown
- Use admonitions when appropriate, to highlight important messages to end
  users.
- Colon fences (`:::`) for sphinx directives like admonitions. Always add an
  empty line after the open and before the close of a `:::` block, otherwise
  `prettier` will re-wrap and break rendering
- Directive options (e.g. `:class:` of a custom-title `{admonition}`): put
  `<!-- prettier-ignore -->` on the line before the `:::` opening, otherwise
  `prettier` joins them to the title line
- Definition lists: blank line between term and `: definition`, otherwise
  `prettier` joins them. One paragraph per definition (`prettier` drops the
  indentation of nested content); flatten nested fields as dotted terms (e.g.
  `optical_maps.lar`)
- Always enable code block highlighting. Use `console` for shell commands
  (prompt delimiter `>`)
- Write LaTeX-formatted math when appropriate. MyST `dollarmath` is enabled so
  you can use `$...$` and `$$...$$` for inline and block math, respectively.
- Runids (including components) and tier names must be formatted as monospaced
  text.
- Document each function and Snakemake rule in its docstring; higher-level docs
  go in the user manual
- Avoid duplication between docstrings and manual when possible and rather xref
  docstrings (also from other packages through intersphinx). Keep details in the
  docstrings.
- All new pages must appear in a toctree — orphan pages cause build warnings
- API reference is auto-generated; do not write it by hand
- When updating documentation for something that has changed behavior, do not
  mention the old behavior, just document the feature as is
- In documenting a new feature in a general library or tool that was prompted by
  a specific application in a consumer software, do not mention that consumer

## Python docstring conventions

- NumPy-style docstrings
- Length follows complexity. Internal helpers (checks, conversions): a summary
  line, a short `Parameters` section and nothing else (no `Raises`, no restating
  the code)
- Do not document input/output types (taken from type annotations)
- Wrap prose at Ruff's default line length; never wrap the summary line
- Reference Python methods with Sphinx RST cross-reference roles
- Cross-reference methods from other packages via Intersphinx (mappings in
  `docs/source/conf.py`)

## Snakemake rule docstring conventions

- Start with a one-sentence imperative-style summary, then a blank line
- Summarize what the rule script/command does
- At the end, list which wildcards the rule uses
- Use Markdown syntax (rendered by the myst-parser Sphinx extension)
