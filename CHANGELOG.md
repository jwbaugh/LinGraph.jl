# LinGraph changelog

Newest first.  The current version is always in `LinGraph/`; before each
update, the folder is copied to `old/LinGraph-<version>/`.  Versions are
MAJOR.MINOR.PATCH: the last number for fixes, the middle for new features;
1.0.0 when students first get it (S27).

## 0.5.5 (2026-12-29)

- `setup/ce337.jl` also installs PlutoUI (sliders and the table of contents)
  in the course environment, and checks that it loads.  Course notebooks such
  as `diffeq.jl` need it there; without it they work only on a computer that
  has PlutoUI in Julia's default environment.
- Anyone who has already run the setup line can run it again to add it.
- No change to LinGraph itself.

## 0.5.4 (2026-12-10)

From the first full run on a fresh Windows 11 (about 20 minutes; the
setup used 2.3 GB; the Mac host ran out of disk partway).

- `setup/ce337.jl`, step 1 also checks free disk space: stops below 3 GB
  before downloading anything, warns below 5 GB.
- Step messages match where the time goes: packages compile as they are
  added, so step 3 (10 to 15 minutes) and step 4 (a few minutes) are the
  long ones, and step 5 only finishes what is left.
- No change to LinGraph itself.

## 0.5.3 (2026-12-10)

- New `setup/ce337.jl`: the course setup, run by students with one line in
  Julia (see the README).  Six steps, each announced: checks the Julia
  version (1.13), makes the folder ce337 in the home folder, sets up the
  shared environment ce337 (LinGraph from GitHub, Plots, GraphViz,
  Symbolics, Latexify), installs Pluto in Julia's default environment,
  compiles, and checks (a small model, a drawing, a plot).  A failed step
  says which and where to look in the setup guide; running it again is safe.
- No change to LinGraph itself.

## 0.5.2 (2026-12-08)

Found while converting the S26 tuned-mass-damper notebook (Rowell 14.23).

- Fix: the report header could show the previous version.  Julia keeps a
  compiled copy of the package and rebuilds it only when a source file
  changes; the version comes from `Project.toml`, which it did not watch, so
  after 0.5.1 (a test-only change) the header still said 0.5.0.
  `Project.toml` is now watched (`include_dependency`).
- Branch equations with decimal values print 6 significant digits, as the
  state-equation table does: `2.74265e+08 v_m₁`, not `2.7426538396162236e8 v_m₁`.

## 0.5.1 (2026-12-07)

- Test fix only: `report_tests` measured the walkthrough's width with Julia's
  color codes included, so `] test` in a color terminal reported a 105-column
  line that is really 79.  The walkthrough now runs with `--color=no`, any
  color codes are stripped before measuring, and a failure prints the line.

## 0.5.0 (2026-12-07)

LinGraph is now a Julia package, published at
https://github.com/jwbaugh/LinGraph.jl.  Results are unchanged.

- Layout: `Project.toml`; the core files in `src/`; the optional layers in
  `ext/` as package extensions (`LinGraphSymbolicsExt`, `LinGraphGraphVizExt`,
  `LinGraphLatexifyExt`).  `using LinGraph, GraphViz` switches the drawing on;
  no more `include("graphviz.jl")` and the like.
- `subst` is now defined in the core (as `to_dot` already was) and filled in
  by the Symbolics extension, so `using LinGraph, Symbolics` gives it.
- `LINGRAPH_VERSION` is read from `Project.toml`, the one place the version
  is written.
- `load.jl` and `test/load_tests.jl` are gone: `using LinGraph` loads once per
  session by itself.  Restart Julia after the folder changes (or use Revise).
- Tests: `] test LinGraph` runs every test file (`test/runtests.jl`); the old
  `runtests.jl` hand checks are now `test/core_tests.jl`.  The walkthrough
  width check now captures the logged notes too (in 0.4.3 they went to the
  screen unchecked), and test files end with `nothing`, so including one in
  the REPL no longer prints the module.
- Examples: `julia --project examples/walkthrough.jl` in the LinGraph folder;
  the walkthrough's dependent-store equations are indented like the rest.
  The Pluto demo activates the package folder in its first cell.
- README: installing from GitHub into a shared `ce337` environment;
  developing from the Dropbox folder with `Pkg.develop`; releasing.
- `.gitignore` (`.DS_Store`, `Manifest.toml`).
- MIT license (`LICENSE`), © 2026 John Baugh; author jwb@ncsu.edu in `Project.toml`.

## 0.4.3 (2026-12-07)

- `examples/walkthrough.jl` prints plain numbers and stays within 79
  columns: matrices as `[-1/4 -1/2; 8 0]` instead of
  `Rational{Int64}[-1//4 -1//2; 8 0]`, names without colons, `x_p = [0, 1]`
  instead of `0.9999999999999998`, shorter step titles.
- New exported `fmt(M)` for vectors and matrices (one line, plain numbers),
  alongside the existing `fmt(x)` for numbers.
- Branch equations print `1/2` instead of `1//2`.
- Logged notes (tree notes, excess states, augment repeats) are wrapped to
  fit within 79 columns.
- Tests: report_tests runs the walkthrough and checks its width and numbers;
  excess_tests reads whole log messages, since notes now span lines.

## 0.4.2 — 2026-12-07

- New `load.jl`: loads LinGraph once per Julia session, and warns when the
  folder holds a different version from the one loaded ("Restart Julia to
  load it").  Before, a REPL left open across an update kept running the old
  version without saying so.  The examples now load through it.
- MODES: the ωn and ζ columns appear only when there is an oscillating mode.

## 0.4.1 — 2026-12-07

Layout only; no results change.

- Report lines kept within 79 columns: notes, tree and link lists, and long
  branch equations wrap (equations break before a + or − term).
- MODES: ωn and ζ in their own columns; a complex pair written once as a ± bi;
  a zero eigenvalue reads "constant: free motion, integral, excess state".
- BRANCHES: the column header "TREE/LINK" is now "IN"; a two-port side's role
  reads "two-port side 1".
- Displaying a System (e.g. at the REPL) shows the report's state table with
  plain numbers (-1/4, not -1//4).
- examples/reports.jl no longer prints a System at the end.
- A test checks that reports of seven models, small to the shear building,
  stay within 79 columns.

## 0.4.0 — 2026-12-07

First numbered version of the rewrite of lingraph.jl 0.3 (Apr 2026, in
`s26/julia/lg`).  The 0.3 calls (`get_devices`, `get_branches`,
`assemble_state`, `subst`, `to_dot`, the `particular_*` functions) still work.

- Core needs only Julia's standard library; optional layers: `symbolic.jl`
  (Symbolics), `graphviz.jl` (GraphViz), `latex.jl` (Latexify).
- Normal tree in Rowell's order, with his transformer swap and the
  both-or-neither rule for gyrators; one reference node per piece.
- Dependent energy stores allowed: ẋ = A x + B u + E u̇.
- Outputs y = C x + D u + F u̇ for any branch variable; `augment` and
  `integral` for displacements.
- Exponential solutions for constant, ramp and harmonic inputs (harmonic
  formulas corrected from 0.3); polynomial particular solutions when A is
  singular.
- Excess states and other invariants noted.
- `report` (fixed-format text, all nine checks always listed) and
  `latex_report` (Markdown with typeset math, for Pluto).
- Drawing: `rows=` for node rows, `save_graph` to .svg, .pdf, .png.
- Fixed before release: a model with no independent states crashed.

Earlier, unnumbered stages (Nov 22–23, 2026) are summarized in the project
notes; the last one handed over is kept as `old/lingraph2/`.
