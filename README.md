# LinGraph: linear graphs to state equations (CE 337)

Version 0.5.5 (see `CHANGELOG.md`; `LINGRAPH_VERSION` in Julia, read from `Project.toml`).

A rewrite of `lingraph.jl` (v0.3), in layers: small things need only Julia's
standard library; symbolic matrices and drawings are optional extras.

## Installing

Students run one line in Julia, which downloads and runs `setup/ce337.jl`
(it checks the Julia version, makes a ce337 folder, sets up the course
environment, installs Pluto, compiles, and checks that everything works):

```julia
import Downloads; include(Downloads.download("https://raw.githubusercontent.com/jwbaugh/LinGraph.jl/main/setup/ce337.jl"))
```

By hand, the same thing: LinGraph is a Julia package kept on GitHub (not in
Julia's registry), so it is added by its address, once, in the shared course
environment `ce337`:

```julia
import Pkg
Pkg.activate("ce337"; shared=true)
Pkg.add(url="https://github.com/jwbaugh/LinGraph.jl")
Pkg.add(["Plots", "PlutoUI", "GraphViz", "Symbolics", "Latexify"])   # optional extras
```

Then every notebook or session starts with

```julia
import Pkg; Pkg.activate("ce337"; shared=true)
using LinGraph
```

`Pkg.update("LinGraph")` fetches a newer version.  Don't update Julia itself
during the semester: a new Julia means every package compiles again.

## The core and three optional extensions

| Part | Needs | Gives |
|---|---|---|
| core (`src/`) | Julia's standard library only | normal tree, checks, exact or float A, B, E, outputs, exponential solutions, `report`, `latex_report`, `dot_source` |
| `ext/LinGraphSymbolicsExt.jl` | `using Symbolics` | symbolic A, B, E from `@variables` labels; `subst` |
| `ext/LinGraphGraphVizExt.jl` | `using GraphViz` | `to_dot` draws the graph, tree in heavy lines; `save_graph` writes .svg, .pdf, .png |
| `ext/LinGraphLatexifyExt.jl` | `using Symbolics, Latexify` | typesets symbolic entries in `latex_report` (-b/m as a fraction) |

An extension switches on by itself when its package is loaded alongside
LinGraph: `using LinGraph, GraphViz` and `to_dot` works.  Each one only adds
methods to functions the core defines (`cleanup`, `lsolve`, `numeric`,
`to_dot`, `save_graph`, `subst`, `tex`).  Plotting is left to the notebook
(Plots), as before.

## The report (start here)

```julia
using LinGraph
smd = [(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 0, :spring, :k)]
sys = report(smd, Dict(:m => 2, :b => 1//2, :k => 8); outputs=[:F_b])
```

A fixed-format text report, in the style of LINDO's: the same sections in the
same order every time, so students learn to read it once.

| Section | What it shows | What to look for |
|---|---|---|
| BRANCHES AS ENTERED | each branch: nodes, element, label, value, tree or link, role, primary variable | is this the graph I meant? |
| NODES | the branches at each node (+ leaving, − entering), reference nodes | a node with one branch, an unexpected node |
| CHECKS | input checks (dangling node, self-loop, repeated label, gaps in node numbers, no node 0), tree diagnostics, dependent stores, excess states | anything here deserves a look |
| NORMAL TREE | tree branches and links | |
| BRANCH EQUATIONS | one equation per branch, in primary variables | where each row of A comes from |
| STATE EQUATIONS | A, B (and E) as labeled tables | |
| MODES | eigenvalues, with ωn and ζ, or a time constant | a zero mode, an unexpected order |
| OUTPUTS | C, D (and F), if `outputs=` names any | |

If the tree has errors, the report stops after NORMAL TREE and returns `nothing`.
`report(sys)` reports a System already built (for example after `augment`), and
`io=` sends the report to a file. `examples/reports.jl` shows four reports: the
spring-mass-damper, the same model with a typo, a mistake the tree catches, and an
excess state.

### In Pluto: `latex_report`

`latex_report(input, params; outputs=[...])` gives the same content as Markdown
with typeset math: the branch and node tables, the branch equations as an aligned
block, the state equations as one matrix equation (ẋ, A, x, B, u written out), the
modes, and the outputs.  Pluto (also Jupyter and VS Code) typesets it with MathJax,
so no TeX installation is needed.  Numbers are typeset by LinGraph itself; symbolic
entries print as text unless Latexify is loaded (with Symbolics).
`examples/latex_report_demo.jl` is a small Pluto notebook that shows both reports.

### Drawing the graph

```julia
dot_source(sys)                                   # the dot text (no package needed)
write_dot("graph.dot", sys)                       # ... to a file
to_dot(sys)                                       # drawn, inline in Pluto / VS Code (using GraphViz)
to_dot(sys; rows=[[2], [1], [0]])                 # node rows, top to bottom, left to right
save_graph(sys, "graph.pdf"; open=true)           # .svg, .pdf or .png, opened in a viewer
```

Without `rows`, node 0 is at the bottom and all other nodes in one row on top
(v0.3's layout).  With `rows`, each listed row is one level; nodes left out get a
warning (node 0 goes to the bottom).  v0.3's `append` keyword (raw dot text) still
works.  A System draws its normal tree in heavy lines.  GraphViz brings its own copy
of the Graphviz programs, so `save_graph` needs nothing else installed.

## Using it

```julia
input = [(0, 1, :force,  :Fs),
         (1, 0, :mass,   :m),
         (1, 0, :damper, :b),
         (1, 0, :spring, :k)]

sys = state_space(input, Dict(:m => 2, :b => 1//2, :k => 8))   # exact: 1//4, 1//2, ...
x, u, A, B = sys                                               # as in v0.3
xs = response(sys, [0.0, 0.0], Constant(1.0), 0:0.01:20)       # e^{At} solution
ys = output_response(sys, [:F_b, :v_m], xs, Constant(1.0), 0:0.01:20)
```

- `params` maps labels to values. Integers and rationals stay exact; floats give
  float matrices; with the symbolic layer, `@variables` labels and no `params` give
  symbolic matrices (`subst(sys, p)` then makes them numeric).
- Inputs: `Constant(u0)`, `Ramp(r)` (u = r t), `Harmonic(ua, ω; phase=0)`
  (u = ua sin(ωt + φ); `phase=π/2` is a cosine). They add: `Constant(1.0) + Harmonic(0.5, 3.0)`.
- `particular(sys, input)` returns x_p(t); `response` returns
  x(t) = e^{At}(x0 − x_p(0)) + x_p(t). A uniform time range is stepped with
  the exact one-step matrix e^{AΔt}.
- `outputs(sys, [:v_R, :i_L, ...])` returns `(C, D, F)` for y = Cx + Du + Fu̇. Every
  branch's across- and through-variable is available, including the through-variable
  of an across source (its reaction).
- Displacements: `augment(sys, :x_m => integral(:v_m))` adds x_m = ∫v_m as a state
  (Rowell's `integral()`); `integral(:v_m2 => 1, :v_m1 => -1)` gives a relative
  displacement. The new state has eigenvalue 0, so for constant and ramp inputs
  `particular` then finds a polynomial particular solution (a free mass under a
  constant force gives x = Ft²/2m). Where a spring spans the same nodes, the new
  state duplicates F_k/k up to a constant.
- Excess states and invariants: `state_space` notes any combination of states that
  never changes, found from the topology alone (exact, no parameter values). When the
  stores are springs or inductors in parallel, or capacitors in series, the note says
  they act as one store and how to combine them (Rowell §5.2.4, Example 5.3); otherwise
  it is reported as an invariant (e.g. the momentum of two floating masses).
  `invariants(sys)` finds them from the numeric A, B, E (so `3 F_k1 − 2 F_k2` with
  values), and `augment` notes a new state that repeats what a spring already measures.
- `modes(sys)` gives the eigenvalues and eigenvectors of A. `element_table()` lists the elements.
- `normal_tree(netlist(input))` shows the tree, links and diagnostics by themselves.

The v0.3 calls still work: `get_branches(get_devices(input))`,
`assemble_state(branches; refnode=0)`, `subst`, `to_dot`, and
`particular_constant`, `particular_ramp`, `particular_harmonic`,
`particular_harmonic_cos`. The two harmonic ones now use the corrected formulas.

## Conventions (unchanged from v0.3)

- Branch `(from, to, ...)`: through-variable positive from `from` to `to`;
  across-variable = value at `from` − value at `to`. Across sources are written
  `(+node, −node)`, e.g. `(1, 0, :voltage, Vs)`; through sources `(0, 1, :force, Fs)`.
- Variable names: `v_m`, `F_k`, `i_L`, `P_C`, `Q_R`, `T_C`, `Ω_J`, ...; a source's
  own variable is its label.
- States are the independent stores in branch order. Inputs are the across
  sources (in branch order), then the through sources.
- Element constants: an A store has c (C, m, J, ...), a T store c (L, I, 1/k),
  a dissipator r (R, 1/b). Springs and dampers are given by k and b.
- A two-port side's variables are named after the domain it connects to: a transformer `n`
  between a circuit and a shaft has `v_n1`, `i_n1` and `Ω_n2`, `T_n2`.
- Two-ports (Rowell's SYREP conventions): transformer `((a, b), (c, d), :transformer, n)` with
  v₂ = n v₁, f₁ = −n f₂; gyrator `:gyrator, k` with v₁ = −k f₂, v₂ = k f₁.

## How it works

`state_space` is one named step per line; each step is its own small
function with a tiny example in its docstring, and `examples/walkthrough.jl`
runs them one by one on a spring-mass-damper, printing what each returns.

```julia
g    = netlist(input)                     # netlist.jl
nt   = normal_tree(g)                     # tree.jl
topo = rowell_topology(g, nt)             # topology.jl:   Ti, Tv
part = rowell_partition(g, nt)            # partition.jl:  x, d, p, u
eqs  = [branch_equation(b, ...) for b in g.branches]   # equations.jl
m    = rowell_matrices(eqs, part, T)      # elimination.jl: P Q S V, H J L W, K
e    = eliminate_p(m)
d    = eliminate_d(e)                     # A, B, E
```

| File | Functions | v0.3 counterpart |
|---|---|---|
| `tree.jl` | `reachable`, `closes_loop`, `tree_path`, `pieces`, `tree_order`, `add_oneport!`, `add_transformer!`, `add_gyrator!`, `normal_tree`, `tree_diagnostics` | `kruskal_check`, `branch_order_key`, `mate_exists`, `normal_tree` |
| `topology.jl` | `reference_nodes`, `incidence_matrix`, `rowell_topology`, `gauss` | `incidence_matrix`, `rowell_topology_data` |
| `partition.jl` | `primary_variable`, `secondary_variable`, `rowell_partition`, `partition_role` | same names |
| `equations.jl` | `elemental`, `secondary_in_primaries`, `split_coefficients`, `branch_equation`, `equation_string` | `resolved_branch_equation`, `split_coefficients` |
| `elimination.jl` | `rowell_matrices`, `eliminate_p`, `eliminate_d`, `primary_rows` | `rowell_matrices_simple`, `eliminate_p_simple` |
| `statespace.jl` | `state_space`, `outputs`, `variable_row`, `show_equations` | `assemble_state` |
| `excess.jl` | `exact_nullspace`, `excess_states`, `acting_as_one`, `invariants` | (new) |
| `report.jl` | `report`, `fmt`, `table`, `matrix_table`, one `report_…` function per section | (new) |
| `latexreport.jl` | `latex_report`, `texvar`, `texlabel`, `tex`, `equation_tex`, `state_tex` | (new) |
| `show.jl` | `dot_source` (`dot_edges`, `dot_rows`, `complete_rows`), `write_dot`, printing | `to_dot` |
| `integral.jl` | `integral`, `integral_row`, `augment`, `add_state` | (new; Rowell's `integral()`) |

1. **Normal tree.** Branches are offered in Rowell's order (across sources, A stores,
   transformers, gyrators, dissipators, T stores, through sources), each kept if it
   closes no loop. The only graph algorithm is `reachable` (a search for the nodes you
   can get to), which replaces v0.3's union-find and DataStructures. A transformer gets
   exactly one side in the tree; if both sides close loops, an A store on the loop moves
   to the links. A gyrator gets both sides or neither. The diagnostics are v0.3's.
2. **Topology.** One reference node per connected piece (node 0 when present).
   Ti = −N_t⁻¹N_l and Tv = −Tiᵀ hold only 0 and ±1; parameters never enter.
3. **Partition.** As in v0.3: x (independent stores), d (dependent stores), p
   (dissipators, two-port sides), u (sources).
4. **Branch equations.** `elemental` gives the element's law in Rowell's primary form
   (primary = factor × a secondary variable); `secondary_in_primaries` writes that
   secondary variable in primaries using Ti or Tv. `show_equations(sys)` prints them.
5. **Elimination.** v0.3's matrices, plus columns for d:
   ẋ = Px + Qp + Su + Vd, p = Hx + Jp + Lu + Wd, d = d/dt(Kx x + Kp p + Ku u).
   `eliminate_p` is v0.3's step. `eliminate_d` is new: d = Kx ẋ + Ku u̇ gives
   (I − V Kx) ẋ = A₀x + B₀u + V Ku u̇, the method of Rowell's SYREP with its symbolic
   d/dt replaced by a linear solve.
6. **Solutions** (`response.jl`): the closed-form particular solutions with the E term,
   and the matrix exponential.

## Differences from v0.3

- Order: A stores before transformers (v0.3 had them after), with Rowell's swap.
  v0.3 could make a capacitor parallel to a transformer side wrongly dependent.
- Gyrators: both sides or neither (v0.3 allowed only one side).
- Transformers and gyrators now assemble; graphs in several pieces get one
  reference node per piece.
- Dependent stores are allowed (E matrix); v0.3 stopped with an error.
- Outputs (C, D, F) are built in.
- Packages: only LinearAlgebra for the core (v0.3 needed Symbolics, GraphViz, Plots,
  DataStructures, Combinatorics).
- Excess states and other invariants are noted (v0.3 and SYREP passed them silently).
- Not carried over: `full_rank`.

## Examples

- `julia --project examples/reports.jl`: four reports (spring-mass-damper with an output, the same
  model with a typo, two voltage sources side by side, an excess state).
- `examples/latex_report_demo.jl`: a Pluto notebook with `latex_report` for the
  spring-mass-damper and its typo, and the text report.
- `julia --project examples/walkthrough.jl`: each step on the spring-mass-damper, then a response,
  outputs, and a dependent store (series capacitors, E ≠ 0).
- Every function's docstring has a one- or two-line example with its actual result.

## Tests

All of them:  `] test LinGraph`, or in the LinGraph folder
`julia --project test/runtests.jl`.  Each file is its own module, so any one
can also be run alone (`julia --project test/report_tests.jl`), in any order
in one Julia session.

- `test/core_tests.jl`: standard library only. Dependent stores (parallel and series
  capacitors, series inductors, two masses on one node, a capacitor across a source),
  a transformer, Rowell's motor in two pieces, and a gyrator, each against a hand
  derivation; then the particular solutions and the response checked by substitution
  into ẋ = Ax + Bu + Eu̇.
- `test/integral_tests.jl`: standard library only. Integral states against closed
  forms: a free mass (constant, ramp and sinusoidal force), a mass-damper, the
  spring-mass-damper (x_m − F_k/k constant, including a pre-stressed spring), Rowell's
  moving-coil meter (angle = ∫Ω_J), and a relative displacement in the tuned mass damper.
- `test/excess_tests.jl`: standard library only. Rowell's Fig. 5.9 (parallel springs,
  series capacitors), parallel inductors, three parallel springs (one note), floating masses
  (momentum, not "excess"), parallel capacitors and series inductors (dependent, no excess
  note), the numeric form k₂F₁ − k₁F₂ and its constancy along a response, augment's
  repeat note, and silence on the 11 distinct notebook systems.
- `test/report_tests.jl`: standard library only. The sections and their order, plain
  numbers, the branch equation, A row, mode and output lines for the spring-mass-damper; a
  typo; a tree error; E and F columns; an excess state; the motor; an augmented system.
- `test/dot_tests.jl`: the dot text (default layout, rows, append, write_dot);
  with GraphViz installed, also `save_graph` to .svg, .pdf, .png and `to_dot`.
- `test/latex_tests.jl`: names, numbers, the branch, state and output equations,
  tables, modes, a tree error, E, a typo; with Symbolics and Latexify, symbolic entries.
- `test/compare_v03.jl` (not part of `] test`): needs Symbolics, DataStructures, Combinatorics. Runs v0.3
  and this code on the notebook netlists (Rowell 4.4, 5.2, 5.3, 5.5, 9.2, 9.10, 10.11,
  14.23; de Silva 5.8; HVAC 1 and 2; shear building). x, u, A and B agree to roundoff.

## Developing and releasing

The working copy is the `LinGraph` folder in Dropbox.  To use it in place of
the GitHub copy (once, in the environment you work in):

```julia
import Pkg
Pkg.activate("ce337"; shared=true)
Pkg.develop(path=expanduser("~/Dropbox/337/s27/julia/LinGraph"))
```

`using LinGraph` then loads the folder as it is.  After the folder changes,
restart Julia (or use Revise.jl) to see the changes.  To go back to the
GitHub copy: `Pkg.free("LinGraph")`.

A release: bump `version` in `Project.toml`, add a `CHANGELOG.md` entry, run
the tests, copy the folder to `~/GitHub/LinGraph.jl`, then commit and push in
GitHub Desktop.  The previous version is kept in `old/LinGraph-<version>`, as
before.

## License

MIT (see `LICENSE`): free to use, copy, change and share, keeping the
copyright notice.  Provided as is, without warranty.  © 2026 John Baugh.
