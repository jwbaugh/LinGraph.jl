# LinGraph.jl -- linear graphs to state equations (CE 337)
#
# The core needs only Julia's standard library.
#
#   using LinGraph
#
# Three optional extensions switch on by themselves when their package is
# loaded too (each only adds methods to functions defined here):
#
#   using Symbolics           # symbolic labels: symbolic A, B; subst
#   using GraphViz            # to_dot draws the graph; save_graph
#   using Symbolics, Latexify # symbolic entries typeset in latex_report
#
# Source: ext/LinGraphSymbolicsExt.jl, ext/LinGraphGraphVizExt.jl,
# ext/LinGraphLatexifyExt.jl.

module LinGraph

using LinearAlgebra
using Printf, Logging, Markdown   # standard library, for the reports
import TOML

"The LinGraph version, from Project.toml (see CHANGELOG.md).  Shown in the report header."
const LINGRAPH_VERSION = VersionNumber(TOML.parsefile(joinpath(@__DIR__, "..", "Project.toml"))["version"])
include_dependency(joinpath(@__DIR__, "..", "Project.toml"))   # recompile when the version changes

export netlist, state_space, outputs, input_value, input_rate
export excess_states, invariants, exact_nullspace
export integral, augment, integral_row, polynomial_particular
export Constant, Ramp, Harmonic, particular, response, output_response, modes
export LINGRAPH_VERSION
export report, latex_report, input_checks, fmt
export dot_source, write_dot, to_dot, save_graph, subst, element_table, show_equations, variable_row
# the steps, for walking through by hand:
export normal_tree, tree_order, closes_loop, tree_path, pieces, tree_diagnostics
export reference_nodes, incidence_matrix, rowell_topology
export primary_variable, secondary_variable, rowell_partition
export elemental, secondary_in_primaries, branch_equation, equation_string
export rowell_matrices, eliminate_p, eliminate_d
export get_devices, get_branches, assemble_state          # lingraph.jl v0.3 names
export particular_constant, particular_ramp
export particular_harmonic, particular_harmonic_cos

include("elements.jl")     # the element library
include("netlist.jl")      # input list -> branches with variable names
include("tree.jl")         # normal tree and its diagnostics
include("topology.jl")     # reference nodes, incidence matrix, Ti and Tv
include("partition.jl")    # primary/secondary variables; x, d, p, u
include("equations.jl")    # one equation per branch
include("elimination.jl")  # P Q S H J L ...; eliminate p, then d
include("statespace.jl")   # state_space, outputs
include("excess.jl")       # excess states and invariants
include("integral.jl")     # displacement = ∫ velocity: augment
include("response.jl")     # exponential solutions
include("show.jl")         # printing, GraphViz source text
include("report.jl")       # the text report
include("latexreport.jl")  # the same, as Markdown with typeset math (Pluto)
include("compat.jl")       # get_devices / get_branches / assemble_state

end # module
