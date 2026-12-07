# ---------------------------------------------------------------------------
# Printing, and GraphViz source text (drawing it needs `using GraphViz`)
# ---------------------------------------------------------------------------

brief(b::Branch) = "$(b.id): $(b.from)→$(b.to) $(b.elem) $(b.label)" *
                   (b.kind == :coupled ? " (side $(b.port))" : "")

function Base.show(io::IO, ::MIME"text/plain", nt::NormalTree)
    println(io, "Normal tree:")
    foreach(b -> println(io, "  ", brief(b)), nt.tree)
    println(io, "Links:")
    foreach(b -> println(io, "  ", brief(b)), nt.links)
    foreach(m -> println(io, m), nt.messages)
end

function showmat(io, name, M)
    println(io, name, " =")
    Base.print_matrix(IOContext(io, :compact => true), M, "  ")
    println(io)
end

function Base.show(io::IO, ::MIME"text/plain", s::System)
    println(io, " System: order $(length(s.x)), $(length(s.u)) input(s)   " *
                "(report(sys) for the full report)")
    println(io, "   tree: ", join([string(b.id) for b in s.nt.tree], " "),
                "   links: ", join([string(b.id) for b in s.nt.links], " "))
    for msg in s.nt.messages, (k, line) in enumerate(wrap(msg, WRAP))
        println(io, k == 1 ? "   " : "         ", line)
    end
    report_state(io, s)                     # the report's own A | B (| E) table
end
Base.show(io::IO, s::System) = print(io, "System(order $(length(s.x)), x = $(s.x))")

"""
    dot_source(g; rows=nothing, sep=(0.4, 0.7), ignore=Int[], append=nothing)

GraphViz `dot` text for the graph (an input list, Netlist, or System).
A System's normal tree is drawn with heavy lines.

- `rows`: node rows from top to bottom, each listed left to right, e.g.
  `[[2, 3], [1], [0]]`.  Without it: node 0 at the bottom, all other nodes
  in one row on top (v0.3's layout).
- `append`: raw dot text in place of the row lines (v0.3's keyword).
- `ignore`: nodes not to declare (rarely needed).

    julia> print(dot_source([(0, 1, :force, :Fs), (1, 0, :mass, :m)]))
    digraph G {
      ...
      0 -> 1 [label="  Fs "]
      1 -> 0 [label="  m "]
      { rank = min; 0 };
      { rank = max; 1 };
    }
"""
function dot_source(g; rows=nothing, sep=(0.4, 0.7), ignore=Int[], append=nothing)
    nl = g isa System ? g.netlist : netlist(g)
    treeids = g isa System ? Set(b.id for b in g.nt.tree) : Set{Int}()
    ns = nodes(nl)
    io = IOBuffer()
    println(io, "digraph G {\n  layout=dot\n  rankdir=BT")
    println(io, "  nodesep=$(sep[1])\n  ranksep=$(sep[2])")
    println(io, "  node [margin=0.1 fontcolor=blue fontsize=10 width=0.25 shape=circle style=filled fixedsize=true]")
    foreach(n -> n in ignore || println(io, "  $n"), ns)
    println(io, "  edge [arrowsize=0.5, fontsize=10]")
    dot_edges(io, nl, treeids; free=(rows !== nothing))
    if append !== nothing
        print(io, append)
    elseif rows !== nothing
        dot_rows(io, complete_rows(rows, ns))
    else
        dot_default_rows(io, ns)
    end
    println(io, "}")
    String(take!(io))
end

"""
    dot_edges(io, nl, treeids; free)

One edge per branch, labeled; tree branches heavy.  With `free`, edges do
not pull nodes up or down, so the rows alone decide the heights.
"""
function dot_edges(io, nl, treeids; free=false)
    for b in nl.branches
        lab = string(b.label) * (b.kind == :coupled ? " ($(b.port))" : "")
        style = (b.id in treeids ? ", penwidth=2.5" : "") * (free ? ", constraint=false" : "")
        println(io, "  $(b.from) -> $(b.to) [label=\"  $lab \"$style]")
    end
end

"""
    dot_default_rows(io, ns)

v0.3's layout: node 0 at the bottom, all other nodes in one row on top.
"""
function dot_default_rows(io, ns)
    0 in ns && println(io, "  { rank = min; 0 };")
    top = filter(!=(0), ns)
    isempty(top) && return
    invis = length(top) == 1 ? "" : "[style=invis] "
    println(io, "  { rank = max; $(join(top, " -> ")) $invis};")
end

"""
    complete_rows(rows, ns)

The rows as given, plus any node they leave out, with a warning: node 0
goes to the bottom, others to a row on top.  Nodes not in the graph are dropped.
"""
function complete_rows(rows, ns)
    rows = [filter(in(ns), collect(r)) for r in rows]
    missing_ = setdiff(ns, vcat(rows...))
    if !isempty(missing_)
        where_ = 0 in missing_ ? "node 0 at the bottom, any others in a row on top" : "in a row on top"
        @warn "rows leave out node(s) $(join(missing_, ", ")); drawing $where_"
        others = filter(!=(0), missing_)
        rows = vcat([others], rows, 0 in missing_ ? [[0]] : Vector{Int}[])
    end
    filter(!isempty, rows)
end

"""
    dot_rows(io, rows)

Each row on one level, in the order listed; rows stacked top to bottom.
"""
function dot_rows(io, rows)
    for r in rows                                  # one level per row, left to right
        chain = length(r) == 1 ? "$(r[1])" : join(r, " -> ") * " [style=invis]"
        println(io, "  { rank = same; $chain };")
    end
    for k in 1:length(rows)-1                      # each row above the next (rankdir=BT)
        println(io, "  $(rows[k+1][1]) -> $(rows[k][1]) [style=invis];")
    end
end

"""
    write_dot(path, g; rows, ...)

Write the dot text to a file.  It can be drawn with GraphViz (`using GraphViz`),
the `dot` program, or a web viewer for dot files.
"""
function write_dot(path, g; kw...)
    write(path, dot_source(g; kw...))
    path
end

"""
    to_dot(g; rows, sep, ignore, append)

Draw the graph (shown inline in Pluto and VS Code).  Needs `using GraphViz`
too.  Without it, use `dot_source(g)` for the text.
"""
function to_dot end

"""
    subst(a, p)

Substitute the values in `p` (a Dict of label => value) into a symbolic
array or into every matrix of a System.  Needs `using Symbolics` too.

    julia> @variables m b k;  sys = state_space([(0,1,:force,:Fs),(1,0,:mass,m),(1,0,:damper,b),(1,0,:spring,k)]);
    julia> subst(sys, Dict(m => 2, b => 0.5, k => 8)).A
    2×2 Matrix{Float64}:
     -0.25  -0.5
      8.0    0.0
"""
function subst end

"""
    save_graph(g, path; rows, open=false, ...)

Save the drawing as .svg, .pdf or .png (by the file's extension), and with
`open=true` open it in the computer's viewer.  Needs `using GraphViz` too.
"""
function save_graph end
