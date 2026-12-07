# ---------------------------------------------------------------------------
# Normal tree
#
# Branches are offered to the tree in Rowell's order, and each one is kept
# if it does not close a loop with the branches already there:
#
#   1 across sources   2 A stores   3 transformers   4 gyrators
#   5 dissipators      6 T stores   7 through sources
#
# Transformer: exactly one side in the tree (side 1 if it fits, else side 2;
#   if both close loops, an A store on the loop moves out to make room).
# Gyrator: both sides in the tree, or both in the links.
# ---------------------------------------------------------------------------

# --- graph search: the only graph algorithm we need ------------------------

"""
    reachable(bs, start)

Nodes reachable from node `start` along the branches `bs` (directions ignored).

    julia> g = netlist([(0, 1, :force, :Fs), (1, 2, :spring, :k)]);
    julia> sort(collect(reachable(g.branches[1:1], 0)))
    [0, 1]
"""
function reachable(bs, start)
    seen = Set([start])
    todo = [start]
    while !isempty(todo)
        n = pop!(todo)
        for b in bs, (p, q) in ((b.from, b.to), (b.to, b.from))
            if p == n && !(q in seen)
                push!(seen, q)
                push!(todo, q)
            end
        end
    end
    seen
end

"""
    closes_loop(tree, b)

Would adding branch `b` to `tree` close a loop?

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m)]);
    julia> closes_loop(g.branches[1:1], g.branches[2])
    true
"""
closes_loop(tree, b) = b.to in reachable(tree, b.from)

"""
    tree_path(tree, a, z)

The branches of `tree` on the path from node `a` to node `z`.

    julia> g = netlist([(1, 0, :voltage, :Vs), (1, 2, :resistor, :R)]);
    julia> [b.id for b in tree_path(g.branches, 0, 2)]
    [2, 1]
"""
function tree_path(tree, a, z)
    came = Dict{Int,Tuple{Int,Branch}}()       # node => (previous node, branch)
    todo = [a]
    while !isempty(todo)
        n = popfirst!(todo)
        n == z && break
        for t in tree, (p, q) in ((t.from, t.to), (t.to, t.from))
            if p == n && q != a && !haskey(came, q)
                came[q] = (n, t)
                push!(todo, q)
            end
        end
    end
    path = Branch[]
    n = z
    while n != a
        haskey(came, n) || return Branch[]
        n, t = came[n]
        push!(path, t)
    end
    path
end

"""
    pieces(bs)

The node sets of the separately connected pieces of the graph.  A
transformer or gyrator joins pieces without a wire, so a motor's graph is
two pieces.

    julia> g = netlist([(1, 0, :voltage, :Vs), ((1, 0), (2, 3), :transformer, :n)]);
    julia> sort.(collect.(pieces(g.branches)))
    [[0, 1], [2, 3]]
"""
function pieces(bs)
    left = Set(nodes(bs))
    out = Set{Int}[]
    while !isempty(left)
        s = reachable(bs, minimum(left))
        push!(out, s)
        setdiff!(left, s)
    end
    out
end

# --- building the tree ------------------------------------------------------

const TREE_ORDER = Dict(
    (:source,  :A)  => 1,
    (:passive, :A)  => 2,
    (:coupled, :TF) => 3,
    (:coupled, :GY) => 4,
    (:passive, :D)  => 5,
    (:passive, :T)  => 6,
    (:source,  :T)  => 7,
)

"""
    tree_order(g)

Branches in the order they are offered to the tree.

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :spring, :k), (1, 0, :mass, :m)]);
    julia> [b.elem for b in tree_order(g)]
    [:mass, :spring, :force]
"""
tree_order(g::Netlist) = sort(g.branches; by=b -> (TREE_ORDER[(b.kind, b.etype)], b.id))

"""
    add_oneport!(tree, b)

Add `b` to `tree` unless it closes a loop.  Returns true if added.
"""
function add_oneport!(tree, b)
    closes_loop(tree, b) && return false
    push!(tree, b)
    true
end

"""
    add_transformer!(tree, b1, b2, notes)

Put exactly one side of a transformer in the tree: side 1 if it fits, else
side 2.  If both sides close loops, move an A store on a loop out of the
tree to make room (it becomes a dependent store) and say so in `notes`.
"""
function add_transformer!(tree, b1, b2, notes)
    add_oneport!(tree, b1) && return true
    add_oneport!(tree, b2) && return true
    for side in (b1, b2)
        loop = tree_path(tree, side.from, side.to)
        k = findfirst(t -> t.kind == :passive && t.etype == :A, loop)
        k === nothing && continue
        out = loop[k]
        filter!(t -> t.id != out.id, tree)
        push!(tree, side)
        push!(notes, "Transformer (item $(b1.item)): moved $(out.elem) $(out.label) " *
                     "to the links to fit side $(side.port) in the tree.")
        return true
    end
    push!(notes, "Error: cannot fit transformer (item $(b1.item)) into the tree: " *
                 "both sides close loops of sources.")
    false
end

"""
    add_gyrator!(tree, b1, b2)

Put both sides of a gyrator in the tree, or neither.  Returns true if added.
"""
function add_gyrator!(tree, b1, b2)
    closes_loop(tree, b1) && return false
    closes_loop(vcat(tree, b1), b2) && return false
    push!(tree, b1, b2)
    true
end

"""
    normal_tree(g)

The normal tree of netlist `g`: tree branches, links, and diagnostic notes.

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :spring, :k)]);
    julia> nt = normal_tree(g);
    julia> [b.elem for b in nt.tree], [b.elem for b in nt.links]
    ([:mass], [:force, :spring])
"""
function normal_tree(g::Netlist)
    tree = Branch[]
    notes = String[]
    for b in tree_order(g)
        if b.etype == :TF
            b.port == 1 && add_transformer!(tree, b, mate(g, b), notes)
        elseif b.etype == :GY
            b.port == 1 && add_gyrator!(tree, b, mate(g, b))
        else
            add_oneport!(tree, b)
        end
    end
    sort!(tree; by=b -> b.id)
    ids = Set(b.id for b in tree)
    links = [b for b in g.branches if !(b.id in ids)]
    append!(notes, tree_diagnostics(g, tree, links))
    NormalTree(tree, links, notes, any(n -> startswith(n, "Error"), notes))
end

struct NormalTree
    tree::Vector{Branch}        # in branch order
    links::Vector{Branch}
    messages::Vector{String}
    errors::Bool
end

# --- what the tree tells us -------------------------------------------------

"""
    tree_diagnostics(g, tree, links)

The checks from lingraph.jl v0.3, as a list of messages:
branch count, through sources in the tree, across sources in the links,
and dependent stores (A in the links, T in the tree).

    julia> g = netlist([(1, 0, :voltage, :Vs), (1, 2, :capacitor, :C1), (2, 0, :capacitor, :C2)]);
    julia> nt = normal_tree(g); nt.messages
    1-element Vector{String}:
     "Note: capacitor C2 (branch 3) is a link: a dependent energy store."
"""
function tree_diagnostics(g, tree, links)
    notes = String[]
    nn, np = length(nodes(g)), length(pieces(g.branches))
    if length(tree) != nn - np
        nt_, need = length(tree), nn - np
        push!(notes, "Error: the tree has $nt_ branch$(nt_ == 1 ? "" : "es"); " *
                     "$nn nodes in $np piece$(np == 1 ? "" : "s") need $need.")
    end
    for b in tree
        if b.kind == :source && b.etype == :T
            push!(notes, "Error: through-variable source $(b.label) (branch $(b.id)) is in the tree. " *
                         "It cannot be set independently; continuity is violated.")
        elseif b.kind == :passive && b.etype == :T
            push!(notes, "Note: $(b.elem) $(b.label) (branch $(b.id)) is in the tree: " *
                         "a dependent energy store.")
        end
    end
    for b in links
        if b.kind == :source && b.etype == :A
            push!(notes, "Error: across-variable source $(b.label) (branch $(b.id)) is a link. " *
                         "Across sources form a loop; compatibility is violated.")
        elseif b.kind == :passive && b.etype == :A
            push!(notes, "Note: $(b.elem) $(b.label) (branch $(b.id)) is a link: " *
                         "a dependent energy store.")
        end
    end
    notes
end

# --- checks on the input itself, before any tree -----------------------------

"""
    input_checks(g)

Likely typing mistakes in the input list, as "Check:" messages: a node
with only one branch, a branch from a node to itself, a label used twice,
gaps in the node numbers, no node 0.

    julia> input_checks(netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 2, :spring, :k)]))
    1-element Vector{String}:
     "Check: node 2 has only one branch (spring k), so its through-variable must be zero. Is a node number mistyped?"
"""
function input_checks(g::Netlist)
    notes = String[]
    ns = nodes(g)
    for n in ns
        at = [b for b in g.branches if n in (b.from, b.to)]
        if length(at) == 1
            b = at[1]
            push!(notes, "Check: node $n has only one branch ($(b.elem) $(b.label)), so its " *
                         "through-variable must be zero. Is a node number mistyped?")
        end
    end
    for b in g.branches
        b.from == b.to &&
            push!(notes, "Check: branch $(b.id) ($(b.elem) $(b.label)) starts and ends at node $(b.from).")
    end
    seen = Dict{String,Int}()
    for b in g.branches
        b.kind == :coupled && b.port == 2 && continue          # a two-port's sides share a label
        lab = labelname(b.label)
        if haskey(seen, lab)
            push!(notes, "Check: label $lab is used by branches $(seen[lab]) and $(b.id); " *
                         "their variables get the same names.")
        else
            seen[lab] = b.id
        end
    end
    gaps = setdiff(0:maximum(ns), ns)
    if !(0 in ns) && !any(b -> b.kind == :coupled, g.branches)   # two-port pieces may number freely
        push!(notes, "Check: there is no node 0. Node 0 is the reference (ground) when present.")
    end
    gaps = filter(!=(0), gaps)
    isempty(gaps) || push!(notes, "Check: node number(s) $(join(gaps, ", ")) are not used. " *
                                  "Is a node number mistyped?")
    notes
end

# --- the list of checks, for the reports ------------------------------------

# what is checked, and the words that mark its messages
const CHECKS = [
    ("every node has two or more branches",            ["only one branch"]),
    ("no branch starts and ends at the same node",     ["starts and ends"]),
    ("each label names one branch",                    ["is used by branches"]),
    ("nodes are numbered from 0 without gaps",         ["no node 0", "are not used"]),
    ("the tree has the right number of branches",      ["the tree has"]),
    ("across sources form no loop (all in the tree)",  ["across-variable source", "cannot fit transformer"]),
    ("through sources form no cutset (all links)",     ["through-variable source"]),
    ("every energy store is independent",              ["dependent energy store", "to the links to fit"]),
    ("no excess states or other invariants",           ["excess state", "invariant:"]),
]

"""
    checklist(messages)

Each check with its result: "ok", "note", or "ERROR", from the messages the
checks produced.

    julia> checklist(String[])[1]
    ("ok", "every node has two or more branches")
"""
function checklist(messages)
    map(CHECKS) do (what, marks)
        hits = [m for m in messages if any(k -> occursin(k, m), marks)]
        (isempty(hits) ? "ok" : any(m -> startswith(m, "Error"), hits) ? "ERROR" : "note", what)
    end
end
