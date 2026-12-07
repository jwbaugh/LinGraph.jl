# ---------------------------------------------------------------------------
# Netlist: the input list turned into branches
#
# One-port item:   (from, to, element, label)
# Two-port item:   ((from1, to1), (from2, to2), :transformer or :gyrator, label)
#
# Branch direction: through-variable positive from `from` to `to` inside the
# branch; across variable = value at `from` minus value at `to`.  For sources
# that means across sources are written (+node, -node) and through sources
# (node the flow leaves, node it enters): (1, 0, :voltage, Vs), (0, 1, :force, Fs).
# ---------------------------------------------------------------------------

struct Branch
    id::Int            # position in the branch list
    item::Int          # position in the input list
    port::Int          # 1 for one-ports; 1 or 2 for two-ports
    from::Int
    to::Int
    elem::Symbol
    label              # the user's label (Symbol, Num, number, ...)
    kind::Symbol       # :passive, :source, :coupled
    etype::Symbol      # :A, :T, :D, :TF, :GY
    pform::Symbol
    across::Symbol     # variable names
    through::Symbol
end

struct Netlist
    input::Vector{Any}
    branches::Vector{Branch}
end

Base.length(g::Netlist) = length(g.branches)

is_oneport(x) = x isa Tuple && length(x) == 4 && x[1] isa Integer &&
                x[2] isa Integer && x[3] isa Symbol
is_pair(x) = x isa Tuple && length(x) == 2 && all(y -> y isa Integer, x)
is_twoport(x) = x isa Tuple && length(x) >= 4 && is_pair(x[1]) && is_pair(x[2]) &&
                x[3] isa Symbol

labelname(x) = string(x)

"""
    netlist(input)

Turn an input list of `(from, to, element, label)` items (and two-port items
`((from1, to1), (from2, to2), :transformer, n)`) into a `Netlist`.
"""
function netlist(input)
    bs = Branch[]
    for (i, item) in enumerate(input)
        if is_oneport(item)
            from, to, el, lab = item
            haskey(ONEPORT, el) || error("item $i: unknown element :$el (see element_table())")
            dom, kind, et, pf = ONEPORT[el]
            ap, tp = PREFIX[dom]
            a = Symbol(ap, "_", labelname(lab))
            t = Symbol(tp, "_", labelname(lab))
            if kind == :source && et == :A
                a = Symbol(labelname(lab))
            elseif kind == :source && et == :T
                t = Symbol(labelname(lab))
            end
            push!(bs, Branch(length(bs) + 1, i, 1, from, to, el, lab, kind, et, pf, a, t))
        elseif is_twoport(item)
            p1, p2, el, lab = item[1], item[2], item[3], item[4]
            haskey(TWOPORT, el) || error("item $i: unknown two-port :$el")
            et = TWOPORT[el]
            for (port, (from, to)) in enumerate((p1, p2))
                stem = "d$(i)_p$(port)"
                push!(bs, Branch(length(bs) + 1, i, port, from, to, el, lab, :coupled, et, :id,
                                 Symbol("a_", stem), Symbol("t_", stem)))
            end
        else
            error("item $i is not a one-port (from, to, :element, label) or a two-port item: $item")
        end
    end
    Netlist(collect(Any, input), [b.kind == :coupled ? name_twoport_side(b, bs) : b for b in bs])
end

"""
    name_twoport_side(b, bs)

Name a two-port side's variables after the domain of the elements it
connects to: a transformer n between a circuit and a shaft gets v_n1, i_n1
on side 1 and Ω_n2, T_n2 on side 2.  With no one-port neighbor, a_n1, t_n1.
"""
function name_twoport_side(b::Branch, bs)
    nbr = findfirst(o -> o.kind != :coupled && !isempty(intersect((o.from, o.to), (b.from, b.to))), bs)
    ap, tp = nbr === nothing ? (:a, :t) : PREFIX[ONEPORT[bs[nbr].elem][1]]
    stem = "$(labelname(b.label))$(b.port)"
    Branch(b.id, b.item, b.port, b.from, b.to, b.elem, b.label, b.kind, b.etype, b.pform,
           Symbol(ap, "_", stem), Symbol(tp, "_", stem))
end

netlist(g::Netlist) = g

mate(g::Netlist, b::Branch) =
    b.kind == :coupled ? g.branches[b.port == 1 ? b.id + 1 : b.id - 1] : nothing

nodes(bs::AbstractVector{Branch}) = sort(unique(vcat([b.from for b in bs], [b.to for b in bs])))
nodes(g::Netlist) = nodes(g.branches)
