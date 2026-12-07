# ---------------------------------------------------------------------------
# Primary and secondary variables, and Rowell's partition
#
#   tree branch:  primary = across-variable,   secondary = through-variable
#   link:         primary = through-variable,  secondary = across-variable
#
# The primary variables split four ways (Rowell §5.3):
#
#   x  independent stores: A in the tree, T in the links   (the states)
#   d  dependent stores:   A in the links, T in the tree
#   p  everything else that is passive: dissipators, two-port sides
#   u  sources (across sources first, then through sources)
# ---------------------------------------------------------------------------

is_tree_branch(b::Branch, nt) = any(t -> t.id == b.id, nt.tree)
is_link_branch(b::Branch, nt) = any(l -> l.id == b.id, nt.links)

"""
    primary_variable(b, nt)

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :spring, :k)]);
    julia> nt = normal_tree(g);
    julia> primary_variable(g.branches[2], nt), primary_variable(g.branches[3], nt)
    (:v_m, :F_k)
"""
primary_variable(b::Branch, nt) = is_tree_branch(b, nt) ? b.across : b.through

"""
    secondary_variable(b, nt)

    julia> secondary_variable(g.branches[2], nt), secondary_variable(g.branches[3], nt)   # g, nt as above
    (:F_m, :v_k)
"""
secondary_variable(b::Branch, nt) = is_tree_branch(b, nt) ? b.through : b.across

ids(bs) = [b.id for b in bs]

"""
    rowell_partition(g, nt)

Branches and primary variables in the four groups x, d, p, u.

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 0, :spring, :k)]);
    julia> part = rowell_partition(g, normal_tree(g));
    julia> part.x, part.d, part.p, part.u
    ([:v_m, :F_k], Symbol[], [:F_b], [:Fs])
"""
function rowell_partition(g::Netlist, nt)
    intree(b) = is_tree_branch(b, nt)
    store(b, et) = b.kind == :passive && b.etype == et
    xb = [b for b in g.branches if (store(b, :A) && intree(b)) || (store(b, :T) && !intree(b))]
    db = [b for b in g.branches if (store(b, :A) && !intree(b)) || (store(b, :T) && intree(b))]
    pb = [b for b in g.branches if store(b, :D) || b.kind == :coupled]
    ub = vcat([b for b in g.branches if b.kind == :source && intree(b)],
              [b for b in g.branches if b.kind == :source && !intree(b)])
    pv(bs) = Symbol[primary_variable(b, nt) for b in bs]
    (x_branches=xb, d_branches=db, p_branches=pb, u_branches=ub,
     x=pv(xb), d=pv(db), p=pv(pb), u=pv(ub))
end

"""
    partition_role(b, part)

Which group branch `b` is in: :x, :d, :p or :u.
"""
function partition_role(b::Branch, part)
    b.id in ids(part.x_branches) && return :x
    b.id in ids(part.d_branches) && return :d
    b.id in ids(part.p_branches) && return :p
    b.id in ids(part.u_branches) && return :u
    :none
end
