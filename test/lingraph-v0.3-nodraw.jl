
# lingraph.jl  (v0.3 -- Thu Apr 9 2026)

using LinearAlgebra, Symbolics
using DataStructures, Combinatorics

export get_devices, get_branches, assemble_state, subst, full_rank
export prefix_dict, oneport_dict, twoport_dict, to_dot, gv_rank
export particular_constant, particular_ramp
export particular_harmonic, particular_harmonic_cos

# Library dictionaries

const prefix_dict =
    OrderedDict(
        :elec  => (:v, :i),
        :mech  => (:v, :F),
        :rot   => (:Ω, :T),
        :fluid => (:P, :Q),
        :therm => (:T, :Q)
    )

# ------------------------------------------------------------------------------
# Constitutive parameter convention
#
# All one-port constitutive relations are written in the normalized form:
#
#  primary = (1 / p) * secondary       (D elements)
#  d/dt(primary) = (1 / p) * secondary (A/T storage elements, dep on placement)
#
# where "primary" is:
#   - across variable for tree branches
#   - through variable for link branches
#
# The field `pform` determines how the physical parameter (label) is mapped
# to p:
#
#   :id   -> p = label
#   :inv  -> p = 1 / label
#   :none -> used for sources (no constitutive scaling)
#
# As a result:
#
#   Electrical resistor:   v = R i        => use :inv  (p = 1/R)
#   Mechanical damper:     F = b v        => use :inv  (p = 1/b)
#   Mechanical spring:     dF/dt = k v    => use :inv  (p = 1/k)
#
#   Capacitor:             i = C dv/dt    => use :id
#   Inductor:              v = L di/dt    => use :id
#
# This keeps all constitutive equations in a uniform "divide by p" form
# across domains.
# ------------------------------------------------------------------------------

const oneport_dict =
    OrderedDict(
        :capacitor    => (:elec,  :passive, :A, :id),
        :inductor     => (:elec,  :passive, :T, :id),
        :resistor     => (:elec,  :passive, :D, :inv),

        :voltage      => (:elec,  :source,  :A, :none),
        :current      => (:elec,  :source,  :T, :none),

        :mass         => (:mech,  :passive, :A, :id),
        :spring       => (:mech,  :passive, :T, :inv),
        :damper       => (:mech,  :passive, :D, :inv),

        :velocity     => (:mech,  :source,  :A, :none),
        :force        => (:mech,  :source,  :T, :none),

        :rmass        => (:rot,   :passive, :A, :id),
        :rspring      => (:rot,   :passive, :T, :inv),
        :rdamper      => (:rot,   :passive, :D, :inv),

        :rvelocity    => (:rot,   :source,  :A, :none),
        :rforce       => (:rot,   :source,  :T, :none),

        :capacitance  => (:fluid, :passive, :A, :id),
        :inertance    => (:fluid, :passive, :T, :id),
        :resistance   => (:fluid, :passive, :D, :inv),

        :pressure     => (:fluid, :source,  :A, :none),
        :flow         => (:fluid, :source,  :T, :none),

        :tcapacitance => (:therm, :passive, :A, :id),
        :tresistance  => (:therm, :passive, :D, :inv),

        :temperature  => (:therm, :source,  :A, :none),
        :heatflow     => (:therm, :source,  :T, :none)
    )

const twoport_dict =
    OrderedDict(
        :transformer => (:TF, :id),
        :gyrator     => (:GY, :id),
    )

# Core types

abstract type Device end

struct OnePort <: Device
    id::Int
    from::Int
    to::Int
    elem::Symbol
    label
    domain::Symbol
    kind::Symbol
    etype::Symbol
    pform::Symbol
end

struct TwoPort <: Device
    id::Int
    port1::Tuple{Int,Int}
    port2::Tuple{Int,Int}
    elem::Symbol
    label
    etype::Symbol
    pform::Symbol
    order1
    order2
end

struct Branch
    id::Int
    device::Device
    port::Int
    from::Int
    to::Int
    across
    through
end

elem(b::Branch) = b.device.elem
label(b::Branch) = b.device.label
etype(b::Branch) = b.device.etype
pform(b::Branch) = b.device.pform
kind(b::Branch) = b.device isa OnePort ? b.device.kind : :coupled
domain(b::Branch) = b.device isa OnePort ? b.device.domain : nothing

# Input parsing and expansion

function OnePort((from, to, elem, label), id, oneport_dict)
    haskey(oneport_dict, elem) || error("unknown one-port element: $elem")
    domain, kind, etype, pform = oneport_dict[elem]
    OnePort(id, from, to, elem, label, domain, kind, etype, pform)
end

function TwoPort(data, id, twoport_dict)
    port1, port2, elem, label, rest... = data
    haskey(twoport_dict, elem) || error("unknown two-port element: $elem")
    etype, pform = twoport_dict[elem]
    order1 = length(rest) >= 1 ? rest[1] : nothing
    order2 = length(rest) >= 2 ? rest[2] : nothing
    TwoPort(id, port1, port2, elem, label, etype, pform, order1, order2)
end

is_portpair(x) = x isa Tuple && length(x) == 2 &&
                 x[1] isa Integer && x[2] isa Integer

is_oneport_data(x) =
    length(x) == 4 &&
    x[1] isa Integer &&
    x[2] isa Integer &&
    x[3] isa Symbol

is_twoport_data(x) =
    length(x) >= 4 &&
    is_portpair(x[1]) &&
    is_portpair(x[2]) &&
    x[3] isa Symbol

function get_devices(input)
    out = Device[]
    for (i, e) in enumerate(input)
        if is_oneport_data(e)
            push!(out, OnePort(e, i, oneport_dict))
        elseif is_twoport_data(e)
            push!(out, TwoPort(e, i, twoport_dict))
        else
            error("bad input item at position $i: $e")
        end
    end
    out
end

function oneport_branch_variables(d::OnePort)
    across_prefix, through_prefix = prefix_dict[d.domain]

    across = Symbol(across_prefix, "_", d.label)
    through = Symbol(through_prefix, "_", d.label)

    if d.kind == :source && d.etype == :A
        return d.label, through
    elseif d.kind == :source && d.etype == :T
        return across, d.label
    else
        return across, through
    end
end

function twoport_branch_variables(d::TwoPort, port::Int)
    stem = Symbol("d", d.id, "_p", port)
    return Symbol("a_", stem), Symbol("t_", stem)
end

const TF_ORDER = Dict{Int,Int}()

function get_branches(devs::AbstractVector{<:Device})
    empty!(TF_ORDER)

    out = Branch[]
    bid = 0

    for d in devs
        if d isa OnePort
            bid += 1
            a, t = oneport_branch_variables(d)
            push!(out, Branch(bid, d, 1, d.from, d.to, a, t))

        elseif d isa TwoPort
            bid += 1
            a1, t1 = twoport_branch_variables(d, 1)
            push!(out, Branch(bid, d, 1, d.port1[1], d.port1[2], a1, t1))
            d.order1 !== nothing && (TF_ORDER[bid] = d.order1)

            bid += 1
            a2, t2 = twoport_branch_variables(d, 2)
            push!(out, Branch(bid, d, 2, d.port2[1], d.port2[2], a2, t2))
            d.order2 !== nothing && (TF_ORDER[bid] = d.order2)
        end
    end

    return out
end

function show_branches(bs::AbstractVector{Branch})
    for b in bs
        println("$(b.id): ($(b.from) -> $(b.to)) $(elem(b)), device=$(b.device.id), port=$(b.port), kind=$(kind(b))")
    end
end

# Topology utilities

nodes(bs) = sort(unique(vcat([b.from for b in bs], [b.to for b in bs])))

kept_nodes(bs; refnode=0) = [n for n in nodes(bs) if n != refnode]

function incidence_matrix(bs; refnode=0)
    ns = kept_nodes(bs; refnode=refnode)
    node_index = Dict(n => i for (i, n) in enumerate(ns))

    N = zeros(Int, length(ns), length(bs))

    for b in bs
        j = b.id
        if b.from != refnode
            N[node_index[b.from], j] = +1
        end
        if b.to != refnode
            N[node_index[b.to], j] = -1
        end
    end

    return ns, N
end

function connected_components(bs::AbstractVector{Branch})
    ns = nodes(bs)
    s = DisjointSets(ns)

    for b in bs
        if !in_same_set(s, b.from, b.to)
            union!(s, b.from, b.to)
        end
    end

    return s, length(ns), num_groups(s)
end

# Normal-tree machinery

const TREE_ORDER = Dict(
    (:source,  :A)  => 1,
    (:coupled, :TF) => 2,
    (:passive, :A)  => 3,
    (:coupled, :GY) => 4,
    (:passive, :D)  => 5,
    (:passive, :T)  => 6,
    (:source,  :T)  => 7,
)

branch_order_key(b::Branch) =
    (TREE_ORDER[(kind(b), etype(b))], get(TF_ORDER, b.id, 0), b.id)

function mate_exists(b::Branch, tree::AbstractVector{Branch})
    kind(b) == :coupled && etype(b) in (:TF, :GY) &&
        any(x -> x.device == b.device, tree)
end

function kruskal_check(bs::AbstractVector{Branch})
    result = Branch[]
    s = DisjointSets(nodes(bs))

    for b in sort(bs; by=branch_order_key)
        if !in_same_set(s, b.from, b.to) && !mate_exists(b, result)
            push!(result, b)
            union!(s, b.from, b.to)
        end
    end

    result
end

function normal_tree(bs::AbstractVector{Branch})
    tree = kruskal_check(bs)

    tree_ids = Set(b.id for b in tree)
    links = [b for b in sort(bs; by=branch_order_key) if !(b.id in tree_ids)]

    s, nn, nc = connected_components(bs)
    nb_expected = nn - 1 - (nc - 1)
    nb_actual = length(tree)

    if nb_actual != nb_expected
        println("*** | Error in number of branches:")
        println("*** | expected $(nb_expected), found $(nb_actual)")
        println("*** | number of nodes = $(nn), connected components = $(nc)")
        println("*** | (may be due to insertion order of TF/GY elements)\n")
    end

    for b in tree
        if kind(b) == :source && etype(b) == :T
            println("Error: a through-variable source is included in the normal tree:")
            println("  > branch $(b.id): ($(b.from) -> $(b.to)) $(elem(b))")
            println("  > This source cannot be independently specified; continuity is violated.\n")
            break
        elseif kind(b) == :passive && etype(b) == :T
            println("Warning: a T-type passive element is included in the normal tree:")
            println("  > branch $(b.id): ($(b.from) -> $(b.to)) $(elem(b))")
            println("  > It is a dependent energy storage element.\n")
        end
    end

    for b in links
        if kind(b) == :source && etype(b) == :A
            println("Error: an across-variable source cannot be included in the links:")
            println("  > branch $(b.id): ($(b.from) -> $(b.to)) $(elem(b))")
            println("  > Across-variable sources form a loop; compatibility is violated.\n")
            break
        elseif kind(b) == :passive && etype(b) == :A
            println("Warning: an A-type passive element is included in the links:")
            println("  > branch $(b.id): ($(b.from) -> $(b.to)) $(elem(b))")
            println("  > It is a dependent energy storage element.\n")
        end
    end

    return tree, links
end

function independent_storage_elements(tree::AbstractVector{Branch},
                                      links::AbstractVector{Branch})
    a_type = [b for b in tree  if kind(b) == :passive && etype(b) == :A]
    t_type = [b for b in links if kind(b) == :passive && etype(b) == :T]
    sort(vcat(a_type, t_type); by = b -> b.id)
end

# Rowell core

normalized_parameter(b::Branch) =
    pform(b) == :id   ? label(b) :
    pform(b) == :inv  ? 1 / label(b) :
    pform(b) == :none ? label(b) :
    error("unknown pform $(pform(b))")

is_storage(b::Branch) = kind(b) == :passive && (etype(b) in (:A, :T))

function storage_variable(b::Branch)
    etype(b) == :A ? b.across :
    etype(b) == :T ? b.through :
    error("branch $(b.id) is not a storage element")
end

is_tree_branch(b::Branch, tree::AbstractVector{Branch}) =
    any(t -> t.id == b.id, tree)

is_link_branch(b::Branch, links::AbstractVector{Branch}) =
    any(l -> l.id == b.id, links)

function primary_variable(b::Branch, tree::AbstractVector{Branch},
                          links::AbstractVector{Branch})
    is_tree_branch(b, tree)  && return b.across
    is_link_branch(b, links) && return b.through
    error("branch $(b.id) is neither in tree nor in links")
end

function secondary_variable(b::Branch, tree::AbstractVector{Branch},
                            links::AbstractVector{Branch})
    is_tree_branch(b, tree)  && return b.through
    is_link_branch(b, links) && return b.across
    error("branch $(b.id) is neither in tree nor in links")
end

function dependent_storage_elements(tree::AbstractVector{Branch},
                                    links::AbstractVector{Branch})
    a_type = [b for b in links if kind(b) == :passive && etype(b) == :A]
    t_type = [b for b in tree  if kind(b) == :passive && etype(b) == :T]
    sort(vcat(a_type, t_type); by = b -> b.id)
end

function primary_nonstorage_elements(tree::AbstractVector{Branch},
                                     links::AbstractVector{Branch})
    bs = vcat(tree, links)
    [b for b in bs if !(kind(b) == :passive && etype(b) in (:A, :T)) &&
                     !(kind(b) == :source)]
end

function source_elements(tree::AbstractVector{Branch},
                         links::AbstractVector{Branch})
    bs = vcat(tree, links)
    [b for b in bs if kind(b) == :source]
end

function rowell_partition(tree::AbstractVector{Branch},
                          links::AbstractVector{Branch})

    x_branches = independent_storage_elements(tree, links)
    d_branches = dependent_storage_elements(tree, links)
    p_branches = primary_nonstorage_elements(tree, links)
    u_branches = source_elements(tree, links)

    x = [primary_variable(b, tree, links) for b in x_branches]
    d = [primary_variable(b, tree, links) for b in d_branches]
    p = [primary_variable(b, tree, links) for b in p_branches]
    u = [primary_variable(b, tree, links) for b in u_branches]

    return (
        x_branches = x_branches,
        d_branches = d_branches,
        p_branches = p_branches,
        u_branches = u_branches,
        x = x,
        d = d,
        p = p,
        u = u,
    )
end

function tree_branches(tree::AbstractVector{Branch})
    sort(tree; by = branch_order_key)
end

function link_branches(links::AbstractVector{Branch})
    sort(links; by = branch_order_key)
end

function rowell_topology_data(bs, tree, links; refnode=0)
    ns, Nfull = incidence_matrix(bs; refnode=refnode)

    tbs = tree_branches(tree)
    lbs = link_branches(links)

    tids = [b.id for b in tbs]
    lids = [b.id for b in lbs]

    Nt = Matrix{Num}(Nfull[:, tids])
    Nl = Matrix{Num}(Nfull[:, lids])

    det(Nt) == 0 && error("tree incidence block N_t is singular")

    vt = [primary_variable(b, tree, links) for b in tbs]
    il = [primary_variable(b, tree, links) for b in lbs]
    it = [secondary_variable(b, tree, links) for b in tbs]
    vl = [secondary_variable(b, tree, links) for b in lbs]

    Ti = -inv(Nt) * Nl
    Tv = transpose(Nl) * inv(transpose(Nt))

    return (
        nodes = ns,
        Nt = Nt,
        Nl = Nl,
        tree_ids = tids,
        link_ids = lids,
        vt = vt,
        il = il,
        it = it,
        vl = vl,
        Ti = Ti,
        Tv = Tv,
    )
end

function partition_role(b::Branch, part)
    b.id in (x.id for x in part.x_branches) && return :x
    b.id in (d.id for d in part.d_branches) && return :d
    b.id in (p.id for p in part.p_branches) && return :p
    b.id in (u.id for u in part.u_branches) && return :u
    return :none
end

function split_coefficients(labels, coeffs, part)
    idx_x = Dict(v => i for (i, v) in enumerate(part.x))
    idx_d = Dict(v => i for (i, v) in enumerate(part.d))
    idx_p = Dict(v => i for (i, v) in enumerate(part.p))
    idx_u = Dict(v => i for (i, v) in enumerate(part.u))

    cx = zeros(Num, length(part.x))
    cd = zeros(Num, length(part.d))
    cp = zeros(Num, length(part.p))
    cu = zeros(Num, length(part.u))

    for (lab, c) in zip(labels, coeffs)
        iszero(c) && continue

        if haskey(idx_x, lab)
            cx[idx_x[lab]] += c
        elseif haskey(idx_d, lab)
            cd[idx_d[lab]] += c
        elseif haskey(idx_p, lab)
            cp[idx_p[lab]] += c
        elseif haskey(idx_u, lab)
            cu[idx_u[lab]] += c
        else
            error("variable $lab not found in partition")
        end
    end

    return (; x = cx, d = cd, p = cp, u = cu)
end

function d_constitutive_factor(b::Branch, in_tree::Bool)
    @assert kind(b) == :passive && etype(b) == :D

    # Electrical / fluid / thermal resistance:
    #   across = label * through
    #   v = R i,   P = R Q,   T = R Q
    #
    # Thermal note:
    #   temperature difference plays the role of "across"
    #   heat flow rate plays the role of "through"
    if elem(b) in (:resistor, :resistance, :tresistance)
        return in_tree ? label(b) : 1 / label(b)
    end

    # Mechanical / rotational damping:
    #   through = label * across
    #   F = b v,   T = b Ω
    if elem(b) in (:damper, :rdamper)
        return in_tree ? 1 / label(b) : label(b)
    end

    error("unsupported D-element $(elem(b)) in d_constitutive_factor")
end

function resolved_branch_equation(b::Branch, tree, links, part, topo)
    pv = primary_variable(b, tree, links)
    pp = normalized_parameter(b)
    role = partition_role(b, part)

    if kind(b) == :source
        coeffs = split_coefficients([pv], ones(Num, 1), part)
        return (
            id = b.id,
            elem = elem(b),
            role = role,
            class = :source,
            lhs = pv,
            lhs_kind = :algebraic,
            rhs_labels = [pv],
            rhs_coeffs = ones(Num, 1),
            coeffs = coeffs,
        )
    end

    if is_tree_branch(b, tree)
        r = findfirst(==(b.id), topo.tree_ids)
        rhs_labels = topo.il
        rhs_coeffs = vec(topo.Ti[r, :])

        if kind(b) == :passive && etype(b) == :A
            rhs_coeffs = (1 / pp) .* rhs_coeffs
            coeffs = split_coefficients(rhs_labels, rhs_coeffs, part)
            return (
                id = b.id,
                elem = elem(b),
                role = role,
                class = :differential,
                lhs = pv,
                lhs_kind = :derivative,
                rhs_labels = rhs_labels,
                rhs_coeffs = rhs_coeffs,
                coeffs = coeffs,
            )

        elseif kind(b) == :passive && etype(b) == :D
            rhs_coeffs = d_constitutive_factor(b, true) .* rhs_coeffs
            coeffs = split_coefficients(rhs_labels, rhs_coeffs, part)
            return (
                id = b.id,
                elem = elem(b),
                role = role,
                class = :algebraic,
                lhs = pv,
                lhs_kind = :algebraic,
                rhs_labels = rhs_labels,
                rhs_coeffs = rhs_coeffs,
                coeffs = coeffs,
            )

        elseif kind(b) == :passive && etype(b) == :T
            error("T-type passive branch $(b.id) lies in the tree; dependent-storage case not yet handled")
        else
            error("unsupported tree-branch case for branch $(b.id)")
        end
    end

    if is_link_branch(b, links)
        r = findfirst(==(b.id), topo.link_ids)
        rhs_labels = topo.vt
        rhs_coeffs = vec(topo.Tv[r, :])

        if kind(b) == :passive && etype(b) == :T
            rhs_coeffs = (1 / pp) .* rhs_coeffs
            coeffs = split_coefficients(rhs_labels, rhs_coeffs, part)
            return (
                id = b.id,
                elem = elem(b),
                role = role,
                class = :differential,
                lhs = pv,
                lhs_kind = :derivative,
                rhs_labels = rhs_labels,
                rhs_coeffs = rhs_coeffs,
                coeffs = coeffs,
            )

        elseif kind(b) == :passive && etype(b) == :D
            rhs_coeffs = d_constitutive_factor(b, false) .* rhs_coeffs
            coeffs = split_coefficients(rhs_labels, rhs_coeffs, part)
            return (
                id = b.id,
                elem = elem(b),
                role = role,
                class = :algebraic,
                lhs = pv,
                lhs_kind = :algebraic,
                rhs_labels = rhs_labels,
                rhs_coeffs = rhs_coeffs,
                coeffs = coeffs,
            )

        elseif kind(b) == :passive && etype(b) == :A
            error("A-type passive branch $(b.id) lies in the links; dependent-storage case not yet handled")
        else
            error("unsupported link-branch case for branch $(b.id)")
        end
    end

    error("branch $(b.id) is neither in tree nor in links")
end

function resolved_equation_table(bs, tree, links, part, topo)
    isempty(part.d) || error("resolved_equation_table currently assumes d is empty")
    [resolved_branch_equation(b, tree, links, part, topo) for b in bs]
end

function grouped_resolved_equations(bs, tree, links, part, topo)
    infos = resolved_equation_table(bs, tree, links, part, topo)

    x_eqs = [info for info in infos if info.role == :x]
    p_eqs = [info for info in infos if info.role == :p]
    u_eqs = [info for info in infos if info.role == :u]

    return (; x_eqs, p_eqs, u_eqs)
end

function rowell_matrices_simple(bs, tree, links, part, topo)
    isempty(part.d) || error("rowell_matrices_simple assumes d is empty")

    groups = grouped_resolved_equations(bs, tree, links, part, topo)

    nx = length(part.x)
    np = length(part.p)
    nu = length(part.u)

    P = zeros(Num, length(groups.x_eqs), nx)
    Q = zeros(Num, length(groups.x_eqs), np)
    S = zeros(Num, length(groups.x_eqs), nu)

    for (r, info) in enumerate(groups.x_eqs)
        P[r, :] .= info.coeffs.x
        Q[r, :] .= info.coeffs.p
        S[r, :] .= info.coeffs.u
    end

    H = zeros(Num, length(groups.p_eqs), nx)
    J = zeros(Num, length(groups.p_eqs), np)
    L = zeros(Num, length(groups.p_eqs), nu)

    for (r, info) in enumerate(groups.p_eqs)
        H[r, :] .= info.coeffs.x
        J[r, :] .= info.coeffs.p
        L[r, :] .= info.coeffs.u
    end

    return (
        x = part.x,
        p = part.p,
        u = part.u,
        P = P,
        Q = Q,
        S = S,
        H = H,
        J = J,
        L = L,
        x_eqs = groups.x_eqs,
        p_eqs = groups.p_eqs,
    )
end

function eliminate_p_simple(mats)
    np = length(mats.p)

    if np == 0
        return (
            x = mats.x,
            u = mats.u,
            A = mats.P,
            B = mats.S,
            p_of_xu_H = zeros(Num, 0, length(mats.x)),
            p_of_xu_L = zeros(Num, 0, length(mats.u)),
        )
    end

    IJ = Matrix(Diagonal(ones(Num, np))) - mats.J

    det(IJ) == 0 && error("(I - J) is singular; cannot eliminate p")

    IJ_inv = inv(IJ)

    A = mats.P + mats.Q * IJ_inv * mats.H
    B = mats.S + mats.Q * IJ_inv * mats.L

    return (
        x = mats.x,
        u = mats.u,
        A = A,
        B = B,
        p_of_xu_H = IJ_inv * mats.H,
        p_of_xu_L = IJ_inv * mats.L,
    )
end

function assemble_state(bs; refnode=0, verbose=false)
    tree, links = normal_tree(bs)
    part = rowell_partition(tree, links)

    isempty(part.d) ||
        error("assemble_state currently requires d to be empty")

    topo = rowell_topology_data(bs, tree, links; refnode=refnode)
    mats = rowell_matrices_simple(bs, tree, links, part, topo)

    if isempty(part.x)
        return (
            x = Num[],
            u = part.u,
            A = zeros(Num, 0, 0),
            B = zeros(Num, 0, length(part.u)),
            tree = tree,
            links = links,
            part = part,
            topo = topo,
            mats = mats,
            ss = nothing,
            kind = :algebraic,
        )
    end

    ss = eliminate_p_simple(mats)

    return (
        x = ss.x,
        u = ss.u,
        A = ss.A,
        B = ss.B,
        tree = tree,
        links = links,
        part = part,
        topo = topo,
        mats = mats,
        ss = ss,
        kind = :state_space,
    )
end

# Numeric substitution

subst(a, p) = map(x -> Float64(Symbolics.value(substitute(x, p))), a)

# GraphViz visualization

function get_nodes(bs)
    result = SortedSet{Int}()
    for b in bs
        push!(result, b.from)
        push!(result, b.to)
    end
    result
end

branch_label(b::Branch) = string(label(b))

function gv_rank(s, x)
    invis = length(x) == 1 ? "" : "[style=invis] "
    node_list = join(x, " -> ")
    "  { rank = $s; $(node_list) $invis};\n"
end

function default_rank_constraints(bs)
    ns = sort!(collect(get_nodes(bs)))
    parts = String[]

    0 in ns && push!(parts, gv_rank("min", [0]))

    top_nodes = filter(!=(0), ns)
    !isempty(top_nodes) && push!(parts, gv_rank("max", top_nodes))

    return join(parts)
end

function to_dot(bs; append=nothing, sep=(0.4, 0.7), ignore=[])
    nodes = get_nodes(bs)

    if append === nothing
        append = default_rank_constraints(bs)
    end

    dot = """
digraph G {
  layout=dot
  rankdir=BT
  nodesep=$(sep[1])
  ranksep=$(sep[2])
  node [margin=0.1 fontcolor=blue fontsize=10 width=0.25 shape=circle style=filled fixedsize=true]
"""

    for n in setdiff(collect(nodes), ignore)
        dot *= "  $n\n"
    end

    dot *= "  edge [arrowsize=0.5, fontsize=10]\n"

    for b in bs
        dot *= "  $(b.from) -> $(b.to) [label=\"  $(branch_label(b)) \"]\n"
    end

    dot *= append
    dot *= "}\n"

    dot

#    fdot, fpdf = joinpath(pwd(), "graph.dot"), joinpath(pwd(), "graph.pdf")
#    println(fdot)
#    println(fpdf)
#    open(fdot, "w") do f
#        write(f, dot)
#    end
#    run(`/opt/homebrew/bin/dot -Tpdf $fdot -o $fpdf`)
end

# Observability

function full_rank(M)
    p, n = size(M)
    @assert p >= n "Need p ≥ n for full column rank"

    for rows in combinations(1:p, n)
        sub = M[collect(rows), :]
        d = simplify(det(sub))
        if !isequal(d, 0)
            return true, rows, d
        end
    end

    return false, nothing, 0
end

# ------------------------------------------------------------------------------
# Particular solutions for
#
#     ẋ = A x + B u(t)
#
# Usage:
#
#   Constant input:
#       u_num = subst(u, p)                  # e.g. [5.0]
#       xp = particular_constant(A_num, B_num, u_num)
#
#   Ramp input:
#       r = [2.0]                            # u(t) = r * t
#       xp = particular_ramp(A_num, B_num, r)
#
#   Harmonic input:
#       ua = [10.0]                          # u(t) = ua * sin(ω t)
#       ω = 3.0
#       xp = particular_harmonic(A_num, B_num, ua, ω)
#
# In all cases, the total response can then be formed as
#
#   x = [exp(A*ti) * (x0 - xp(0.0)) + xp(ti) for ti in t]
#
# The input vectors u_num, r, and ua must have length size(B, 2), i.e. one
# entry per source, in the same order as the symbolic input vector u returned
# by assemble_state.
# ------------------------------------------------------------------------------

function particular_constant(A, B, u0)
    size(B, 2) == length(u0) ||
        error("particular_constant: expected input vector of length $(size(B,2))")

    β = -(A \ (B * u0))

    xp(t) = β
    return xp
end

function particular_ramp(A, B, r)
    size(B, 2) == length(r) ||
        error("particular_ramp: expected slope vector of length $(size(B,2))")

    α = -(A \ (B * r))
    β = A \ α

    xp(t) = α * t + β
    return xp
end

function particular_harmonic(A, B, ua, ω)
    size(B, 2) == length(ua) ||
        error("particular_harmonic: expected amplitude vector of length $(size(B,2))")

    iszero(ω) && error("particular_harmonic: ω must be nonzero")

    n = size(A, 1)
    I_n = Matrix{eltype(A)}(I, n, n)

    # Assumes u(t) = ua * sin(ω t)
    # and x_p(t) = p*cos(ω t) + q*sin(ω t)
    #
    # Matching coefficients gives:
    #   (A^2 + ω^2 I) p = -A B ua
    #   q = -(1/ω) A p

    p = (A^2 + (ω^2) * I_n) \ (-(A * (B * ua)))
    q = -(A * p) / ω

    xp(t) = p * cos(ω * t) + q * sin(ω * t)
    return xp
end

function particular_harmonic_cos(A, B, ua, ω)
    size(B, 2) == length(ua) ||
        error("expected amplitude vector of length $(size(B,2))")

    iszero(ω) && error("ω must be nonzero")

    n = size(A, 1)
    I_n = Matrix{eltype(A)}(I, n, n)

    # u(t) = ua * cos(ω t)
    p = (A^2 + (ω^2) * I_n) \ (-(B * ua))
    q = (A * p) / ω

    xp(t) = p * cos(ω * t) + q * sin(ω * t)
    return xp
end
