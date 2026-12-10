# ---------------------------------------------------------------------------
# One equation per branch
#
# Each element ties its primary variable to a secondary variable (its own,
# or for a two-port, its mate's):
#
#   primary            =  factor × secondary          :algebraic
#   d/dt primary       =  factor × secondary          :state
#   primary            =  d/dt( factor × secondary )  :dependent
#   primary            =  input                       :source
#
# and the topology writes that secondary variable in primary variables.
# Together they give each branch's equation in primary variables only.
# ---------------------------------------------------------------------------

# element constants (see elements.jl): c for stores, r for dissipators

function value(b::Branch, params)
    lab = b.label
    params === nothing && return lab
    haskey(params, lab) && return params[lab]
    k = Symbol(labelname(lab))
    haskey(params, k) && return params[k]
    lab isa Number && return lab
    error("no value given for $(b.elem) $(lab)")
end

recip(x::Integer) = 1 // x           # keeps integer data exact
recip(x) = 1 / x

elconst(b::Branch, params) = b.pform == :inv ? recip(value(b, params)) : value(b, params)

"""
    elemental(b, g, nt, params)

The element's own equation, as `(kind, factor, of)`: the primary variable of
`b` equals `factor` times the secondary variable of branch `of`.

| element               | in the tree                     | in the links                      |
|-----------------------|---------------------------------|-----------------------------------|
| A store (c)           | d/dt v = (1/c) f      :state    | f = d/dt(c v)         :dependent  |
| T store (c)           | v = d/dt(c f)         :dependent| d/dt f = (1/c) v      :state      |
| dissipator (r)        | v = r f               :algebraic| f = (1/r) v           :algebraic  |
| transformer side 1    | v1 = (1/n) v2                   | f1 = -n f2                        |
| transformer side 2    | v2 = n v1                       | f2 = -(1/n) f1                    |
| gyrator side 1        | v1 = -k f2                      | f1 = (1/k) v2                     |
| gyrator side 2        | v2 = k f1                       | f2 = -(1/k) v1                    |

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :spring, :k)]);
    julia> nt = normal_tree(g); p = Dict(:m => 2, :k => 8);
    julia> kind, factor, of = elemental(g.branches[2], g, nt, p); (kind, factor, of.elem)
    (:state, 1//2, :mass)
    julia> kind, factor, of = elemental(g.branches[3], g, nt, p); (kind, factor, of.elem)
    (:state, 8//1, :spring)
"""
function elemental(b::Branch, g, nt, params)
    t = is_tree_branch(b, nt)
    b.kind == :source && return (:source, 1, b)
    b.kind == :coupled && return twoport_elemental(b, g, nt, params)
    c = elconst(b, params)
    b.etype == :A && return t ? (:state, recip(c), b) : (:dependent, c, b)
    b.etype == :T && return t ? (:dependent, c, b) : (:state, recip(c), b)
    b.etype == :D && return t ? (:algebraic, c, b) : (:algebraic, recip(c), b)
    error("unknown element type $(b.etype)")
end

function twoport_elemental(b::Branch, g, nt, params)
    m = mate(g, b)
    n = value(b, params)
    t, tm = is_tree_branch(b, nt), is_tree_branch(m, nt)
    if b.etype == :TF                                  # v2 = n v1,  f1 = -n f2
        t == tm && error("transformer item $(b.item): exactly one side must be in the tree")
        b.port == 1 && return t ? (:algebraic, recip(n), m) : (:algebraic, -n, m)
        return t ? (:algebraic, n, m) : (:algebraic, -recip(n), m)
    else                                               # v1 = -k f2,  v2 = k f1
        t != tm && error("gyrator item $(b.item): both sides in the tree, or both in the links")
        b.port == 1 && return t ? (:algebraic, -n, m) : (:algebraic, recip(n), m)
        return t ? (:algebraic, n, m) : (:algebraic, -recip(n), m)
    end
end

"""
    secondary_in_primaries(b, topo, nb)

Row `r` with  secondary(b) = Σⱼ r[j] · primary(branch j).  A tree branch's
through-variable comes from `Ti`, a link's across-variable from `Tv`.

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :spring, :k)]);
    julia> topo = rowell_topology(g, normal_tree(g));
    julia> secondary_in_primaries(g.branches[2], topo, 3)     # F_m = Fs - F_k
    [1, 0, -1]
"""
function secondary_in_primaries(b::Branch, topo, nb)
    row = zeros(Int, nb)
    r = findfirst(==(b.id), topo.tree_ids)
    if r !== nothing
        row[topo.link_ids] = topo.Ti[r, :]
    else
        c = findfirst(==(b.id), topo.link_ids)
        row[topo.tree_ids] = topo.Tv[c, :]
    end
    row
end

"""
    split_coefficients(row, part)

Split a row over all branches into its x, d, p and u parts.
"""
split_coefficients(row, part) = (x=row[ids(part.x_branches)], d=row[ids(part.d_branches)],
                                 p=row[ids(part.p_branches)], u=row[ids(part.u_branches)])

"""
    branch_equation(b, g, nt, topo, part, params, T)

Branch `b`'s equation in primary variables, as a record with fields
`id, elem, label, role, kind, lhs, coeffs` (`coeffs.x`, `.d`, `.p`, `.u`).
`T` is the number type.  `equation_string` prints one.

    julia> part = rowell_partition(g, nt);      # g, nt, topo from the examples above
    julia> eq = branch_equation(g.branches[2], g, nt, topo, part, Dict(:m => 2, :k => 8), Rational{Int});
    julia> equation_string(eq, part)
    "d/dt v_m = -1/2 F_k + 1/2 Fs"
"""
function branch_equation(b::Branch, g, nt, topo, part, params, T)
    kind, factor, of = elemental(b, g, nt, params)
    nb = length(g.branches)
    if kind == :source
        row = zeros(T, nb)
        row[b.id] = 1
    else
        row = T[cleanup(factor * c) for c in secondary_in_primaries(of, topo, nb)]
    end
    (id=b.id, elem=b.elem, label=b.label, role=partition_role(b, part), kind=kind,
     lhs=primary_variable(b, nt), coeffs=split_coefficients(row, part))
end

numstr(c::Rational) = denominator(c) == 1 ? string(numerator(c)) : "$(numerator(c))/$(denominator(c))"
numstr(c::AbstractFloat) = fmt(c)       # 6 significant digits, as in the report
numstr(c) = string(c)

"""
    equation_string(eq, part)

One branch equation as text.
"""
function equation_string(eq, part)
    terms = String[]
    for (cs, names) in ((eq.coeffs.x, part.x), (eq.coeffs.d, part.d),
                        (eq.coeffs.p, part.p), (eq.coeffs.u, part.u))
        for (c, nm) in zip(cs, names)
            iszero(c) && continue
            cs_ = numstr(c)
            # parentheses around a sum (a + in an exponent, 2.7e+08, is not one)
            s = isequal(c, 1) ? "$nm" : isequal(c, -1) ? "-$nm" :
                occursin(r" |(?<!e)\+", cs_) ? "($cs_) $nm" : "$cs_ $nm"
            push!(terms, s)
        end
    end
    rhs = isempty(terms) ? "0" : replace(join(terms, " + "), "+ -" => "- ")
    eq.kind == :state     && return "d/dt $(eq.lhs) = $rhs"
    eq.kind == :dependent && return "$(eq.lhs) = d/dt($rhs)"
    eq.kind == :source    && return "$(eq.lhs) = input"
    "$(eq.lhs) = $rhs"
end
