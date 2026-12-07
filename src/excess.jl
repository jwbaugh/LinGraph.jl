# ---------------------------------------------------------------------------
# Excess states and invariants
#
# Each independent store's state equation is  c ẋ = (secondary variable),
# and the topology gives that secondary variable as one integer row:
#
#   A store in the tree:  its through-variable = a row of Ti   (over links)
#   T store in a link:    its across-variable  = a row of Tv   (over the tree)
#
# If some combination of those rows is zero,  Σ wᵢ rowᵢ = 0,  then
#
#   d/dt ( Σ wᵢ cᵢ xᵢ ) = 0:
#
# that combination of states never changes, whatever the inputs and whatever
# the parameter values.  It is an invariant.  When the stores are T stores in
# parallel (two springs between the same nodes) or A stores in series (two
# capacitors with only each other at their shared node), Rowell calls the
# extra state an excess state: the stores act as one (Rowell §5.2.4).
#
# The test uses only the integer rows, so it is exact and needs no values.
# invariants(sys) finds the rest numerically from [A B E] (momentum of a
# floating pair of masses; a state added by augment that repeats a spring).
# ---------------------------------------------------------------------------

"""
    exact_nullspace(M)

Basis of {z : M z = 0} for an integer or rational matrix, by row reduction
in exact arithmetic.  Each basis vector is scaled to integers.

    julia> exact_nullspace([1 1; 2 2])
    [[-1, 1]]
"""
function exact_nullspace(M::AbstractMatrix)
    R = Rational{Int}.(M)
    nr, nc = size(R)
    pivots = Int[]
    r = 1
    for c in 1:nc                                  # reduced row echelon form
        r > nr && break
        p = findfirst(i -> !iszero(R[i, c]), r:nr)
        p === nothing && continue
        p += r - 1
        R[[r, p], :] = R[[p, r], :]
        R[r, :] ./= R[r, c]
        for i in 1:nr
            i != r && !iszero(R[i, c]) && (R[i, :] .-= R[i, c] .* R[r, :])
        end
        push!(pivots, c)
        r += 1
    end
    free = setdiff(1:nc, pivots)
    basis = Vector{Int}[]
    for f in free
        z = zeros(Rational{Int}, nc)
        z[f] = 1
        for (i, pc) in enumerate(pivots)
            z[pc] = -R[i, f]
        end
        push!(basis, integer_vector(z))
    end
    basis
end

function integer_vector(z)
    d = lcm(denominator.(z)...)
    v = Int.(z .* d)
    g = gcd(v...)
    v = v .÷ g
    k = findfirst(!iszero, v)
    v[k] < 0 ? -v : v
end

"""
    store_term(w, b, nt)

Text for wᵢ cᵢ xᵢ, using the element's label for c:
spring  F_k/k,  capacitor  C v_C,  inductor  L i_L,  mass  m v_m.
"""
function store_term(w, b, nt)
    x = string(primary_variable(b, nt))
    lab = string(b.label)
    core = b.pform == :inv ? "$x/$lab" : "$lab $x"
    w == 1 ? core : w == -1 ? "-$core" : "$w $core"
end
join_terms(ts) = replace(join(ts, " + "), "+ -" => "- ")

"""
    acting_as_one(bs, g)

Do these stores act as one?  T stores all between the same two nodes
(in parallel), or two A stores whose shared node has only them (in series).
Returns :parallel, :series, or nothing.
"""
function acting_as_one(bs, g)
    pair(b) = Set([b.from, b.to])
    if all(b -> b.etype == :T, bs) && all(b -> pair(b) == pair(bs[1]), bs)
        return :parallel
    end
    if length(bs) == 2 && all(b -> b.etype == :A, bs)
        shared = intersect(pair(bs[1]), pair(bs[2]))
        for n in shared
            n == 0 && continue
            at = [b for b in g.branches if n in (b.from, b.to)]
            length(at) == 2 && return :series
        end
    end
    nothing
end

"""
    excess_states(g, nt, topo, part)

Notes on combinations of states that never change, found from the
topology alone.

    julia> two_springs = [(0, 1, :force, :F), (1, 0, :mass, :m), (1, 0, :damper, :b),
                          (1, 0, :spring, :k1), (1, 0, :spring, :k2)];
    julia> g = netlist(two_springs); nt = normal_tree(g);
    julia> excess_states(g, nt, rowell_topology(g, nt), rowell_partition(g, nt))
    1-element Vector{String}:
     "Note: excess state: F_k1/k1 - F_k2/k2 never changes. The springs k1 and k2 are in parallel and act as one spring with stiffness k1 + k2 (Rowell §5.2.4, Example 5.3). The model is right; one state just carries a constant."
"""
function excess_states(g, nt, topo, part)
    notes = String[]
    groups = (
        ([b for b in part.x_branches if b.etype == :A],
         b -> topo.Ti[findfirst(==(b.id), topo.tree_ids), :]),
        ([b for b in part.x_branches if b.etype == :T],
         b -> topo.Tv[findfirst(==(b.id), topo.link_ids), :]),
    )
    for (bs, row) in groups
        length(bs) < 2 && continue
        R = permutedims(hcat([row(b) for b in bs]...))      # one row per store
        found = Any[]                                         # (expressions, stores, how)
        for w in exact_nullspace(transpose(R))               # wᵀ R = 0
            involved = [bs[i] for i in eachindex(w) if w[i] != 0]
            expr = join_terms([store_term(w[i], bs[i], nt) for i in eachindex(w) if w[i] != 0])
            how = acting_as_one(involved, g)
            k = findfirst(f -> how == :parallel && f[3] == :parallel &&
                               Set([f[2][1].from, f[2][1].to]) == Set([involved[1].from, involved[1].to]), found)
            if k === nothing
                push!(found, ([expr], involved, how))
            else                                              # same parallel group: one note
                push!(found[k][1], expr)
                append!(found[k][2], [b for b in involved if !(b.id in ids(found[k][2]))])
            end
        end
        append!(notes, [invariant_note(exprs, sort(stores; by=b -> b.id), how) for (exprs, stores, how) in found])
    end
    notes
end

# element => (one, several, symbol for the combined element)
const STORE_NOUN = Dict(
    :spring => ("spring", "springs", "k"), :rspring => ("torsional spring", "torsional springs", "k"),
    :capacitor => ("capacitor", "capacitors", "C"), :inductor => ("inductor", "inductors", "L"),
    :mass => ("mass", "masses", "m"), :rmass => ("inertia", "inertias", "J"),
    :capacitance => ("fluid capacitance", "fluid capacitances", "C_f"),
    :inertance => ("inertance", "inertances", "I"),
    :tcapacitance => ("thermal capacitance", "thermal capacitances", "C_t"),
)

function invariant_note(exprs, bs, how)
    expr = join(exprs, "; ")
    never = length(exprs) == 1 ? "never changes" : "never change"
    how === nothing && return "Note: invariant: $expr $never, whatever the inputs do."
    labels = [string(b.label) for b in bs]
    names = join(labels[1:end-1], ", ") * " and " * labels[end]
    one, several, sym = get(STORE_NOUN, bs[1].elem, (string(bs[1].elem), string(bs[1].elem) * "s", "c"))
    combined = bs[1].pform == :inv ? "with stiffness $(join(labels, " + "))" :
               "$sym with 1/$sym = " * join(["1/$l" for l in labels], " + ")
    "Note: excess state: $expr $never. The $several $names are in $how and act as one " *
    "$one $combined (Rowell §5.2.4" * (bs[1].elem == :spring ? ", Example 5.3" : "") *
    "). The model is right; " * (length(exprs) == 1 ? "one state just carries a constant." :
                                 "$(length(exprs)) states just carry constants.")
end

"""
    invariants(sys)

Combinations wᵀx that never change for any input: wᵀ[A B E] = 0.  Needs
numeric (or exact) matrices.  Returns the vectors w, and prints each as a
combination of the states.

    julia> floating = [(1, 0, :mass, :m1), (2, 0, :mass, :m2), (1, 2, :spring, :k)];
    julia> invariants(state_space(floating, Dict(:m1 => 1, :m2 => 3, :k => 5)))
      v_m1 + 3 v_m2 never changes
    1-element Vector{Vector{Int64}}:
     [1, 3, 0]
"""
function invariants(sys::System; io::IO=stdout)
    M = hcat(sys.A, sys.B, sys.E)
    T = eltype(M)
    if T <: Union{Integer,Rational}
        ws = exact_nullspace(transpose(M))
    elseif T <: AbstractFloat
        N = nullspace(Matrix(transpose(M)))
        ws = [N[:, j] ./ N[findfirst(x -> abs(x) > 1e-9, N[:, j]), j] for j in 1:size(N, 2)]
    else
        error("invariants needs numeric matrices; substitute values first (subst)")
    end
    for w in ws
        println(io, "  ", combination_string(w, sys.x), " never changes")
    end
    ws
end

function combination_string(w, names)
    ts = String[]
    big = maximum(abs, w)
    for (c, n) in zip(w, names)
        iszero(c) && continue
        c isa AbstractFloat && abs(c) < 1e-9 * big && continue        # roundoff
        c = c isa AbstractFloat ? round(c, sigdigits=6) : c
        push!(ts, isequal(c, 1) ? "$n" : isequal(c, -1) ? "-$n" : "$(numstr(c)) $n")
    end
    join_terms(ts)
end
