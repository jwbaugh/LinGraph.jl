# ---------------------------------------------------------------------------
# Topology (integers only)
#
# Continuity at the nodes, with one reference node dropped per piece:
#
#   N_t f_t + N_l f_l = 0
#   f_t = Ti f_l,      Ti = -N_t⁻¹ N_l     tree through-variables from links
#   v_l = Tv v_t,      Tv = -Tiᵀ           link across-variables from tree
#
# N_t is the incidence matrix of a tree, so Ti holds only 0 and ±1.  Element
# parameters never enter here.
# ---------------------------------------------------------------------------

"""
    reference_nodes(bs)

One reference node per connected piece: node 0 if the piece has it,
otherwise the piece's lowest-numbered node.

    julia> g = netlist([(1, 5, :voltage, :Vs), ((1, 5), (6, 7), :transformer, :n)]);
    julia> reference_nodes(g.branches)
    [1, 6]
"""
reference_nodes(bs) = sort([0 in s ? 0 : minimum(s) for s in pieces(bs)])

"""
    incidence_matrix(bs; refs)

Node-branch incidence matrix without the reference nodes: +1 where a branch
leaves a node (`from`), -1 where it enters (`to`).  Returns the kept nodes
and the matrix.

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m)]);
    julia> incidence_matrix(g.branches; refs=[0])
    ([1], [-1 1])
"""
function incidence_matrix(bs; refs=reference_nodes(bs))
    keep = [n for n in nodes(bs) if !(n in refs)]
    row = Dict(n => i for (i, n) in enumerate(keep))
    N = zeros(Int, length(keep), length(bs))
    for (j, b) in enumerate(bs)
        haskey(row, b.from) && (N[row[b.from], j] += 1)
        haskey(row, b.to)   && (N[row[b.to],   j] -= 1)
    end
    keep, N
end

"""
    rowell_topology(g, nt)

`Ti` (tree through-variables from link through-variables) and `Tv` (link
across-variables from tree across-variables), with rows and columns in the
order of `nt.tree` and `nt.links`.

    julia> g = netlist([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :spring, :k)]);
    julia> topo = rowell_topology(g, normal_tree(g)); topo.Ti
    1×2 Matrix{Int64}:
     1  -1
"""
function rowell_topology(g::Netlist, nt::NormalTree)
    refs = reference_nodes(g.branches)
    keep, N = incidence_matrix(g.branches; refs=refs)
    tree_ids = [b.id for b in nt.tree]
    link_ids = [b.id for b in nt.links]
    Nt = Rational{Int}.(N[:, tree_ids])
    Nl = Rational{Int}.(N[:, link_ids])
    size(Nt, 1) == size(Nt, 2) ||
        error("tree incidence block is $(size(Nt)); the normal tree is incomplete")
    Ti = Int.(-(Nt \ Nl))
    Tv = -transpose(Ti)
    (nodes=keep, refs=refs, tree_ids=tree_ids, link_ids=link_ids, Ti=Ti, Tv=Matrix(Tv))
end

# ---------------------------------------------------------------------------
# Linear solves, for any number type.
# Floats use Julia's `\`.  Other types (Rational, symbolic) use the plain
# Gaussian elimination below, which needs only + - * / and iszero.  The
# Symbolics extension adds a method that simplifies as it goes.
# ---------------------------------------------------------------------------

lsolve(M::AbstractMatrix{<:AbstractFloat}, Y::AbstractVecOrMat) = M \ Y
lsolve(M::AbstractMatrix, Y::AbstractVecOrMat) = gauss(M, Y)

"""
    gauss(M, Y; tidy=identity)

Solve M X = Y by Gaussian elimination (first nonzero pivot), applying
`tidy` to each new entry.

    julia> gauss([2//1 1; 1 3], [1//1, 2])
    [1//5, 3//5]
"""
function gauss(M::AbstractMatrix, Y::AbstractVecOrMat; tidy=identity)
    n = size(M, 1)
    T = promote_type(eltype(M), eltype(Y))
    A = Matrix{T}(M)
    X = Matrix{T}(Y isa AbstractVector ? reshape(Y, n, 1) : Y)   # keeps the columns when n = 0
    for k in 1:n                                   # forward elimination
        p = findfirst(i -> !iszero(A[i, k]), k:n)
        p === nothing && error("singular matrix")
        p += k - 1
        A[[k, p], :] = A[[p, k], :]
        X[[k, p], :] = X[[p, k], :]
        for i in k+1:n
            iszero(A[i, k]) && continue
            f = A[i, k] / A[k, k]
            A[i, :] .= tidy.(A[i, :] .- f .* A[k, :])
            X[i, :] .= tidy.(X[i, :] .- f .* X[k, :])
        end
    end
    for k in n:-1:1                                # back substitution
        X[k, :] .= tidy.(X[k, :] ./ A[k, k])
        for i in 1:k-1
            iszero(A[i, k]) || (X[i, :] .= tidy.(X[i, :] .- A[i, k] .* X[k, :]))
        end
    end
    Y isa AbstractVector ? vec(X) : X
end

cleanup(x) = x            # the Symbolics extension adds simplification
