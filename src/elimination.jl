# ---------------------------------------------------------------------------
# From branch equations to  ẋ = A x + B u + E u̇
#
# Stack the branch equations by role (v0.3's letters, plus the d columns):
#
#   states       ẋ = P x + Q p + S u + V d
#   others       p = H x + J p + L u + W d
#   dependent    d = d/dt( Kx x + Kp p + Ku u + Kd d )
#
# eliminate_p:  p = (I - J)⁻¹ (H x + L u + W d), substituted into the others
# eliminate_d:  d = Kx ẋ + Ku u̇ (needs Kd = 0 after eliminate_p), then
#               (I - V Kx) ẋ = A₀ x + B₀ u + V Ku u̇
# ---------------------------------------------------------------------------

"""
    stack_rows(eqs, field, n, T)

Matrix whose rows are `eq.coeffs.<field>` for the equations `eqs`.
"""
function stack_rows(eqs, field, n, T)
    M = zeros(T, length(eqs), n)
    for (i, eq) in enumerate(eqs)
        M[i, :] = getfield(eq.coeffs, field)
    end
    M
end

"""
    rowell_matrices(eqs, part, T)

The coefficient matrices P Q S V, H J L W, and Kx Kp Ku Kd.

    julia> smd = [(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 0, :spring, :k)];
    julia> p = Dict(:m => 2, :b => 1//2, :k => 8);
    julia> g = netlist(smd); nt = normal_tree(g); topo = rowell_topology(g, nt); part = rowell_partition(g, nt);
    julia> eqs = [branch_equation(b, g, nt, topo, part, p, Rational{Int}) for b in g.branches];
    julia> m = rowell_matrices(eqs, part, Rational{Int});
    julia> m.P, m.Q, m.S
    (Rational{Int64}[0 -1//2; 8 0], Rational{Int64}[-1//2; 0;;], Rational{Int64}[1//2; 0;;])
"""
function rowell_matrices(eqs, part, T)
    nx, nd, np, nu = length(part.x), length(part.d), length(part.p), length(part.u)
    xe = [e for e in eqs if e.role == :x]
    pe = [e for e in eqs if e.role == :p]
    de = [e for e in eqs if e.role == :d]
    (P=stack_rows(xe, :x, nx, T), Q=stack_rows(xe, :p, np, T),
     S=stack_rows(xe, :u, nu, T), V=stack_rows(xe, :d, nd, T),
     H=stack_rows(pe, :x, nx, T), J=stack_rows(pe, :p, np, T),
     L=stack_rows(pe, :u, nu, T), W=stack_rows(pe, :d, nd, T),
     Kx=stack_rows(de, :x, nx, T), Kp=stack_rows(de, :p, np, T),
     Ku=stack_rows(de, :u, nu, T), Kd=stack_rows(de, :d, nd, T))
end

"""
    eliminate_p(m)

Remove the dissipator and two-port variables p:
p = pX x + pU u + pD d, with (I - J) [pX pU pD] = [H L W].

    julia> e = eliminate_p(m);            # m from rowell_matrices' example
    julia> e.A0, e.B0
    (Rational{Int64}[-1//4 -1//2; 8 0], Rational{Int64}[1//2; 0;;])
"""
function eliminate_p(m)
    T = eltype(m.P)
    np = size(m.J, 1)
    nx, nu, nd = size(m.H, 2), size(m.L, 2), size(m.W, 2)
    if np == 0
        pX, pU, pD = zeros(T, 0, nx), zeros(T, 0, nu), zeros(T, 0, nd)
    else
        Y = lsolve(Matrix{T}(I, np, np) - m.J, hcat(m.H, m.L, m.W))
        pX, pU, pD = Y[:, 1:nx], Y[:, nx+1:nx+nu], Y[:, nx+nu+1:end]
    end
    (A0=m.P + m.Q * pX, B0=m.S + m.Q * pU, V0=m.V + m.Q * pD,
     Kx=m.Kx + m.Kp * pX, Ku=m.Ku + m.Kp * pU, Kd=m.Kd + m.Kp * pD,
     pX=pX, pU=pU, pD=pD)
end

negligible(x) = iszero(x)
negligible(x::AbstractFloat) = abs(x) < 1e-12

"""
    eliminate_d(e)

Remove the dependent-store variables d = Kx ẋ + Ku u̇ and solve for ẋ:
(I - V Kx) ẋ = A₀ x + B₀ u + V Ku u̇.  Returns A, B, E, and d in terms of
x, u, u̇ (dX, dU, dR).  With no dependent stores, A = A₀, B = B₀, E = 0.

    julia> series_C = [(1, 0, :voltage, :Vs), (1, 2, :capacitor, :C1), (2, 0, :capacitor, :C2)];
    julia> s = state_space(series_C, Dict(:C1 => 2, :C2 => 3)); s.A, s.B, s.E
    (Rational{Int64}[0;;], Rational{Int64}[0;;], Rational{Int64}[3//5;;])
"""
function eliminate_d(e)
    T = eltype(e.A0)
    nx, nu, nd = size(e.A0, 1), size(e.B0, 2), size(e.V0, 2)
    if nd == 0
        z = zeros(T, 0, nx)
        return (A=e.A0, B=e.B0, E=zeros(T, nx, nu),
                dX=z, dU=zeros(T, 0, nu), dR=zeros(T, 0, nu))
    end
    all(negligible, e.Kd) ||
        error("a dependent store's variable depends on another dependent store " *
              "(through a dissipator or two-port); not handled")
    M = Matrix{T}(I, nx, nx) - e.V0 * e.Kx
    A = lsolve(M, e.A0)
    B = lsolve(M, e.B0)
    E = lsolve(M, e.V0 * e.Ku)
    (A=A, B=B, E=E, dX=e.Kx * A, dU=e.Kx * B, dR=e.Kx * E + e.Ku)
end

"""
    primary_rows(part, e, d, nb, T)

Every branch's primary variable in terms of x, u, u̇: rows of PX, PU, PR
(indexed by branch number), so that primary(b) = PX[b,:]⋅x + PU[b,:]⋅u + PR[b,:]⋅u̇.
"""
function primary_rows(part, e, d, nb, T)
    nx, nu = length(part.x), length(part.u)
    PX, PU, PR = zeros(T, nb, nx), zeros(T, nb, nu), zeros(T, nb, nu)
    for (j, b) in enumerate(part.x_branches)
        PX[b.id, j] = 1
    end
    for (j, b) in enumerate(part.u_branches)
        PU[b.id, j] = 1
    end
    for (j, b) in enumerate(part.d_branches)
        PX[b.id, :], PU[b.id, :], PR[b.id, :] = d.dX[j, :], d.dU[j, :], d.dR[j, :]
    end
    for (j, b) in enumerate(part.p_branches)          # p = pX x + pU u + pD d
        PX[b.id, :] = e.pX[j, :] + transpose(d.dX) * e.pD[j, :]
        PU[b.id, :] = e.pU[j, :] + transpose(d.dU) * e.pD[j, :]
        PR[b.id, :] = transpose(d.dR) * e.pD[j, :]
    end
    PX, PU, PR
end
