# ---------------------------------------------------------------------------
# Integral outputs (Rowell's SYREP: angle = integral(WJ))
#
# A displacement is the integral of a velocity, and it is not one of the
# graph's states.  augment adds it as a new state ξ with
#
#   ξ̇ = (any branch variable) = c x + d u + f u̇,
#
# so the matrices grow by one row and column:
#
#   A_new = [A 0; c 0],   B_new = [B; d],   E_new = [E; f].
#
# The new state has eigenvalue 0, so A_new is singular; particular() then
# uses a polynomial particular solution (see response.jl).
#
# When a spring already spans the same two nodes, the new state repeats
# what the spring knows: x_m - F_k/k never changes (an invariant, like an
# excess state).  It is still right, just one order more than needed.
# ---------------------------------------------------------------------------

"""
    integral(name)
    integral(name => coefficient, ...)

The integral of a branch variable, or of a combination of them, for `augment`.

    julia> integral(:v_m)                    # position of mass m
    julia> integral(:v_m2 => 1, :v_m1 => -1) # m2's position relative to m1
"""
struct Integral
    terms::Vector{Pair{Symbol,Any}}
end
integral(name) = Integral([Symbol(string(name)) => 1])
integral(ps::Pair...) = Integral([Symbol(string(first(p))) => last(p) for p in ps])

"""
    integral_row(sys, ∫)

The integrand as rows (c, d, f): integrand = c⋅x + d⋅u + f⋅u̇.

    julia> integral_row(sys, integral(:v_m))      # spring-mass-damper
    (Rational{Int64}[1, 0], Rational{Int64}[0], Rational{Int64}[0])
"""
function integral_row(sys::System, ∫::Integral)
    c, d, f = zero(sys.A[1, :]), zero(sys.B[1, :]), zero(sys.B[1, :])
    for (name, k) in ∫.terms
        rc, rd, rf = variable_row(sys, name)
        c, d, f = c + k * rc, d + k * rd, f + k * rf
    end
    cleanup.(c), cleanup.(d), cleanup.(f)
end

"""
    augment(sys, name => integral(...), ...)

Add one state per integral, named `name`.  The new states come last in x
and are outputs like any other variable.

    julia> sys2 = augment(sys, :x_m => integral(:v_m)); sys2.x
    [:v_m, :F_k, :x_m]
    julia> sys2.A
    Rational{Int64}[-1//4 -1//2 0; 8 0 0; 1 0 0]
"""
function augment(sys::System{T}, pairs::Pair...) where {T}
    n0 = length(sys.x)
    for (name, ∫) in pairs
        c, d, f = integral_row(sys, ∫)
        sys = add_state(sys, Symbol(string(name)), c, d, f)
    end
    note_repeats(sys, n0)
    sys
end

"""
    note_repeats(sys, n0)

Say when a state added by augment (states after n0) repeats what the
others know: an invariant that involves it.
"""
function note_repeats(sys::System{T}, n0) where {T}
    T <: Union{Integer,Rational,AbstractFloat} || return
    for w in invariants(sys; io=devnull)
        any(j -> abs(w[j]) > 1e-9 * maximum(abs, w), n0+1:length(w)) || continue
        @info wrapped("Note: $(combination_string(w, sys.x)) never changes: " *
              "the added state repeats what the other states know (a spring already measures it).")
    end
end

"""
    add_state(sys, name, c, d, f)

`sys` with one more state, whose derivative is c⋅x + d⋅u + f⋅u̇.
"""
function add_state(s::System{T}, name::Symbol, c, d, f) where {T}
    n = length(s.x)
    A = [s.A zeros(T, n, 1); transpose(c) zero(T)]
    B = [s.B; transpose(d)]
    E = [s.E; transpose(f)]
    PX = [s.PX zeros(T, size(s.PX, 1), 1)]         # branch variables don't use ξ
    System{T}(s.netlist, s.nt, s.topo, s.part, s.eqs, [s.x; name], s.u,
              cleanup.(A), cleanup.(B), cleanup.(E), PX, s.PU, s.PR, s.params)
end
