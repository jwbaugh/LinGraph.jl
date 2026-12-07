# ---------------------------------------------------------------------------
# Exponential solutions of  ẋ = A x + B u + E u̇
#
#   x(t) = e^{At} (x0 - x_p(0)) + x_p(t)
#
# with a particular solution x_p for each kind of input:
#
#   Constant(u0)            u = u0             x_p = -A⁻¹ B u0
#   Ramp(r)                 u = r t            x_p = α t + β,  A α = -B r,
#                                                              A β = α - E r
#
#   If A is singular (a free mass, or a state added by augment), a constant
#   or ramp input can make the states grow like t, t², ...; then x_p is a
#   polynomial in t (polynomial_particular).
#   Harmonic(ua, ω; phase)  u = ua sin(ωt+φ)   x_p = p cos(ωt+φ) + q sin(ωt+φ),
#                                              (A² + ω² I) p = -ω (B + A E) ua,
#                                              q = A p / ω + E ua
#
# Inputs add:  Constant(1.0) + Harmonic(0.5, 3.0)  is superposition.
# phase = π/2 gives a cosine.
#
# x0 is the state just after t = 0.  (With E ≠ 0 a jump in u at t = 0 makes
# the state jump; give the state after the jump.)
# ---------------------------------------------------------------------------

abstract type Input end

struct Constant{V} <: Input
    u0::V
end
struct Ramp{V} <: Input
    r::V
end
struct Harmonic{V} <: Input
    ua::V
    ω::Float64
    φ::Float64
end
Harmonic(ua, ω; phase=0.0) = Harmonic(ua, float(ω), float(phase))

struct Superposition <: Input
    parts::Vector{Input}
end
Base.:+(a::Input, b::Input) = Superposition(Input[parts(a); parts(b)])
parts(a::Input) = Input[a]
parts(a::Superposition) = a.parts

vecof(v::Number) = [float(v)]
vecof(v) = float.(collect(v))

"""
    input_value(input, t), input_rate(input, t)

u(t) and u̇(t) for an input.
"""
input_value(c::Constant, t) = vecof(c.u0)
input_value(r::Ramp, t) = vecof(r.r) .* t
input_value(h::Harmonic, t) = vecof(h.ua) .* sin(h.ω * t + h.φ)
input_value(s::Superposition, t) = sum(input_value(p, t) for p in s.parts)
input_rate(c::Constant, t) = zero(vecof(c.u0))
input_rate(r::Ramp, t) = vecof(r.r)
input_rate(h::Harmonic, t) = vecof(h.ua) .* (h.ω * cos(h.ω * t + h.φ))
input_rate(s::Superposition, t) = sum(input_rate(p, t) for p in s.parts)

numeric(M::AbstractArray{<:Number}) = float.(M)
numeric(M) = error("the system matrices are not numeric; substitute values first (subst)")
matrices(sys::System) = (numeric(sys.A), numeric(sys.B), numeric(sys.E))

function checklen(B, v, what)
    size(B, 2) == length(v) ||
        error("$what has length $(length(v)); the system has $(size(B, 2)) input(s)")
end

"""
    particular(sys, input)   or   particular(A, B, E, input)

A particular solution x_p(t), returned as a function of t.
"""
particular(sys::System, inp) = particular(matrices(sys)..., inp)
particular(A, B, inp::Input) = particular(A, B, zeros(size(B)), inp)
particular(A, B, E, ::Nothing) = t -> zeros(size(A, 1))

issingular(A) = rank(A) < size(A, 1)

function particular(A, B, E, c::Constant)
    u0 = vecof(c.u0); checklen(B, u0, "Constant input")
    issingular(A) && return polynomial_particular(A, B, E, [u0])
    xp = -(A \ (B * u0))
    t -> xp
end

function particular(A, B, E, r::Ramp)
    rv = vecof(r.r); checklen(B, rv, "Ramp slope")
    issingular(A) && return polynomial_particular(A, B, E, [zero(rv), rv])
    α = -(A \ (B * rv))
    β = A \ (α - E * rv)
    t -> α * t + β
end

"""
    polynomial_particular(A, B, E, g)

A particular solution x_p = c₀ + c₁t + … + c_K t^K for a polynomial input
u = g[1] + g[2] t + …, when A may be singular.  Matching powers of t in
ẋ = Ax + Bu + Eu̇ gives, for k = 0 … K,

    (k+1) c_{k+1} - A c_k = B g_k + (k+1) E g_{k+1},      c_{K+1} = 0,

solved by least squares, raising K until the equations are met exactly.

    julia> A = [0.0 0; 1 0]; B = [1.0; 0;;];           # free unit mass, x = ∫v
    julia> xp = polynomial_particular(A, B, zeros(2, 1), [[1.0]]); xp(2.0)
    ≈ [2.0, 2.0]                                        # v = t, x = t²/2
"""
function polynomial_particular(A, B, E, g)
    n = size(A, 1)
    gk(k) = k + 1 <= length(g) ? g[k+1] : zeros(size(B, 2))
    for K in length(g)-1:length(g)-1+n
        M = zeros(n * (K + 1), n * (K + 1))
        rhs = zeros(n * (K + 1))
        blk(k) = n*k+1:n*(k+1)
        for k in 0:K
            M[blk(k), blk(k)] = -A
            k < K && (M[blk(k), blk(k + 1)] = (k + 1) * I(n))
            rhs[blk(k)] = B * gk(k) + (k + 1) * (E * gk(k + 1))
        end
        c = pinv(M) * rhs
        if norm(M * c - rhs) <= 1e-9 * max(1.0, norm(rhs))
            cs = [c[blk(k)] for k in 0:K]
            return t -> sum(cs[k+1] * t^k for k in 0:K)
        end
    end
    error("no polynomial particular solution found")
end

function particular(A, B, E, h::Harmonic)
    ua = vecof(h.ua); checklen(B, ua, "Harmonic amplitude")
    iszero(h.ω) && error("Harmonic: ω must be nonzero (use Constant)")
    ω, φ = h.ω, h.φ
    p = (A^2 + ω^2 * I) \ (-ω * ((B + A * E) * ua))
    q = (A * p) / ω + E * ua
    t -> p * cos(ω * t + φ) + q * sin(ω * t + φ)
end

function particular(A, B, E, s::Superposition)
    fs = [particular(A, B, E, p) for p in s.parts]
    t -> sum(f(t) for f in fs)
end

"""
    response(sys, x0, input, ts)

States at the times `ts`:  x(t) = e^{At}(x0 - x_p(0)) + x_p(t).
`input` is `nothing` for the free response.  Returns a vector of state
vectors, so `getindex.(xs, 1)` is the first state's history.
"""
function response(sys::System, x0, inp, ts)
    A, B, E = matrices(sys)
    length(x0) == size(A, 1) || error("x0 has length $(length(x0)); the states are $(sys.x)")
    xp = particular(A, B, E, inp)
    h0 = float.(collect(x0)) - xp(0.0)
    if ts isa AbstractRange && length(ts) > 1
        Φ = exp(A * float(step(ts)))      # exact one-step transition
        h = exp(A * float(first(ts))) * h0
        out = Vector{Vector{Float64}}(undef, length(ts))
        for (k, t) in enumerate(ts)
            out[k] = h + xp(t)
            h = Φ * h
        end
        return out
    end
    [exp(A * t) * h0 + xp(t) for t in ts]
end

"""
    output_response(sys, names, xs, input, ts)

Outputs y = C x + D u + F u̇ for the states `xs` returned by `response`.
"""
function output_response(sys::System, names, xs, inp, ts)
    C, D, F = map(numeric, outputs(sys, names))
    z(t) = inp === nothing ? zeros(size(D, 2)) : input_value(inp, t)
    zr(t) = inp === nothing ? zeros(size(D, 2)) : input_rate(inp, t)
    [C * x + D * z(t) + F * zr(t) for (x, t) in zip(xs, ts)]
end

"""
    modes(sys)

Eigenvalues and eigenvectors of A (numeric).
"""
modes(sys::System) = eigen(numeric(sys.A))

# ---------------------------------------------------------------------------
# lingraph.jl v0.3 names, with the harmonic formulas corrected
# ---------------------------------------------------------------------------

particular_constant(A, B, u0) = particular(A, B, Constant(u0))
particular_ramp(A, B, r) = particular(A, B, Ramp(r))
particular_harmonic(A, B, ua, ω) = particular(A, B, Harmonic(ua, ω))
particular_harmonic_cos(A, B, ua, ω) = particular(A, B, Harmonic(ua, ω; phase=π/2))
