# LinGraphSymbolicsExt -- symbolic labels through the same core
#
# Loaded by itself when Symbolics is loaded with LinGraph:
#
#   using LinGraph, Symbolics
#   @variables Fs m b k
#   sys = state_space([(0,1,:force,Fs), (1,0,:mass,m), (1,0,:damper,b), (1,0,:spring,k)])
#   sys.A                                  # symbolic
#   nsys = subst(sys, Dict(m => 1.0, b => 0.4, k => 9.0))
#   xs = response(nsys, [0.0, 0.0], Constant(1.0), 0:0.01:10)
#
# Nothing new is computed here: the core is generic over the number type,
# so Num labels simply flow through it.  This file adds simplification,
# a symbolic-safe linear solve, and substitution.

module LinGraphSymbolicsExt

using Symbolics
using LinearAlgebra
import LinGraph
using LinGraph: System, subst

tidy(x) = Symbolics.simplify(x)

LinGraph.cleanup(x::Num) = tidy(x)
LinGraph.negligible(x::Num) = iszero(tidy(x))
LinGraph.lsolve(M::AbstractMatrix{Num}, Y::AbstractVecOrMat) = LinGraph.gauss(M, Y; tidy=tidy)

function LinGraph.numeric(M::AbstractArray{Num})
    vals = Symbolics.value.(M)
    all(v -> v isa Number, vals) ||
        error("the system still has symbols $(unique(vcat(Symbolics.get_variables.(M)...))); use subst first")
    float.(vals)
end

# subst (documented in LinGraph): an array, as in lingraph.jl v0.3, or a System
LinGraph.subst(a::AbstractArray, p) = map(x -> Float64(Symbolics.value(substitute(x, p))), a)
LinGraph.subst(a::AbstractArray{<:Union{Integer,Rational,AbstractFloat}}, p) = Float64.(a)
LinGraph.subst(x::Num, p) = Float64(Symbolics.value(substitute(x, p)))

LinGraph.subst(s::System, p) = LinGraph.map_numbers(M -> subst(M, p), s)

end # module
