# ---------------------------------------------------------------------------
# state_space: the whole path, one named step per line
# ---------------------------------------------------------------------------

struct System{T}
    netlist::Netlist
    nt::NormalTree
    topo::Any
    part::Any
    eqs::Vector{Any}
    x::Vector{Symbol}
    u::Vector{Any}            # the input labels, as given
    A::Matrix{T}
    B::Matrix{T}
    E::Matrix{T}
    PX::Matrix{T}             # primary variables in x, u, u̇ (see primary_rows)
    PU::Matrix{T}
    PR::Matrix{T}
    params::Any
end

# so that  x, u, A, B = state_space(...)  works, as with lingraph.jl v0.3
Base.iterate(s::System, i=1) = i > 4 ? nothing : ((s.x, s.u, s.A, s.B)[i], i + 1)
Base.length(::System) = 4

"""
    number_type(g, params)

The number type for the matrices: Rational for integer data (so 1/k stays
exact), otherwise whatever the element constants promote to.
"""
function number_type(g::Netlist, params)
    if params === nothing && any(b -> b.label isa Symbol && b.kind != :source, g.branches)
        error("labels are Symbols: give values, e.g. state_space(input, Dict(:m => 1.0, ...)), " *
              "or load Symbolics (using Symbolics) and use @variables labels")
    end
    cs = Any[elconst(b, params) for b in g.branches if b.kind != :source]
    T = isempty(cs) ? Int : promote_type(Int, map(typeof, cs)...)
    T <: Integer ? Rational{Int} : T
end

"""
    state_space(input, params=nothing)

ẋ = A x + B u + E u̇ from a list of branches.  `params` maps labels to
values; without it the labels are used (symbolic labels need `using Symbolics`).

    julia> sys = state_space([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 0, :spring, :k)],
                             Dict(:m => 2, :b => 1//2, :k => 8));
    julia> sys.x, sys.A
    ([:v_m, :F_k], Rational{Int64}[-1//4 -1//2; 8 0])
    julia> x, u, A, B = sys;          # destructures like v0.3
"""
function state_space(input, params=nothing)
    g    = netlist(input)
    nt   = normal_tree(g)
    prepend!(nt.messages, input_checks(g))
    show_tree_notes(nt)
    topo = rowell_topology(g, nt)
    part = rowell_partition(g, nt)
    note_excess!(nt, excess_states(g, nt, topo, part))
    T    = number_type(g, params)
    eqs  = [branch_equation(b, g, nt, topo, part, params, T) for b in g.branches]
    m    = rowell_matrices(eqs, part, T)
    e    = eliminate_p(m)
    d    = eliminate_d(e)
    PX, PU, PR = primary_rows(part, e, d, length(g.branches), T)
    c(M) = cleanup.(M)
    System{T}(g, nt, topo, part, eqs, part.x, Any[b.label for b in part.u_branches],
              c(d.A), c(d.B), c(d.E), c(PX), c(PU), c(PR), params)
end

"A note as lines of at most WRAP characters, for Julia's log display."
wrapped(msg) = join(wrap(msg, WRAP), "\n")

"""
    show_tree_notes(nt)

Show the input checks and the tree's notes; stop if any is an error.
"""
function show_tree_notes(nt::NormalTree)
    for msg in nt.messages
        startswith(msg, "Error") ? @warn(wrapped(msg)) : @info(wrapped(msg))
    end
    nt.errors && error("the normal tree has errors; see the messages above")
end

"""
    note_excess!(nt, notes)

Show the excess-state and invariant notes, and keep them with the tree's notes.
"""
function note_excess!(nt::NormalTree, notes)
    foreach(n -> @info(wrapped(n)), notes)
    append!(nt.messages, notes)
end

"""
    variable_row(sys, name)

Any branch variable (across or through, by name) in terms of x, u, u̇:
returns rows (c, d, f) with  var = c⋅x + d⋅u + f⋅u̇.

    julia> variable_row(sys, :F_b)      # spring-mass-damper: F_b = b v_m
    (Rational{Int64}[1//2, 0], Rational{Int64}[0], Rational{Int64}[0])
"""
function variable_row(sys::System, name)
    k = Symbol(string(name))
    for b in sys.netlist.branches
        k in (b.across, b.through) || continue
        if k == primary_variable(b, sys.nt)
            return sys.PX[b.id, :], sys.PU[b.id, :], sys.PR[b.id, :]
        end
        r = secondary_in_primaries(b, sys.topo, length(sys.netlist.branches))
        return (cleanup.(transpose(sys.PX) * r), cleanup.(transpose(sys.PU) * r),
                cleanup.(transpose(sys.PR) * r))
    end
    j = findfirst(==(k), sys.x)                    # a state added by augment
    if j !== nothing
        T = eltype(sys.A)
        c = zeros(T, length(sys.x)); c[j] = 1
        return c, zeros(T, length(sys.u)), zeros(T, length(sys.u))
    end
    error("no variable $k")
end

"""
    outputs(sys, names)

Output matrices for  y = C x + D u + F u̇.

    julia> o = outputs(sys, [:F_b, :v_m]); o.C
    2×2 Matrix{Rational{Int64}}:
     1//2  0
      1    0
"""
function outputs(sys::System{T}, names) where {T}
    rows = [variable_row(sys, n) for n in names]
    mat(k) = isempty(rows) ? zeros(T, 0, 0) : permutedims(hcat([r[k] for r in rows]...))
    (C=mat(1), D=mat(2), F=mat(3))
end

"""
    show_equations(sys)

Print every branch equation in primary variables (before elimination).
"""
function show_equations(io::IO, sys::System)
    for eq in sys.eqs
        println(io, rpad("$(eq.elem) $(eq.label)", 18), rpad(string(eq.role), 3), equation_string(eq, sys.part))
    end
end
show_equations(sys::System) = show_equations(stdout, sys)

"""
    map_numbers(f, sys)

A copy of `sys` with `f` applied to every coefficient matrix and branch
equation (`subst`, from the Symbolics extension, uses this).
"""
function map_numbers(f, s::System)
    fe(eq) = merge(eq, (coeffs=map(f, eq.coeffs),))
    A = f(s.A)
    System{eltype(A)}(s.netlist, s.nt, s.topo, s.part, Any[fe(eq) for eq in s.eqs], s.x, s.u,
                      A, f(s.B), f(s.E), f(s.PX), f(s.PU), f(s.PR), s.params)
end
