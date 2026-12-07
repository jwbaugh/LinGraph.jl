# ---------------------------------------------------------------------------
# report: a fixed-format text report, in the style of LINDO's
#
#   LINEAR GRAPH MODEL REPORT
#   BRANCHES AS ENTERED      what the program read, one line per branch
#   NODES                    which branches meet at each node
#   CHECKS                   input checks, tree diagnostics, excess states
#   NORMAL TREE              tree branches and links
#   BRANCH EQUATIONS         one per branch, in primary variables
#   STATE EQUATIONS          A, B (and E) as labeled tables
#   MODES                    eigenvalues; ωn and ζ, or a time constant
#   OUTPUTS                  C, D (and F), if outputs are asked for
#
# Same sections, same order, every time, so it can be learned once.
# If the tree has errors, the report stops after NORMAL TREE.
# ---------------------------------------------------------------------------

"""
    fmt(x)

A number as students would write it: 1/2, 8, 0.25, -0.5.

    julia> fmt(1//2), fmt(8//1), fmt(0.25), fmt(-1/3)
    ("1/2", "8", "0.25", "-0.333333")
"""
fmt(x::Rational) = denominator(x) == 1 ? string(numerator(x)) : "$(numerator(x))/$(denominator(x))"
fmt(x::Integer) = string(x)
fmt(x::AbstractFloat) = abs(x) < 1e-12 ? "0" : @sprintf("%.6g", x)
function fmt(z::Complex)
    a, b = real(z), imag(z)
    abs(b) < 1e-12 && return fmt(a)
    (abs(a) < 1e-12 ? "" : fmt(a) * (b < 0 ? " - " : " + ")) * fmt(abs(b)) * "i"
end
fmt(x) = string(x)

"""
    fmt(M)

A vector or matrix with plain numbers, on one line.

    julia> fmt([-1//4 -1//2; 8 0]), fmt([1//2; 0;;]), fmt([0.9999999999999998, 1.0])
    ("[-1/4 -1/2; 8 0]", "[1/2; 0]", "[1, 1]")
"""
fmt(v::AbstractVector) = "[" * join(fmt.(v), ", ") * "]"
fmt(M::AbstractMatrix) = "[" * join([join(fmt.(M[i, :]), " ") for i in 1:size(M, 1)], "; ") * "]"

heading(io, title) = println(io, "\n ", title)

# Report lines are kept within 79 columns: notes wrap at WRAP characters
# after a continuation indent of 9.
const WRAP = 70

"""
    role_text(b, nt, part)

What a branch does in the model, in words.
"""
function role_text(b::Branch, nt, part)
    r = partition_role(b, part)
    b.kind == :source && return b.etype == :A ? "across source" : "through source"
    b.kind == :coupled && return "two-port side $(b.port)"
    b.etype == :D && return "dissipator"
    kind = b.etype == :A ? "A store" : "T store"
    r == :x ? "$kind, state" : "$kind, dependent"
end

function value_text(b::Branch, params)
    b.kind == :source && return "input"
    try
        fmt(value(b, params))
    catch
        "?"
    end
end

"""
    table(io, header, rows; right)

Print rows of strings in aligned columns; columns in `right` are right-aligned.
"""
function table(io, header, rows; right=Int[])
    all_rows = vcat([header], rows)
    w = [maximum(textwidth(r[j]) for r in all_rows) for j in eachindex(header)]
    for (k, r) in enumerate(all_rows)
        cells = [j in right ? lpad(r[j], w[j]) : rpad(r[j], w[j]) for j in eachindex(r)]
        println(io, "   ", rstrip(join(cells, "  ")))
        k == 1 && println(io, "   ", join([header[j] == "|" ? "|" : "-"^w[j] for j in eachindex(w)], "  "))
    end
end

function report_branches(io, g, nt, part, params)
    heading(io, "BRANCHES AS ENTERED")
    rows = [[string(b.id), string(b.from), string(b.to), string(b.elem), labelname(b.label),
             value_text(b, params), is_tree_branch(b, nt) ? "tree" : "link",
             role_text(b, nt, part), string(primary_variable(b, nt))] for b in g.branches]
    table(io, ["BRANCH", "FROM", "TO", "ELEMENT", "LABEL", "VALUE", "IN", "ROLE", "PRIMARY"],
          rows; right=[1, 2, 3])
end

function report_nodes(io, g)
    heading(io, "NODES   (+n: branch n leaves the node, -n: it enters)")
    refs = reference_nodes(g.branches)
    rows = Vector{String}[]
    for n in nodes(g)
        bs = String[]
        for b in g.branches
            b.from == n && push!(bs, "+$(b.id)")
            b.to == n && push!(bs, "-$(b.id)")
        end
        push!(rows, [string(n), join(bs, " "), n in refs ? "reference" : ""])
    end
    table(io, ["NODE", "BRANCHES", ""], rows; right=[1])
end

function report_checks(io, nt)
    heading(io, "CHECKS")
    table(io, ["RESULT", "CHECK"], [[r, what] for (r, what) in checklist(nt.messages)])
    isempty(nt.messages) && return
    println(io)
    for m in nt.messages
        for (k, line) in enumerate(wrap(m, WRAP))
            println(io, k == 1 ? "   " : "         ", line)
        end
    end
end

"""
    wrap(text, width)

Split text into lines of at most `width` characters, at spaces.
"""
function wrap(text, width)
    lines, line = String[], ""
    for w in split(text, ' ')
        if !isempty(line) && textwidth(line) + 1 + textwidth(w) > width
            push!(lines, line); line = w
        else
            line = isempty(line) ? String(w) : line * " " * w
        end
    end
    push!(lines, line)
    lines
end

function report_tree(io, nt)
    heading(io, "NORMAL TREE")
    items(bs) = isempty(bs) ? ["none"] : ["$(b.elem) $(labelname(b.label)) ($(b.id))" for b in bs]
    for (name, bs) in (("tree:   ", nt.tree), ("links:  ", nt.links))
        for (k, line) in enumerate(wrap_items(items(bs), 79 - 11))   # continue under the list
            println(io, k == 1 ? "   $name" : " "^11, line)
        end
    end
end

function report_equations(io, sys)
    heading(io, "BRANCH EQUATIONS   (in primary variables, before elimination)")
    header = ["BRANCH", "ELEMENT", "ROLE"]
    rows = [[string(eq.id), "$(eq.elem) $(labelname(eq.label))", string(eq.role)] for eq in sys.eqs]
    eqs = [replace(equation_string(eq, sys.part), r"(-?\d+)//(\d+)" => s"\1/\2") for eq in sys.eqs]
    w = [maximum(textwidth(r[j]) for r in vcat([header], rows)) for j in 1:3]
    left(r) = "   " * join([j == 1 ? lpad(r[j], w[j]) : rpad(r[j], w[j]) for j in 1:3], "  ") * "  "
    room = max(79 - textwidth(left(header)), 30)               # the equation column
    println(io, left(header), "EQUATION")
    println(io, "   ", join(["-"^w[j] for j in 1:3], "  "), "  ",
            "-"^min(room, maximum(textwidth, eqs)))
    for (r, e) in zip(rows, eqs)
        for (k, line) in enumerate(wrap_terms(e, room))
            println(io, k == 1 ? left(r) : " "^textwidth(left(r)) * "  ", line)
        end
    end
end

"""
    wrap_items(items, width)

Join items with ", " into lines of at most `width` characters, breaking only
between items.
"""
function wrap_items(items, width)
    lines, line = String[], ""
    for (i, it) in enumerate(items)
        piece = i < length(items) ? it * "," : it
        if !isempty(line) && textwidth(line) + 1 + textwidth(piece) > width
            push!(lines, line); line = piece
        else
            line = isempty(line) ? piece : line * " " * piece
        end
    end
    push!(lines, line)
    lines
end

"""
    wrap_terms(eq, width)

Break an equation into lines of at most `width` characters, only before a
`+` or `-` term, so each line starts with its sign.

    julia> wrap_terms("d/dt v = -1/2 F_k - 1/2 F_b + 1/2 Fs", 22)
    2-element Vector{String}: "d/dt v = -1/2 F_k", "- 1/2 F_b + 1/2 Fs"
"""
function wrap_terms(eq, width)
    lines, line = String[], ""
    for t in split(eq, r" (?=[+-] )")
        if !isempty(line) && textwidth(line) + 1 + textwidth(t) > width
            push!(lines, line); line = String(t)
        else
            line = isempty(line) ? String(t) : line * " " * t
        end
    end
    push!(lines, line)
    lines
end

"""
    matrix_table(io, rowlabels, blocks)

A labeled table of matrix blocks side by side, e.g. A | B.
"""
function matrix_table(io, rowlabels, blocks)
    header = [""]
    for (name, cols, M) in blocks
        push!(header, "|"); append!(header, cols)
    end
    rows = Vector{String}[]
    for i in eachindex(rowlabels)
        r = [rowlabels[i]]
        for (name, cols, M) in blocks
            push!(r, "|"); append!(r, [fmt(M[i, j]) for j in 1:size(M, 2)])
        end
        push!(rows, r)
    end
    titles = join(["$(name): $(join(cols, ", "))" for (name, cols, M) in blocks], "   ")
    println(io, "   columns  ", titles)
    table(io, header, rows; right=collect(2:length(header)))
end

function report_state(io, sys)
    n, m = length(sys.x), length(sys.u)
    eq = all(iszero, sys.E) ? "ẋ = A x + B u" : "ẋ = A x + B u + E u̇"
    heading(io, "STATE EQUATIONS   $eq")
    println(io, "   order $n;  states x = [", join(sys.x, ", "), "];  inputs u = [", join(labelname.(sys.u), ", "), "]")
    blocks = Any[("A", string.(sys.x), sys.A)]
    m > 0 && push!(blocks, ("B", labelname.(sys.u), sys.B))
    all(iszero, sys.E) || push!(blocks, ("E", ["d/dt " * labelname(u) for u in sys.u], sys.E))
    matrix_table(io, ["d/dt " * string(x) for x in sys.x], blocks)
end

function report_modes(io, sys)
    heading(io, "MODES   (eigenvalues of A)")
    A = try
        numeric(sys.A)
    catch
        nothing
    end
    if A === nothing || !(eltype(A) <: AbstractFloat)
        println(io, "   symbolic A: substitute values (subst) to see the modes")
        return
    end
    rows = Vector{String}[]
    for λ in sort(eigvals(A); by=z -> (real(z), imag(z)))
        a, b = real(λ), imag(λ)
        b < -1e-12 && continue                               # a ± bi listed once
        if abs(b) < 1e-12
            what = abs(a) < 1e-12 ? "constant: free motion, integral, excess state" :
                   a < 0 ? "decays, τ = $(fmt4(-1 / a))" : "grows, τ = $(fmt4(1 / a)): unstable"
            push!(rows, [fmt4(a), "", "", what])
        else
            push!(rows, ["$(fmt4(a)) ± $(fmt4(b))i", fmt4(abs(λ)), fmt4(-a / abs(λ)),
                         "oscillates, ωd = $(fmt4(b))"])
        end
    end
    if all(r -> isempty(r[2]), rows)                         # no oscillating mode
        table(io, ["EIGENVALUE", "MEANING"], [[r[1], r[4]] for r in rows])
    else
        table(io, ["EIGENVALUE", "ωn", "ζ", "MEANING"], rows)
    end
end

"A number to 4 significant digits, for the modes table."
fmt4(x) = abs(x) < 1e-12 ? "0" : @sprintf("%.4g", x)

function report_outputs(io, sys, names)
    isempty(names) && return
    o = outputs(sys, names)
    eq = all(iszero, o.F) ? "y = C x + D u" : "y = C x + D u + F u̇"
    heading(io, "OUTPUTS   $eq")
    blocks = Any[("C", string.(sys.x), o.C)]
    isempty(sys.u) || push!(blocks, ("D", labelname.(sys.u), o.D))
    all(iszero, o.F) || push!(blocks, ("F", ["d/dt " * labelname(u) for u in sys.u], o.F))
    matrix_table(io, string.(names), blocks)
end

"""
    report(input, params=nothing; outputs=[], io=stdout)
    report(sys; outputs=[], io=stdout)

The model as a text report: what was entered, the checks, the tree, the
branch equations, A and B (and E), the modes, and any outputs asked for.
Returns the System (or nothing if the tree has errors).

    julia> smd = [(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 0, :spring, :k)];
    julia> sys = report(smd, Dict(:m => 2, :b => 1//2, :k => 8); outputs=[:F_b]);
"""
function report(input, params=nothing; outputs=Symbol[], io::IO=stdout)
    g = netlist(input)
    nt = normal_tree(g)
    prepend!(nt.messages, input_checks(g))
    report_header(io, g, nt)
    if nt.errors
        report_branches(io, g, nt, rowell_partition(g, nt), params)
        report_nodes(io, g)
        report_checks(io, nt)
        report_tree(io, nt)
        println(io, "\n STATE EQUATIONS   not formed: fix the errors under CHECKS first.")
        return nothing
    end
    sys = with_logger(NullLogger()) do
        state_space(g, params)
    end
    report_body(io, sys, outputs)
    sys
end

function report(sys::System; outputs=Symbol[], io::IO=stdout)
    report_header(io, sys.netlist, sys.nt)
    report_body(io, sys, outputs)
    sys
end

function report_header(io, g, nt)
    np = length(pieces(g.branches))
    println(io, " LINEAR GRAPH MODEL REPORT   (LinGraph $(LINGRAPH_VERSION))")
    println(io, "   branches: $(length(g.branches))   nodes: $(length(nodes(g)))   pieces: $np   " *
                "tree branches: $(length(nt.tree))   links: $(length(nt.links))")
end

function report_body(io, sys, names)
    g, nt = sys.netlist, sys.nt
    report_branches(io, g, nt, sys.part, sys.params)
    report_nodes(io, g)
    report_checks(io, nt)
    report_tree(io, nt)
    report_equations(io, sys)
    report_state(io, sys)
    report_modes(io, sys)
    report_outputs(io, sys, names)
end
