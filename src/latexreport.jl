# ---------------------------------------------------------------------------
# latex_report: the report as Markdown with typeset math, for Pluto
#
# The same sections as `report`, but the equations and matrices are LaTeX,
# which Pluto (and Jupyter, VS Code) typeset with MathJax: no TeX needed.
# It uses only Julia's standard Markdown.  Symbolic entries print as text
# unless Latexify is loaded (with Symbolics), which typesets them properly.
# ---------------------------------------------------------------------------

const GREEK = Dict('Ω' => "\\Omega", 'ω' => "\\omega", 'θ' => "\\theta", 'τ' => "\\tau",
                   'ζ' => "\\zeta", 'α' => "\\alpha", 'β' => "\\beta", 'γ' => "\\gamma",
                   'δ' => "\\delta", 'λ' => "\\lambda", 'μ' => "\\mu", 'ρ' => "\\rho",
                   'σ' => "\\sigma", 'φ' => "\\phi", 'ψ' => "\\psi", 'Φ' => "\\Phi")
const SUBDIGIT = Dict(zip("₀₁₂₃₄₅₆₇₈₉", "0123456789"))

"""
    texlabel(s)

A label in LaTeX: a letter then the rest as a subscript.

    julia> texlabel("Fs"), texlabel("k1"), texlabel("m₂"), texlabel("Ω"), texlabel("m")
    ("F_{s}", "k_{1}", "m_{2}", "\\\\Omega", "m")
"""
function texlabel(s::AbstractString)
    s = join(get(SUBDIGIT, c, c) for c in s)              # m₂ -> m2
    head, rest = first(s), s[nextind(s, 1):end]
    h = haskey(GREEK, head) ? GREEK[head] * " " : string(head)
    isempty(rest) ? rstrip(h) : "$(rstrip(h))_{$(join(get(GREEK, c, string(c)) for c in rest))}"
end

"""
    texvar(name)

A variable name in LaTeX: v_m -> v_{m}, F_k1 -> F_{k_{1}}, Ω_J -> \\Omega_{J}.

    julia> texvar(:F_k1), texvar(:v_m), texvar(:Fs)
    ("F_{k_{1}}", "v_{m}", "F_{s}")
"""
function texvar(name)
    s = string(name)
    i = findfirst('_', s)
    i === nothing && return texlabel(s)
    head, rest = s[1:prevind(s, i)], s[nextind(s, i):end]
    "$(texlabel(head))_{$(texlabel(rest))}"
end

texdot(name) = (s = texvar(name); i = findfirst('_', s);
                i === nothing ? "\\dot{$s}" : "\\dot{$(s[1:prevind(s, i)])}$(s[i:end])")

"""
    tex(x)

A number in LaTeX: 1//2 -> \\tfrac{1}{2}, 0.25 -> 0.25.  The Latexify extension adds
symbolic entries.
"""
tex(x::Integer) = string(x)
tex(x::Rational) = denominator(x) == 1 ? string(numerator(x)) :
                   (x < 0 ? "-" : "") * "\\tfrac{$(abs(numerator(x)))}{$(denominator(x))}"
function tex(x::AbstractFloat)
    abs(x) < 1e-12 && return "0"
    s = @sprintf("%.4g", x)
    occursin('e', s) || return s
    m, e = split(s, 'e')
    "$m \\times 10^{$(parse(Int, e))}"
end
function tex(z::Complex)
    a, b = real(z), imag(z)
    abs(b) < 1e-12 && return tex(a)
    (abs(a) < 1e-12 ? "" : tex(a) * (b < 0 ? " - " : " + ")) * tex(abs(b)) * "\\,i"
end
tex(x) = string(x)

needs_parens(t) = occursin(r"[+]|.-", t)       # a sum, or a minus after the start

"""
    tex_terms(coeffs, names)

Σ cᵢ nameᵢ in LaTeX, skipping zeros.
"""
function tex_terms(coeffs, names)
    out = ""
    for (c, n) in zip(coeffs, names)
        iszero(c) && continue
        v = texvar(n)
        t = isequal(c, 1) ? "+ $v" : isequal(c, -1) ? "- $v" : begin
            ct = tex(c)
            needs_parens(ct) ? "+ \\left($ct\\right) $v" :
            startswith(ct, "-") ? "- $(ct[2:end]) $v" : "+ $ct $v"
        end
        out *= " " * t
    end
    out = strip(out)
    isempty(out) ? "0" : startswith(out, "+ ") ? out[3:end] : out
end

"""
    equation_tex(eq, part)

One branch equation in LaTeX, for an aligned block.
"""
function equation_tex(eq, part)
    rhs = join([tex_terms(c, n) for (c, n) in ((eq.coeffs.x, part.x), (eq.coeffs.d, part.d),
                                               (eq.coeffs.p, part.p), (eq.coeffs.u, part.u))
                if any(!iszero, c)], " + ")
    rhs = isempty(rhs) ? "0" : replace(rhs, "+ - " => "- ")
    eq.kind == :state     && return "$(texdot(eq.lhs)) &= $rhs"
    eq.kind == :dependent && return "$(texvar(eq.lhs)) &= \\frac{d}{dt}\\left($rhs\\right)"
    eq.kind == :source    && return "$(texvar(eq.lhs)) &= \\text{input}"
    "$(texvar(eq.lhs)) &= $rhs"
end

bmatrix(M) = "\\begin{bmatrix} " *
             join([join([tex(M[i, j]) for j in 1:size(M, 2)], " & ") for i in 1:size(M, 1)], " \\\\ ") *
             " \\end{bmatrix}"
bvector(names; f=texvar) = "\\begin{bmatrix} " * join(f.(names), " \\\\ ") * " \\end{bmatrix}"

"""
    state_tex(sys)

ẋ = A x + B u (+ E u̇) as one matrix equation.
"""
function state_tex(sys)
    s = "$(bvector(sys.x; f=texdot)) = $(bmatrix(sys.A)) $(bvector(sys.x))"
    isempty(sys.u) || (s *= " + $(bmatrix(sys.B)) $(bvector(labelname.(sys.u)))")
    all(iszero, sys.E) || (s *= " + $(bmatrix(sys.E)) $(bvector(labelname.(sys.u); f=texdot))")
    s
end

function outputs_tex(sys, names)
    o = outputs(sys, names)
    s = "$(bvector(string.(names))) = $(bmatrix(o.C)) $(bvector(sys.x))"
    isempty(sys.u) || all(iszero, o.D) || (s *= " + $(bmatrix(o.D)) $(bvector(labelname.(sys.u)))")
    all(iszero, o.F) || (s *= " + $(bmatrix(o.F)) $(bvector(labelname.(sys.u); f=texdot))")
    s
end

function mode_rows(sys)
    A = try
        numeric(sys.A)
    catch
        nothing
    end
    (A === nothing || !(eltype(A) <: AbstractFloat)) && return nothing
    rows = String[]
    for λ in sort(eigvals(A); by=z -> (real(z), imag(z)))
        a, b = real(λ), imag(λ)
        b < -1e-12 && continue
        if abs(b) < 1e-12
            what = abs(a) < 1e-12 ? "constant: free motion, integral, excess state" :
                   a < 0 ? "decays, \$\\tau = $(tex(-1 / a))\$" : "grows: unstable"
            push!(rows, "| \$$(tex(a))\$ | $what |")
        else
            push!(rows, "| \$$(tex(complex(a, b))), \\; $(tex(complex(a, -b)))\$ | oscillates, " *
                        "\$\\omega_n = $(tex(abs(λ))),\\ \\zeta = $(tex(-a / abs(λ))),\\ \\omega_d = $(tex(b))\$ |")
        end
    end
    rows
end

"""
    latex_report(input, params=nothing; outputs=[])
    latex_report(sys; outputs=[])

The report as Markdown with typeset math, for Pluto (or Jupyter, VS Code):
branches and nodes as tables, the branch equations and the state equations
as math, the modes, and any outputs.

    julia> latex_report(smd, Dict(:m => 2, :b => 1//2, :k => 8))    # in a Pluto cell
"""
function latex_report(input, params=nothing; outputs=Symbol[])
    g = netlist(input)
    nt = normal_tree(g)
    prepend!(nt.messages, input_checks(g))
    nt.errors && return Markdown.parse(latex_branch_part(g, nt, rowell_partition(g, nt), params) *
                                       "\n**State equations:** not formed; fix the errors above first.\n")
    sys = with_logger(NullLogger()) do
        state_space(g, params)
    end
    latex_report(sys; outputs=outputs)
end

function latex_report(sys::System; outputs=Symbol[])
    io = IOBuffer()
    print(io, latex_branch_part(sys.netlist, sys.nt, sys.part, sys.params))
    println(io, "**Branch equations** (in primary variables)\n")
    println(io, "```math\n\\begin{aligned}\n",
            join([equation_tex(eq, sys.part) for eq in sys.eqs], " \\\\\n"), "\n\\end{aligned}\n```\n")
    println(io, "**State equations**, order $(length(sys.x))\n")
    println(io, "```math\n", state_tex(sys), "\n```\n")
    rows = mode_rows(sys)
    println(io, "**Modes** (eigenvalues of \$A\$)\n")
    if rows === nothing
        println(io, "Symbolic \$A\$: substitute values (`subst`) to see the modes.\n")
    else
        println(io, "| eigenvalue | meaning |\n|:---|:---|")
        foreach(r -> println(io, r), rows)
        println(io)
    end
    if !isempty(outputs)
        println(io, "**Outputs**\n")
        println(io, "```math\n", outputs_tex(sys, outputs), "\n```\n")
    end
    Markdown.parse(String(take!(io)))
end

function latex_branch_part(g, nt, part, params)
    io = IOBuffer()
    println(io, "*LinGraph $(LINGRAPH_VERSION)*\n")
    println(io, "**Branches as entered**\n")
    println(io, "| branch | from | to | element | label | value | tree/link | role | primary |")
    println(io, "|---:|---:|---:|:---|:---|:---|:---|:---|:---|")
    for b in g.branches
        val = b.kind == :source ? "input" : (v = value_text(b, params); v == "?" ? "?" : "\$$(texval(b, params))\$")
        println(io, "| $(b.id) | $(b.from) | $(b.to) | $(b.elem) | \$$(texlabel(labelname(b.label)))\$ | $val | ",
                is_tree_branch(b, nt) ? "tree" : "link", " | $(role_text(b, nt, part)) | ",
                "\$$(texvar(primary_variable(b, nt)))\$ |")
    end
    println(io, "\n**Nodes** (+n: branch n leaves, −n: it enters)\n")
    refs = reference_nodes(g.branches)
    println(io, "| node | branches | |\n|---:|:---|:---|")
    for n in nodes(g)
        bs = join([b.from == n ? "+$(b.id)" : "−$(b.id)" for b in g.branches if n in (b.from, b.to)], " ")
        println(io, "| $n | $bs | ", n in refs ? "reference" : "", " |")
    end
    println(io, "\n**Checks**\n")
    println(io, "| result | check |\n|:---|:---|")
    foreach(((r, what),) -> println(io, "| ", r == "ok" ? "ok" : "**$r**", " | $what |"), checklist(nt.messages))
    println(io)
    foreach(m -> println(io, "- ", m), nt.messages)
    br(bs) = isempty(bs) ? "none" : join(["$(b.elem) \$$(texlabel(labelname(b.label)))\$" for b in bs], ", ")
    println(io, "\n**Normal tree:** ", br(nt.tree), ".  **Links:** ", br(nt.links), ".\n")
    String(take!(io))
end

texval(b, params) = tex(value(b, params))
