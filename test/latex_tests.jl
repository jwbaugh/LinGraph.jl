# The Markdown/LaTeX report.   julia test/latex_tests.jl
# (Standard library only; the symbolic checks run if Symbolics and Latexify are installed.)
module LatexTests
using LinGraph, Logging
import LinGraph: texlabel, texvar, tex, Markdown
nfail = 0
function chk(name, ok)
    ok || (global nfail += 1)
    println(rpad(name, 58), ok ? "ok" : "FAIL")
end
q(f) = with_logger(f, NullLogger())
formulas(md) = [c.formula for c in md.content if c isa Markdown.LaTeX]

chk("names: Fs, k1, m₂, Ω, m", (texlabel("Fs"), texlabel("k1"), texlabel("m₂"), texlabel("Ω"), texlabel("m")) ==
                                ("F_{s}", "k_{1}", "m_{2}", "\\Omega", "m"))
chk("variables: F_k1, v_m, Ω_J, i_La", (texvar(:F_k1), texvar(:v_m), texvar(:Ω_J), texvar(:i_La)) ==
                                       ("F_{k_{1}}", "v_{m}", "\\Omega_{J}", "i_{L_{a}}"))
chk("numbers: 1//2, -1//4, 8//1, 0.25, 1e-5", (tex(1//2), tex(-1//4), tex(8//1), tex(0.25), tex(1e-5)) ==
                                         ("\\tfrac{1}{2}", "-\\tfrac{1}{4}", "8", "0.25", "1 \\times 10^{-5}"))

smd = [(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 0, :spring, :k)]
md = q(() -> latex_report(smd, Dict(:m => 2, :b => 1//2, :k => 8); outputs=[:F_b]))
f = formulas(md)
chk("returns Markdown", md isa Markdown.MD)
chk("branch equations, aligned", occursin("\\dot{v}_{m} &= - \\tfrac{1}{2} F_{k} - \\tfrac{1}{2} F_{b} + \\tfrac{1}{2} F_{s}", f[1]))
chk("state equation as one matrix equation",
    occursin("\\begin{bmatrix} -\\tfrac{1}{4} & -\\tfrac{1}{2} \\\\ 8 & 0 \\end{bmatrix}", f[2]) &&
    startswith(f[2], "\\begin{bmatrix} \\dot{v}_{m} \\\\ \\dot{F}_{k} \\end{bmatrix} ="))
chk("output equation", occursin("\\begin{bmatrix} F_{b} \\end{bmatrix} = \\begin{bmatrix} \\tfrac{1}{2} & 0 \\end{bmatrix}", f[3]))
t = Markdown.plain(md)
chk("branch and node tables", occursin(r"\| branch \| +from \| +to \|", t) && occursin(r"\| +node \|", t))
chk("modes: ωn = 2, ζ = 0.0625", occursin("\\omega_n = 2", t) && occursin("\\zeta = 0.0625", t))
md = q(() -> latex_report([(1,0,:voltage,:V1),(1,0,:voltage,:V2),(1,0,:resistor,:R)], Dict(:R=>2)))
chk("tree error: checks shown, no equations", occursin("Error: across-variable source V2", Markdown.plain(md)) &&
                                           isempty(formulas(md)))
md = q(() -> latex_report([(1,0,:voltage,:Vs),(1,2,:capacitor,:C1),(2,0,:capacitor,:C2)], Dict(:C1=>2,:C2=>3)))
chk("dependent store: E term with u̇", occursin("\\dot{V}_{s}", formulas(md)[2]) && occursin("\\tfrac{3}{5}", formulas(md)[2]))
md = q(() -> latex_report([(0,1,:force,:Fs),(1,0,:mass,:m),(1,2,:spring,:k)], Dict(:m=>2,:k=>8)))
chk("typo: the check appears", occursin("node 2 has only one branch", Markdown.plain(md)))

if Base.find_package("Symbolics") !== nothing && Base.find_package("Latexify") !== nothing
    @eval using Symbolics, Latexify
    @eval @variables Fs m b k
    md = q(() -> Base.invokelatest(latex_report, [(0,1,:force,Fs),(1,0,:mass,m),(1,0,:damper,b),(1,0,:spring,k)]))
    f = formulas(md)
    chk("symbolic: -b/m typeset as a fraction", occursin("\\frac{ - b}{m}", f[2]))
    chk("symbolic: modes left for later", occursin("substitute values", Markdown.plain(md)))
else
    println("(Symbolics or Latexify not installed: symbolic checks skipped)")
end
println(nfail == 0 ? "\nall latex checks passed" : "\n$nfail check(s) FAILED")
end # module LatexTests
nothing    # so include(...) in the REPL prints nothing more
