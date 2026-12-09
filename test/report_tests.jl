# The text report.   julia test/report_tests.jl
# (In its own module, so several test files can run in one Julia session.)
module ReportTests
using LinGraph
nfail = 0
function chk(name, ok)
    ok || (global nfail += 1)
    println(rpad(name, 58), ok ? "ok" : "FAIL")
end
text(f) = (io = IOBuffer(); r = f(io); (String(take!(io)), r))
sections = ["LINEAR GRAPH MODEL REPORT", "BRANCHES AS ENTERED", "NODES", "CHECKS", "NORMAL TREE",
            "BRANCH EQUATIONS", "STATE EQUATIONS", "MODES"]

smd = [(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 0, :spring, :k)]
t, sys = text(io -> report(smd, Dict(:m => 2, :b => 1//2, :k => 8); outputs=[:F_b], io=io))
chk("spring-mass-damper: all sections, in order", issorted([findfirst(s, t).start for s in sections]))
chk("  returns the System", sys isa LinGraph.System && sys.A == [-1//4 -1//2; 8 0])
chk("  plain numbers (1/2, not 1//2)", occursin("1/2", t) && !occursin("//", t))
chk("  damper value shown as entered (b = 1/2)", occursin(r"damper\s+b\s+1/2", t))
chk("  branch equation for the mass", occursin("d/dt v_m = -1/2 F_k - 1/2 F_b + 1/2 Fs", t))
chk("  A row for v_m", occursin(r"d/dt v_m\s+\|\s+-1/4\s+-1/2\s+\|\s+1/2", t))
chk("  mode: -0.125 ± 1.996i, ωn = 2, ζ = 0.0625", occursin(r"-0.125 ± 1.996i\s+2\s+0.0625\s+oscillates", t))
chk("  outputs section: F_b = 1/2 v_m", occursin("OUTPUTS", t) && occursin(r"F_b\s+\|\s+1/2\s+0", t))
chk("  no outputs section unless asked", !occursin("OUTPUTS", first(text(io -> report(smd, Dict(:m => 2, :b => 1, :k => 8); io=io)))))

t, _ = text(io -> report([(0,1,:force,:Fs),(1,0,:mass,:m),(1,2,:spring,:k)], Dict(:m=>2,:k=>8); io=io))
chk("typo (spring to node 2): dangling-node check", occursin("node 2 has only one branch (spring k)", t))
t, r = text(io -> report([(1,0,:voltage,:V1),(1,0,:voltage,:V2),(1,0,:resistor,:R)], Dict(:R=>2); io=io))
chk("tree error: reported, no state equations, returns nothing",
    occursin("Error: across-variable source V2", t) && occursin("not formed", t) && r === nothing)
t, _ = text(io -> report([(1,0,:voltage,:Vs),(1,2,:capacitor,:C1),(2,0,:capacitor,:C2)], Dict(:C1=>2,:C2=>3); outputs=[:i_Vs], io=io))
chk("dependent store: E column and F column", occursin("ẋ = A x + B u + E u̇", t) && occursin("y = C x + D u + F u̇", t))
t, _ = text(io -> report([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k1),(1,0,:spring,:k2)],
                         Dict(:m=>1,:b=>1,:k1=>2,:k2=>3); io=io))
chk("excess state: note under CHECKS, zero mode", occursin("excess state", t) && occursin(r"\n\s+0\s+constant:", t))
motor = [(1,5,:voltage,:Vs),(1,2,:resistor,:Rs),(2,3,:resistor,:Ra),(3,4,:inductor,:La),
         ((4,5),(6,7),:transformer,:n),(6,7,:rspring,:K),(6,7,:rmass,:J)]
t, _ = text(io -> report(motor, Dict(:Rs=>1,:Ra=>2,:La=>5,:n=>1//3,:K=>11,:J=>13); io=io))
chk("motor: two references, transformer named by domain", occursin("pieces: 2", t) && occursin("v_n1 = 3 Ω_J", t))
chk("  no 'no node 0' check when there is a two-port", !occursin("no node 0", t))
s = redirect_stderr(devnull) do
    augment(state_space([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:damper,:b)], Dict(:m=>2.0,:b=>0.5)), :x => integral(:v_m))
end
t, _ = text(io -> report(s; outputs=[:x], io=io))
chk("augmented system: state x, time constant 4, zero mode", occursin("states x = [v_m, x]", t) && occursin("τ = 4", t))
# CHECKS always lists every check with a result, never just "none"
t, _ = text(io -> report(smd, Dict(:m => 2, :b => 1//2, :k => 8); io=io))
chk("checks: all nine listed, all ok, for a clean model",
    count(r"\n   ok  ", t) == 9 && !occursin("none\n", t))
t, _ = text(io -> report([(0,1,:force,:Fs),(1,0,:mass,:m),(1,0,:damper,:b),(1,2,:spring,:k)], Dict(:m=>2,:b=>1,:k=>8); io=io))
chk("checks: typo marks nodes and stores as notes",
    occursin(r"note +every node has two or more branches", t) && occursin(r"note +every energy store is independent", t))
# every message the program can produce belongs to one of the checks
models = [
  [(0,1,:force,:Fs),(1,0,:mass,:m),(1,2,:spring,:k)],                                    # dangling node
  [(0,1,:force,:F),(1,1,:spring,:k),(1,0,:mass,:m)],                                     # self-loop
  [(0,1,:force,:F),(1,0,:mass,:m),(1,0,:spring,:m)],                                     # repeated label
  [(0,1,:force,:F),(1,0,:mass,:m),(1,0,:spring,:k),(3,0,:mass,:m3),(1,3,:spring,:k3)],   # gap at node 2
  [(1,2,:voltage,:V),(1,2,:resistor,:R),(2,1,:capacitor,:C)],                            # no node 0
  [(1,0,:voltage,:V1),(1,0,:voltage,:V2),(1,0,:resistor,:R)],                            # across sources in a loop
  [(0,1,:current,:I1),(1,2,:current,:I2),(2,0,:resistor,:R)],                           # node 1 has only current sources
  [(1,0,:voltage,:V1),((1,0),(2,0),:transformer,:n),(2,0,:voltage,:V2)],                  # transformer between two sources
  [(1,0,:voltage,:V),((1,0),(2,0),:gyrator,:k)],                                          # node 2 reached only by a gyrator
  [(1,0,:voltage,:Vs),(1,2,:capacitor,:C1),(2,0,:capacitor,:C2)],                        # dependent store
  [(0,1,:force,:F),(1,0,:mass,:m),(1,0,:spring,:k1),(1,0,:spring,:k2)],                  # excess state
  [(1,0,:mass,:m1),(2,0,:mass,:m2),(1,2,:spring,:k)],                                    # invariant
  [(1,0,:voltage,:Vs),(1,0,:capacitor,:C),((1,0),(2,0),:transformer,:n),(2,0,:capacitor,:C2)],  # transformer swap
]
import LinGraph: checklist, input_checks, normal_tree, netlist, CHECKS
unmatched = String[]; marks = Set{String}()
for inp in models
    g = netlist(inp); nt = normal_tree(g)
    msgs = vcat(input_checks(g), nt.messages)
    if !nt.errors
        sys = redirect_stderr(devnull) do; state_space(inp, Dict(b[4] => 2 for b in inp if b[4] isa Symbol)); end
        msgs = sys.nt.messages
    end
    for m in msgs
        k = findfirst(c -> any(w -> occursin(w, m), c[2]), CHECKS)
        k === nothing ? push!(unmatched, m) : push!(marks, CHECKS[k][1])
    end
end
chk("every message belongs to a check", isempty(unmatched))
isempty(unmatched) || foreach(m -> println("   unmatched: ", m), unmatched)
chk("the test models exercise all nine checks", length(marks) == 9)
length(marks) == 9 || println("   not exercised: ", setdiff(first.(CHECKS), marks))

# every line within 79 columns, for small and larger models
wide = [
 ([(0,1,:force,:Fs),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k)], [:F_b]),
 ([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k1),(1,0,:spring,:k2)], Symbol[]),
 ([(1,0,:voltage,:Vs),(1,2,:capacitor,:C1),(2,0,:capacitor,:C2)], [:i_Vs]),
 (motor, [:Ω_J]),
 ([(0,1,:force,:Fw),(1,0,:mass,:m₁),(1,0,:spring,:k₁),(1,0,:damper,:b₁),(2,0,:mass,:m₂),(2,1,:spring,:k₂),(2,1,:damper,:b₂)], [:v_m₂]),
 ([(0,1,:heatflow,:Qs1),(1,0,:tcapacitance,:C1),(0,2,:heatflow,:Qs2),(2,0,:tcapacitance,:C2),(1,2,:tresistance,:R12),
   (1,3,:tresistance,:R1a),(2,3,:tresistance,:R2a),(3,0,:temperature,:Ta)], Symbol[]),
 ([(0,3,:force,:Fs),(1,0,:mass,:m1),(1,0,:damper,:b1),(1,0,:spring,:k1),(2,0,:mass,:m2),(2,1,:damper,:b2),(2,1,:spring,:k2),
   (3,0,:mass,:m3),(3,2,:damper,:b3),(3,2,:spring,:k3)], [:v_m3]),
]
widest = 0
for (inp, o) in wide
    t, _ = text(io -> report(inp, Dict(b[4] => 2 for b in inp if b[4] isa Symbol); outputs=o, io=io))
    global widest = max(widest, maximum(textwidth, split(t, '\n')))
end
chk("every report line within 79 columns (widest: $widest)", widest <= 79)
t = sprint(show, MIME("text/plain"), redirect_stderr(devnull) do; state_space(smd, Dict(:m => 2, :b => 1//2, :k => 8)); end)
chk("System display: plain numbers, report's state table", occursin(r"d/dt v_m\s+\|\s+-1/4\s+-1/2", t) && !occursin("//", t))

# the walkthrough, run as a student would, log notes included
root = normpath(joinpath(@__DIR__, ".."))
io = IOBuffer()
run(pipeline(`$(Base.julia_cmd()) --color=no --project=$root $(joinpath(root, "examples", "walkthrough.jl"))`, stdout=io, stderr=io))
wt = replace(String(take!(io)), r"\e\[[0-9;]*m" => "")   # no color codes: they are not columns
wtw = maximum(textwidth, split(wt, '\n'))
chk("walkthrough lines within 79 columns (widest: $wtw)", wtw <= 79)
wtw <= 79 || println("  widest line: ", repr(argmax(textwidth, split(wt, '\n'))))
chk("walkthrough: plain numbers (no //, no Rational{...})", !occursin("//", wt) && !occursin("Rational{", wt))

println(nfail == 0 ? "\nall report checks passed" : "\n$nfail check(s) FAILED")
end # module ReportTests
nothing    # so include(...) in the REPL prints nothing more
