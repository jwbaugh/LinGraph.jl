# Drawing: dot text (standard library only), and saving files if GraphViz is installed.
#   julia test/dot_tests.jl
# (In its own module, so several test files can run in one Julia session.)
module DotTests
using LinGraph, Logging
nfail = 0
function chk(name, ok)
    ok || (global nfail += 1)
    println(rpad(name, 58), ok ? "ok" : "FAIL")
end
quiet(f) = with_logger(f, NullLogger())

tmd = [(0,1,:force,:Fw),(1,0,:mass,:m1),(1,0,:spring,:k1),(1,0,:damper,:b1),
       (2,0,:mass,:m2),(2,1,:spring,:k2),(2,1,:damper,:b2)]
d = dot_source(tmd)
chk("default: 0 at the bottom, others in one row on top (v0.3)",
    occursin("{ rank = min; 0 };", d) && occursin("{ rank = max; 1 -> 2 [style=invis] };", d))
chk("default: edges pull nodes (no constraint=false)", !occursin("constraint=false", d))
chk("one edge per branch, labeled", count("->", d) - 1 == 7 && occursin("2 -> 1 [label=\"  k2 \"]", d))
sys = quiet(() -> state_space(tmd, Dict(:m1=>1,:k1=>4,:b1=>1,:m2=>1,:k2=>1,:b2=>1)))
chk("a System draws its tree heavy", occursin("1 -> 0 [label=\"  m1 \", penwidth=2.5]", dot_source(sys)))
d = dot_source(tmd; rows=[[2], [1], [0]])
chk("rows: one level per row", occursin("{ rank = same; 2 };", d) && occursin("{ rank = same; 0 };", d))
chk("rows: stacked top to bottom (invisible edges up)", occursin("1 -> 2 [style=invis];", d) && occursin("0 -> 1 [style=invis];", d))
chk("rows: edges no longer pull nodes", occursin("constraint=false", d))
d = dot_source([(0,1,:force,:F),(1,0,:mass,:m1),(2,0,:mass,:m2),(1,2,:spring,:k)]; rows=[[1, 2], [0]])
chk("rows: order within a row kept", occursin("{ rank = same; 1 -> 2 [style=invis] };", d))
d = quiet(() -> dot_source(tmd; rows=[[2], [1]]))
chk("rows that leave out node 0: 0 goes to the bottom", occursin("0 -> 1 [style=invis];", d))
chk("append: raw text used in place of the rows", occursin("{ rank = max; 2 }", dot_source(tmd; append="  { rank = max; 2 }\n")))
p = write_dot(tempname() * ".dot", tmd)
chk("write_dot writes the text", read(p, String) == dot_source(tmd))

if Base.find_package("GraphViz") !== nothing
    @eval using GraphViz
    for ext in ("svg", "pdf", "png")
        f = Base.invokelatest(save_graph, sys, tempname() * ".$ext"; rows=[[2], [1], [0]])
        chk("save_graph writes a .$ext file", isfile(f) && filesize(f) > 500)
    end
    chk("to_dot gives a drawable graph", showable(MIME("image/svg+xml"), Base.invokelatest(to_dot, sys)))
else
    println("(GraphViz not installed: save_graph and to_dot not tested)")
end
println(nfail == 0 ? "\nall drawing checks passed" : "\n$nfail check(s) FAILED")
end # module DotTests
nothing    # so include(...) in the REPL prints nothing more
