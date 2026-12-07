# Excess states and invariants.   julia test/excess_tests.jl
# (In its own module, so several test files can run in one Julia session.)
module ExcessTests
using LinGraph, Logging, Test
nfail = 0
function chk(name, ok, detail="")
    ok || (global nfail += 1)
    println(rpad(name, 58), ok ? "ok" : "FAIL $detail")
end
# the notes state_space logs, captured
function notes(input, p)
    log = Test.TestLogger()
    with_logger(log) do
        state_space(input, p)
    end
    msgs = [replace(string(r.message), "\n" => " ") for r in log.logs]   # notes are wrapped for display
    [m for m in msgs if occursin("Note:", m)]
end
has(ns, s) = any(n -> occursin(s, n), ns)

ns = notes([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k1),(1,0,:spring,:k2)], Dict(:m=>1,:b=>1,:k1=>2,:k2=>3))
chk("Rowell 5.9 left (parallel springs): excess note", has(ns, "excess state: F_k1/k1 - F_k2/k2 never changes"))
chk("  ... says combine to k1 + k2", has(ns, "stiffness k1 + k2"))
ns = notes([(1,0,:voltage,:Vs),(1,2,:resistor,:R1),(2,3,:capacitor,:C1),(3,0,:capacitor,:C2),(2,0,:resistor,:R2)], Dict(:R1=>1,:C1=>2,:C2=>3,:R2=>4))
chk("Rowell 5.9 right (series capacitors): excess note", has(ns, "C1 v_C1 - C2 v_C2 never changes") && has(ns, "in series"))
ns = notes([(0,1,:current,:Is),(1,0,:inductor,:L1),(1,0,:inductor,:L2),(1,0,:resistor,:R)], Dict(:L1=>2,:L2=>3,:R=>5))
chk("parallel inductors: excess note", has(ns, "L1 i_L1 - L2 i_L2 never changes"))
ns = notes([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:spring,:k1),(1,0,:spring,:k2),(1,0,:spring,:k3)], Dict(:m=>1,:k1=>2,:k2=>3,:k3=>4))
chk("three parallel springs: one note, two invariants", length(ns) == 1 && has(ns, "k1 + k2 + k3") && has(ns, "2 states"))
ns = notes([(1,0,:mass,:m1),(2,0,:mass,:m2),(1,2,:spring,:k)], Dict(:m1=>1,:m2=>3,:k=>5))
chk("floating masses: momentum invariant, not 'excess'", has(ns, "invariant: m1 v_m1 + m2 v_m2") && !has(ns, "excess"))
ns = notes([(1,0,:voltage,:Vs),(1,2,:resistor,:R),(2,0,:capacitor,:C1),(2,0,:capacitor,:C2)], Dict(:R=>2,:C1=>3,:C2=>5))
chk("parallel capacitors: dependent note only", length(ns) == 1 && has(ns, "dependent"))
ns = notes([(1,0,:voltage,:Vs),(1,2,:inductor,:L1),(2,3,:inductor,:L2),(3,0,:resistor,:R)], Dict(:L1=>2,:L2=>3,:R=>10))
chk("series inductors: dependent note only", length(ns) == 1 && has(ns, "dependent"))

# the numeric check agrees with the slide's form, k₂F₁ - k₁F₂
s = redirect_stderr(devnull) do
    state_space([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k1),(1,0,:spring,:k2)], Dict(:m=>1,:b=>1,:k1=>2,:k2=>3))
end
ws = invariants(s; io=devnull)
chk("invariants(sys): k2 F_k1 - k1 F_k2  (w = [0, 3, -2])", ws == [[0, 3, -2]])
xs = response(s, [0.2, 0.5, -0.4], Constant(1.0), 0:0.1:10)
chk("  ... and it stays at its starting value", all(x -> abs(3x[2] - 2x[3] - (1.5 + 0.8)) < 1e-9, xs))

# augment: a state that repeats a spring is noted; one that does not, is not
function augment_notes(input, p)
    io = IOBuffer()
    with_logger(SimpleLogger(io)) do
        augment(state_space(input, p), :x => integral(:v_m))
    end
    [l for l in split(String(take!(io)), "\n") if occursin("Note:", l)]
end
chk("augment with a spring present: repeat noted",
    has(augment_notes([(0,1,:force,:Fs),(1,0,:mass,:m),(1,0,:spring,:k)], Dict(:m=>2,:k=>8)), "repeats"))
chk("augment on a free mass: nothing to note",
    isempty(augment_notes([(0,1,:force,:F),(1,0,:mass,:m)], Dict(:m=>4))))

# silence on the notebook systems (none has an excess state)
notebooks = [
 [(0,1,:flow,:Qs),(1,0,:capacitance,:C1),(1,2,:resistance,:R1),(2,0,:capacitance,:C2),(2,0,:resistance,:R2)],
 [(0,1,:force,:Fs),(1,0,:mass,:m),(1,0,:spring,:k)],
 [(0,1,:force,:Fs),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k)],
 [(1,0,:voltage,:Vs),(1,2,:resistor,:R),(2,3,:capacitor,:C),(3,0,:inductor,:L)],
 [(0,1,:flow,:Qin),(1,0,:capacitance,:Cf),(1,0,:resistance,:Rf)],
 [(0,1,:current,:Is),(1,0,:capacitor,:C),(1,2,:inductor,:L),(2,0,:resistor,:R)],
 [(1,0,:pressure,:Pin),(1,2,:resistance,:R1),(2,3,:inertance,:I),(3,0,:capacitance,:C),(3,0,:resistance,:R2)],
 [(0,1,:force,:Fw),(1,0,:mass,:m1),(1,0,:spring,:k1),(1,0,:damper,:b1),(2,0,:mass,:m2),(2,1,:spring,:k2),(2,1,:damper,:b2)],
 [(0,1,:heatflow,:Qs),(1,0,:tcapacitance,:C),(1,2,:tresistance,:R),(2,0,:temperature,:Ta)],
 [(0,1,:heatflow,:Qs1),(1,0,:tcapacitance,:C1),(0,2,:heatflow,:Qs2),(2,0,:tcapacitance,:C2),
  (1,2,:tresistance,:R12),(1,3,:tresistance,:R1a),(2,3,:tresistance,:R2a),(3,0,:temperature,:Ta)],
 [(0,3,:force,:Fs),(1,0,:mass,:m1),(1,0,:damper,:b1),(1,0,:spring,:k1),(2,0,:mass,:m2),(2,1,:damper,:b2),
  (2,1,:spring,:k2),(3,0,:mass,:m3),(3,2,:damper,:b3),(3,2,:spring,:k3)],
]
for (i, nb) in enumerate(notebooks)
    p = Dict(b[4] => 1 + 0.1i + 0.01j for (j, b) in enumerate(nb))
    chk("notebook system $i: no notes", isempty(notes(nb, p)))
end
println(nfail == 0 ? "\nall excess checks passed" : "\n$nfail check(s) FAILED")
end # module ExcessTests
nothing    # so include(...) in the REPL prints nothing more
