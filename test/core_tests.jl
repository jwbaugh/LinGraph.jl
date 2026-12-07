# Core tests: standard library only.   julia --project test/core_tests.jl
# (In its own module, so several test files can run in one Julia session.)
module CoreTests
using LinGraph, LinearAlgebra
nfail = 0
function chk(name, got, want)
    ok = isapprox(Float64.(got), Float64.(want); atol=1e-12)
    ok || (global nfail += 1)
    println(rpad(name, 44), ok ? "ok" : "FAIL got=$got want=$want")
end

q(input, p) = redirect_stderr(devnull) do; state_space(input, p); end

# (a) parallel capacitors: one dependent, acts as C1+C2
s = q([(1,0,:voltage,:Vs),(1,2,:resistor,:R),(2,0,:capacitor,:C1),(2,0,:capacitor,:C2)], Dict(:R=>2,:C1=>3,:C2=>5))
chk("(a) parallel C: A = -1/(R(C1+C2))", s.A, [-1/16;;]); chk("(a) B", s.B, [1/16;;]); chk("(a) E", s.E, [0;;])
# (c) two masses on one node
s = q([(0,1,:force,:F),(1,0,:mass,:m1),(1,0,:mass,:m2),(1,0,:spring,:k)], Dict(:m1=>1,:m2=>3,:k=>8))
chk("(c) rigid masses: A", s.A, [0 -1/4; 8 0]); chk("(c) B", s.B, [1/4; 0;;])
# (d) inductors in series: one dependent (T in tree)
s = q([(1,0,:voltage,:Vs),(1,2,:inductor,:L1),(2,3,:inductor,:L2),(3,0,:resistor,:R)], Dict(:L1=>2,:L2=>3,:R=>10))
chk("(d) series L: A = -R/(L1+L2)", s.A, [-2;;]); chk("(d) B", s.B, [1/5;;])
# (e) series capacitors across a source: E ≠ 0
s = q([(1,0,:voltage,:Vs),(1,2,:capacitor,:C1),(2,0,:capacitor,:C2)], Dict(:C1=>2,:C2=>3))
chk("(e) series C across Vs: A", s.A, [0;;]); chk("(e) B", s.B, [0;;]); chk("(e) E = C2/(C1+C2)", s.E, [3/5;;])
# (b) capacitor straight across the source: source current has a u̇ term
s = q([(1,0,:voltage,:Vs),(1,0,:capacitor,:C),(1,2,:resistor,:R),(2,0,:capacitor,:C2)], Dict(:C=>4,:R=>2,:C2=>3))
chk("(b) A", s.A, [-1/6;;]); chk("(b) B", s.B, [1/6;;])
o = outputs(s, [:i_Vs, :i_C])
chk("(b) i_C = C dVs/dt: F row", o.F[2,:], [4]); chk("(b) i_Vs = -(i_C + i_R): F", o.F[1,:], [-4])
chk("(b) i_Vs: C row", o.C[1,:], [1/2]); chk("(b) i_Vs: D row", o.D[1,:], [-1/2])
# (f) transformer with C parallel to side 1 (lingraph v0.3 makes C dependent here)
s = q([(1,0,:voltage,:Vs),(1,2,:resistor,:R),(2,0,:capacitor,:C),((2,0),(3,0),:transformer,:n),(3,0,:damper,:b)],
      Dict(:R=>2,:C=>3,:n=>5,:b=>7))
println("(f) states ", s.x, "  tree ", [b.id for b in s.nt.tree])
chk("(f) A = -(1/RC + n²b/C)", s.A, [-(1/6 + 25*7/3);;]); chk("(f) B = 1/RC", s.B, [1/6;;])
# (g) Rowell's moving-coil meter / motor: two pieces, no node 0 on one side
Km = 3
s = q([(1,5,:voltage,:Vs),(1,2,:resistor,:Rs),(2,3,:resistor,:Ra),(3,4,:inductor,:La),
       ((4,5),(6,7),:transformer,:n),(6,7,:rspring,:K),(6,7,:rmass,:J)],
      Dict(:Rs=>1,:Ra=>2,:La=>5,:n=>1//Km,:K=>11,:J=>13))
println("(g) states ", s.x, " refs ", s.topo.refs)
want = [-3/5 -Km/5 0; Km/13 0 -1/13; 0 11 0]      # x = [i_La, Ω_J, T_K]
perm = [findfirst(==(v), s.x) for v in (:i_La, :Ω_J, :T_K)]
chk("(g) motor A", s.A[perm, perm], want); chk("(g) motor B", s.B[perm, :], [1/5; 0; 0;;])
# (h) gyrator: both sides links, mass sees R/k² damping
s = q([(1,0,:voltage,:Vs),(1,2,:resistor,:R),((2,0),(3,0),:gyrator,:k),(3,0,:mass,:m)], Dict(:R=>2,:k=>3,:m=>5))
println("(h) tree ", [b.id for b in s.nt.tree], " links ", [b.id for b in s.nt.links])
chk("(h) gyrator A = -R/(m k²)", s.A, [-2/45;;]); chk("(h) B = 1/(m k)", s.B, [1/15;;])
# excess state: parallel springs still accepted (3 states)
s = q([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k1),(1,0,:spring,:k2)], Dict(:m=>1,:b=>1,:k1=>2,:k2=>3))
println("excess springs: order ", length(s.x), " ", s.x)


# particular solutions and responses, checked by substitution
A = [-0.3 1.0 0.2; -2.0 -0.1 0.5; 0.4 -0.7 -0.6]; B = [1.0 0.0; 0.0 2.0; 0.5 -1.0]; E = [0.2 0.0; 0.0 0.1; -0.3 0.4]
resid(xp, inp) = maximum(maximum(abs.((xp(t+1e-6)-xp(t-1e-6))/2e-6 - (A*xp(t) + B*input_value(inp,t) + E*input_rate(inp,t)))) for t in 0:0.37:5)
for inp in (Constant([1.0, -2.0]), Ramp([0.5, 1.0]), Harmonic([1.0, 0.3], 2.2), Harmonic([1.0, 0.3], 2.2; phase=π/2),
            Constant([1.0, 0.0]) + Harmonic([0.0, 2.0], 0.9) + Ramp([0.1, 0.1]))
    println(rpad(string(typeof(inp).name.name), 14), " residual ", round(resid(particular(A, B, E, inp), inp), sigdigits=2))
end
# full response satisfies the ODE and the initial condition (spring-mass-damper)
sys = state_space([(0,1,:force,:Fs),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k)], Dict(:m=>1.0,:b=>0.4,:k=>9.0))
inp = Harmonic(2.0, 2.5); ts = 0:0.001:6
xs = response(sys, [0.5, 0.9], inp, ts)
An, Bn = float.(sys.A), float.(sys.B)
r = maximum(maximum(abs.((xs[k+1]-xs[k-1])/0.002 - (An*xs[k] + Bn*input_value(inp, ts[k])))) for k in 2:length(ts)-1)
println("response: x(0) = ", xs[1], ",  ODE residual (central difference) ", round(r, sigdigits=2))
ys = output_response(sys, [:F_b, :v_m], xs, inp, ts)
println("output F_b(0) = b v(0) = ", ys[1][1])
xp = particular_harmonic_cos(An, Bn, [2.0], 2.5)
println("compat particular_harmonic_cos residual ",
  maximum(maximum(abs.((xp(t+1e-6)-xp(t-1e-6))/2e-6 - (An*xp(t) + Bn*[2.0*cos(2.5t)]))) for t in 0:0.3:5))

println(nfail == 0 ? "\nall checks passed" : "\n$nfail check(s) FAILED")
end # module CoreTests
nothing    # so include(...) in the REPL prints nothing more
