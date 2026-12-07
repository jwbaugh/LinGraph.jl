# Integral outputs and singular-A particular solutions.   julia test/integral_tests.jl
# (In its own module, so several test files can run in one Julia session.)
module IntegralTests
using LinGraph, LinearAlgebra
nfail = 0
function chk(name, ok, detail="")
    ok || (global nfail += 1)
    println(rpad(name, 58), ok ? "ok" : "FAIL $detail")
end
close(a, b; tol=1e-8) = maximum(abs.(a .- b)) < tol
q(inp, p) = redirect_stderr(devnull) do; state_space(inp, p); end

# 1. spring-mass-damper + x_m = ∫ v_m: matrices, and x_m - F_k/k stays constant
smd = [(0,1,:force,:Fs),(1,0,:mass,:m),(1,0,:damper,:b),(1,0,:spring,:k)]
s = augment(q(smd, Dict(:m=>2, :b=>1//2, :k=>8)), :x_m => integral(:v_m))
chk("smd: states", s.x == [:v_m, :F_k, :x_m])
chk("smd: A_new = [A 0; c 0]", s.A == Rational{Int}[-1//4 -1//2 0; 8 0 0; 1 0 0])
chk("smd: B_new", s.B == Rational{Int}[1//2; 0; 0;;])
ts = 0:0.01:10
xs = response(s, [0.3, 0.0, 0.0], Constant(1.0), ts)       # x_m(0) = F_k(0)/k = 0
chk("smd: x_m = F_k/k all along (invariant)", close([x[3] for x in xs], [x[2]/8 for x in xs]; tol=1e-9))
xs = response(s, [0.3, 0.8, 0.5], Constant(1.0), ts)       # pre-stressed spring
chk("smd: x_m - F_k/k constant (= 0.5 - 0.1)", close([x[3] - x[2]/8 for x in xs], fill(0.4, length(ts)); tol=1e-9))
o = outputs(s, [:x_m, :F_k])
chk("smd: x_m is an output", o.C[1, :] == [0, 0, 1])

# 2. free mass (no spring, no damper): v = F t / m, x = F t² / 2m  (needs t²)
s = augment(q([(0,1,:force,:F),(1,0,:mass,:m)], Dict(:m=>4.0)), :x => integral(:v_m))
ts = 0:0.25:3
xs = response(s, [0.0, 0.0], Constant(2.0), ts)
chk("free mass: v = F t/m", close([x[1] for x in xs], 2.0 .* ts ./ 4))
chk("free mass: x = F t²/2m", close([x[2] for x in xs], 2.0 .* ts.^2 ./ 8))
xs = response(s, [1.0, 0.5], Ramp(3.0), ts)               # u = 3t: v = 1 + 3t²/2m, x = .5 + t + t³/2m
chk("free mass, ramp: x = x0 + v0 t + r t³/6m", close([x[2] for x in xs], 0.5 .+ ts .+ 3 .* ts.^3 ./ 24))

# 3. mass-damper: velocity settles, displacement ramps
m, b, F = 2.0, 0.5, 1.0
s = augment(q([(0,1,:force,:F),(1,0,:mass,:m),(1,0,:damper,:b)], Dict(:m=>m, :b=>b)), :x => integral(:v_m))
ts = 0:0.5:20
xs = response(s, [0.0, 0.0], Constant(F), ts)
τ = m / b
chk("mass-damper: v = F/b (1 - e^{-t/τ})", close([x[1] for x in xs], F/b .* (1 .- exp.(-ts ./ τ))))
chk("mass-damper: x = F/b (t - τ(1 - e^{-t/τ}))", close([x[2] for x in xs], F/b .* (ts .- τ .* (1 .- exp.(-ts ./ τ)))))

# 4. harmonic input with a singular A (free mass): v = (F/mω)(1 - cos ωt), x = (F/mω)(t - sin(ωt)/ω)
s = augment(q([(0,1,:force,:F),(1,0,:mass,:m)], Dict(:m=>1.0)), :x => integral(:v_m))
ω = 2.0; ts = 0:0.1:5
xs = response(s, [0.0, 0.0], Harmonic(1.0, ω), ts)
chk("free mass, sin force: x = (t - sin ωt/ω)/ω", close([x[2] for x in xs], (ts .- sin.(ω .* ts) ./ ω) ./ ω))

# 5. Rowell's moving-coil meter: angle = ∫ Ω_J; steady angle = Km Vs / ((Rs+Ra) K) ... checked by ODE residual
Km = 3
meter = [(1,5,:voltage,:Vs),(1,2,:resistor,:Rs),(2,3,:resistor,:Ra),(3,4,:inductor,:La),
         ((4,5),(6,7),:transformer,:n),(6,7,:rspring,:K),(6,7,:rmass,:J)]
s = augment(q(meter, Dict(:Rs=>1,:Ra=>2,:La=>5,:n=>1//Km,:K=>11,:J=>13)), :angle => integral(:Ω_J))
chk("meter: angle added as 4th state", s.x == [:i_La, :T_K, :Ω_J, :angle])
A, B = Float64.(s.A), Float64.(s.B)
ts = 0:0.001:2
xs = response(s, zeros(4), Constant(1.0), ts)
r = maximum(maximum(abs.((xs[k+1] - xs[k-1]) / 0.002 - (A * xs[k] + B * [1.0]))) for k in 2:length(ts)-1)
chk("meter: response satisfies ẋ = Ax + Bu (central difference)", r < 1e-4, "residual $r")
chk("meter: angle = T_K/K all along (spring present)", close([x[4] for x in xs], [x[2] / 11 for x in xs]; tol=1e-9))

# 6. relative displacement: tuned mass damper, x2 - x1 = ∫(v_m₂ - v_m₁) = -F_k₂/k₂
tmd = [(0,1,:force,:Fw),(1,0,:mass,:m1),(1,0,:spring,:k1),(1,0,:damper,:b1),
       (2,0,:mass,:m2),(2,1,:spring,:k2),(2,1,:damper,:b2)]
s = q(tmd, Dict(:m1=>1.0,:k1=>4.0,:b1=>0.1,:m2=>0.2,:k2=>0.8,:b2=>0.05))
s2 = augment(s, :rel => integral(:v_m2 => 1, :v_m1 => -1))
xs = response(s2, zeros(5), Harmonic(1.0, 1.7), 0:0.05:20)
kF = findfirst(==(:F_k2), s2.x)
chk("TMD: x2 - x1 = F_k2/k2 (spring k2 runs from node 2 to 1)", close([x[5] for x in xs], [x[kF] / 0.8 for x in xs]; tol=1e-9))

println(nfail == 0 ? "\nall integral checks passed" : "\n$nfail check(s) FAILED")
end # module IntegralTests
nothing    # so include(...) in the REPL prints nothing more
