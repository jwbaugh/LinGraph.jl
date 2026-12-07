# Compare with lingraph.jl v0.3 on the notebook netlists (needs Symbolics, DataStructures, Combinatorics).
# lingraph-v0.3-nodraw.jl is v0.3 with the GraphViz/Plots lines removed.
# (In its own module, so several test files can run in one Julia session.)
module CompareV03
using Symbolics, LinearAlgebra, Random
module Old; include(joinpath(@__DIR__, "lingraph-v0.3-nodraw.jl")); end
using LinGraph

@variables Qs R1 C1 R2 C2 Fs k m b R C L Vs Qin Cf Rf Pin I Ta Fw k₁ b₁ m₁ k₂ b₂ m₂ m₃ b₃ k₃ Is
@variables Qs1 Qs2 R12 R1a R2a
cases = [
 "4.4"  => [(0,1,:flow,Qs),(1,0,:capacitance,C1),(1,2,:resistance,R1),(2,0,:capacitance,C2),(2,0,:resistance,R2)],
 "5.2"  => [(0,1,:force,Fs),(1,0,:mass,m),(1,0,:spring,k)],
 "5.3"  => [(0,1,:force,Fs),(1,0,:mass,m),(1,0,:damper,b),(1,0,:spring,k)],
 "5.5"  => [(1,0,:voltage,Vs),(1,2,:resistor,R),(2,3,:capacitor,C),(3,0,:inductor,L)],
 "9.2"  => [(0,1,:flow,Qin),(1,0,:capacitance,Cf),(1,0,:resistance,Rf)],
 "9.10" => [(0,1,:current,Is),(1,0,:capacitor,C),(1,2,:inductor,L),(2,0,:resistor,R)],
 "10.11"=> [(1,0,:pressure,Pin),(1,2,:resistance,R1),(2,3,:inertance,I),(3,0,:capacitance,C),(3,0,:resistance,R2)],
 "14.23"=> [(0,1,:force,Fw),(1,0,:mass,m₁),(1,0,:spring,k₁),(1,0,:damper,b₁),(2,0,:mass,m₂),(2,1,:spring,k₂),(2,1,:damper,b₂)],
 "desilva 5.8" => [(0,1,:heatflow,Qs),(1,0,:tcapacitance,C),(1,2,:tresistance,R),(2,0,:temperature,Ta)],
 "hvac 1" => [(0,1,:heatflow,Qs),(1,0,:tcapacitance,C),(1,2,:tresistance,R),(2,0,:temperature,Ta)],
 "hvac 2" => [(0,1,:heatflow,Qs1),(1,0,:tcapacitance,C1),(0,2,:heatflow,Qs2),(2,0,:tcapacitance,C2),
              (1,2,:tresistance,R12),(1,3,:tresistance,R1a),(2,3,:tresistance,R2a),(3,0,:temperature,Ta)],
 "shear bldg" => [(0,3,:force,Fs),(1,0,:mass,m₁),(1,0,:damper,b₁),(1,0,:spring,k₁),(2,0,:mass,m₂),(2,1,:damper,b₂),
              (2,1,:spring,k₂),(3,0,:mass,m₃),(3,2,:damper,b₃),(3,2,:spring,k₃)],
]
Random.seed!(3)
allvars = [Qs,R1,C1,R2,C2,Fs,k,m,b,R,C,L,Vs,Qin,Cf,Rf,Pin,I,Ta,Fw,k₁,b₁,m₁,k₂,b₂,m₂,m₃,b₃,k₃,Is,Qs1,Qs2,R12,R1a,R2a]
p = Dict(v => 0.5 + 2rand() for v in allvars)
for (name, input) in cases
    o = redirect_stdout(devnull) do
        Old.assemble_state(Old.get_branches(Old.get_devices(input)); refnode=0)
    end
    n = redirect_stderr(devnull) do; state_space(input); end
    same_x = Symbol.(string.(o.x)) == n.x
    same_u = string.(o.u) == string.(n.u)
    dA = maximum(abs.(subst(o.A, p) - subst(n.A, p)))
    dB = maximum(abs.(subst(o.B, p) - subst(n.B, p)))
    println(rpad(name, 13), " x same: ", same_x, "  u same: ", same_u, "  max|ΔA| = ", dA, "  max|ΔB| = ", dB)
end
println()
n = state_space(cases[3][2]); display(n)
end # module CompareV03
