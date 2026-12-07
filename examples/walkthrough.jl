# walkthrough.jl -- every step of LinGraph on one small example
#
#   julia --project examples/walkthrough.jl      (in the LinGraph folder)
#
# The example is the spring-mass-damper of notebook lg-rowell-5.3:
# a force source Fs drives a mass m, with a damper b and a spring k to ground.
# Each step is one function call; state_space(...) does them all at once.

using LinGraph

step(title) = println("\n--- ", title)
names(v) = join(string.(v), ", ")              # [:v_m, :F_k] -> "v_m, F_k"
smd = [(0, 1, :force,  :Fs),
       (1, 0, :mass,   :m),
       (1, 0, :damper, :b),
       (1, 0, :spring, :k)]
p = Dict(:m => 2, :b => 1//2, :k => 8)          # integers and rationals stay exact

step("1. the input list becomes branches, each with its two variables")
g = netlist(smd)
for b in g.branches
    println("  branch $(b.id): $(b.from) → $(b.to)  $(b.elem) $(b.label)   across $(b.across), through $(b.through)")
end

step("2. normal tree: in Rowell's order, keep a branch unless it closes a loop")
println("  order offered: ", names(b.elem for b in tree_order(g)))
nt = normal_tree(g)
println("  tree:  ", names(b.elem for b in nt.tree))
println("  links: ", names(b.elem for b in nt.links))
println("  notes: ", isempty(nt.messages) ? "none" : nt.messages)

step("3. topology: Ti gives tree through-variables from link ones; Tv the reverse")
topo = rowell_topology(g, nt)
println("  reference node(s): ", topo.refs)
println("  Ti = ", fmt(topo.Ti), "   (rows: tree $(fmt(topo.tree_ids)), columns: links $(fmt(topo.link_ids)))")
println("  Tv = ", fmt(topo.Tv))

step("4. primary variables (tree: across, links: through), split four ways")
part = rowell_partition(g, nt)
println("  x (states) = [", names(part.x), "]   d (dependent) = [", names(part.d), "]")
println("  p (others) = [", names(part.p), "]   u (inputs) = [", names(part.u), "]")

step("5. one equation per branch: the element's own law, plus the topology")
for b in g.branches
    kind, factor, of = elemental(b, g, nt, p)
    println("  $(rpad(b.elem, 7)) elemental: $(rpad(kind, 10)) factor $(fmt(factor))")
end
eqs = [branch_equation(b, g, nt, topo, part, p, Rational{Int}) for b in g.branches]
for eq in eqs
    println("  ", equation_string(eq, part))
end

step("6. stack them:  ẋ = P x + Q p + S u,   p = H x + J p + L u")
m = rowell_matrices(eqs, part, Rational{Int})
println("  P = ", fmt(m.P), "   Q = ", fmt(m.Q), "   S = ", fmt(m.S))
println("  H = ", fmt(m.H), "   J = ", fmt(m.J), "   L = ", fmt(m.L))

step("7. eliminate p:  A = P + Q (I - J)⁻¹ H,   B = S + Q (I - J)⁻¹ L")
e = eliminate_p(m)
println("  A = ", fmt(e.A0), "   B = ", fmt(e.B0))

step("8. no dependent stores here, so eliminate_d leaves A and B alone (E = 0)")
d = eliminate_d(e)
println("  A = ", fmt(d.A), "   B = ", fmt(d.B), "   E = ", fmt(d.E))

step("all of the above in one call")
sys = state_space(smd, p)
display(sys)
x, u, A, B = sys                                 # as in lingraph.jl v0.3

step("outputs: any branch variable, y = C x + D u + F u̇")
o = outputs(sys, [:F_b, :F_m, :v_k])
println("  C = ", fmt(o.C), "   D = ", fmt(o.D))

step("response to a unit step force: x(t) = e^{At}(x0 - x_p) + x_p")
ts = 0:0.5:3
xs = response(sys, [0.0, 0.0], Constant(1.0), ts)
for (t, xt) in zip(ts, xs)
    println("  t = $(rpad(t, 4))  v_m = $(round(xt[1], digits=4))   F_k = $(round(xt[2], digits=4))")
end
println("  particular solution x_p = ", fmt(particular(sys, Constant(1.0))(0.0)), "  (the spring takes the whole force)")

step("a dependent store: two capacitors in series across a source")
series_C = [(1, 0, :voltage, :Vs), (1, 2, :capacitor, :C1), (2, 0, :capacitor, :C2)]
s2 = state_space(series_C, Dict(:C1 => 2, :C2 => 3))
print(replace(sprint(show_equations, s2), r"^"m => "  "))   # indented
println("  A = ", fmt(s2.A), "  B = ", fmt(s2.B), "  E = ", fmt(s2.E), "   (C2/(C1+C2) = 3/5)")

step("displacement: add x_m = ∫ v_m as a state (augment)")
sys3 = augment(sys, :x_m => integral(:v_m))
println("  x = [", names(sys3.x), "]    A = ", fmt(sys3.A))
xs3 = response(sys3, [0.0, 0.0, 0.0], Constant(1.0), 0:1.0:3)
for (t, xt) in zip(0:1.0:3, xs3)
    println("  t = $(t)   x_m = $(round(xt[3], digits=4))   F_k/k = $(round(xt[2] / 8, digits=4))")
end
println("  (with the spring present, x_m and F_k/k agree:")
println("   the new state repeats what the spring knows)")

step("a free mass: no spring, so A is singular; x_p is a polynomial in t")
free = augment(state_space([(0, 1, :force, :F), (1, 0, :mass, :m)], Dict(:m => 4)), :x => integral(:v_m))
println("  A = ", fmt(free.A), "   x_p(2) = ", fmt(particular(free, Constant(2.0))(2.0)), "   (v = Ft/m, x = Ft²/2m)")

step("an excess state: Rowell's Fig. 5.9, two springs side by side")
two_springs = [(0, 1, :force, :F), (1, 0, :mass, :m), (1, 0, :damper, :b),
               (1, 0, :spring, :k1), (1, 0, :spring, :k2)]
s4 = state_space(two_springs, Dict(:m => 1, :b => 1, :k1 => 2, :k2 => 3))   # the note prints here
println("  states: [", names(s4.x), "]   (three, though the springs act as one)")
print("  with the values, invariants(sys) gives:")
invariants(s4)
println("  i.e. k2 F_k1 - k1 F_k2 never changes: the springs' pre-stress (Lecture 7)")
