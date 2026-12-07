# reports.jl -- the text report on a few small models
#
#   julia --project examples/reports.jl      (in the LinGraph folder)
#
# Each report has the same sections in the same order:
#   BRANCHES AS ENTERED, NODES, CHECKS, NORMAL TREE, BRANCH EQUATIONS,
#   STATE EQUATIONS, MODES (and OUTPUTS, if asked for).
# Read it top to bottom: is this the graph I meant?  What did the checks
# find?  Where did each row of A come from?

using LinGraph

banner(s) = println("\n", "="^79, "\n ", s, "\n", "="^79)

banner("1. The spring-mass-damper (notebook lg-rowell-5.3), with one output")
smd = [(0, 1, :force,  :Fs),
       (1, 0, :mass,   :m),
       (1, 0, :damper, :b),
       (1, 0, :spring, :k)]
report(smd, Dict(:m => 2, :b => 1//2, :k => 8); outputs=[:F_b])

banner("2. The same model with a typo: the spring goes to node 2, not 0")
typo = [(0, 1, :force,  :Fs),
        (1, 0, :mass,   :m),
        (1, 0, :damper, :b),
        (1, 2, :spring, :k)]
report(typo, Dict(:m => 2, :b => 1//2, :k => 8))

banner("3. A mistake the tree catches: two voltage sources side by side")
report([(1, 0, :voltage, :V1), (1, 0, :voltage, :V2), (1, 0, :resistor, :R)], Dict(:R => 2))

banner("4. An excess state: Rowell's Fig. 5.9, two springs side by side")
report([(0, 1, :force, :F), (1, 0, :mass, :m), (1, 0, :damper, :b),
        (1, 0, :spring, :k1), (1, 0, :spring, :k2)], Dict(:m => 1, :b => 1, :k1 => 2, :k2 => 3))

# To save a report to a file:
#   open("model-report.txt", "w") do io
#       report(smd, Dict(:m => 2, :b => 1//2, :k => 8); io=io)
#   end

nothing    # so that include(...) does not also print the last System
