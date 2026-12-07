# ---------------------------------------------------------------------------
# lingraph.jl v0.3 names, so existing notebooks keep working:
#
#   branches = get_branches(get_devices(input))
#   x, u, A, B = assemble_state(branches; refnode=0)
#
# (Symbolic labels from @variables need `using Symbolics` for simplify/subst.)
# ---------------------------------------------------------------------------

get_devices(input) = netlist(input)
get_branches(g::Netlist) = g

function assemble_state(g::Netlist; refnode=0, verbose=false)
    sys = state_space(g)
    verbose && show(stdout, MIME("text/plain"), sys)
    sys
end
