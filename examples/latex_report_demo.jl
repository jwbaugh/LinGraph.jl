### A Pluto.jl notebook ###
# v0.20.4

using Markdown
using InteractiveUtils

# ╔═╡ f9394aed-d4fe-5707-8cbb-3e0161ba3674
md"""
# LinGraph reports in Pluto

Enter a linear graph with numbers, then read what the program understood: the branches, the nodes, the checks, the branch equations, and the state equations.  `latex_report` typesets the math (no TeX needed: Pluto uses MathJax).
"""

# ╔═╡ 5cab96bf-8e78-5a16-959d-f559c40713a0
begin
	# This notebook uses the LinGraph folder it sits in.  In the course, the
	# first cell is instead:  Pkg.activate("ce337"; shared=true)
	import Pkg
	Pkg.activate(joinpath(@__DIR__, ".."))
	using LinGraph
end

# ╔═╡ 7da21e81-1fe5-5921-8851-c7eae594f6e8
md"""
## The spring-mass-damper

A force source ``F_s`` drives a mass ``m``, with a damper ``b`` and a spring ``k`` to ground (notebook lg-rowell-5.3).
"""

# ╔═╡ 91b2935e-5002-5bac-9740-c0b9537c42e3
smd = [(0, 1, :force,  :Fs),
       (1, 0, :mass,   :m),
       (1, 0, :damper, :b),
       (1, 0, :spring, :k)]

# ╔═╡ 4814dc6c-da6f-545a-bb80-23d1cd0bfed8
p = Dict(:m => 2, :b => 1//2, :k => 8)

# ╔═╡ 96820b5c-b2c9-5058-accd-0c24957f735c
latex_report(smd, p; outputs=[:F_b])

# ╔═╡ 31480447-9fc6-5c66-bb2e-91c62ea30e9a
md"""
## The same model with a typo

The spring goes to node 2 instead of 0.  Read the **Nodes** table and the **Checks**: what changed, and what happened to the order?
"""

# ╔═╡ db7893ee-be7e-511d-ab9d-b0e8dc7aa3bc
latex_report([(0, 1, :force, :Fs), (1, 0, :mass, :m), (1, 0, :damper, :b), (1, 2, :spring, :k)], p)

# ╔═╡ bd2538cb-9805-54d9-9576-f669f6a6d760
md"""
## The text report

The same content as fixed-format text (as in the REPL, or saved to a file).
"""

# ╔═╡ ab4df356-479c-5542-b949-2e6a3fb90352
Text(sprint(io -> report(smd, p; io=io)))

# ╔═╡ Cell order:
# ╠═f9394aed-d4fe-5707-8cbb-3e0161ba3674
# ╠═5cab96bf-8e78-5a16-959d-f559c40713a0
# ╠═7da21e81-1fe5-5921-8851-c7eae594f6e8
# ╠═91b2935e-5002-5bac-9740-c0b9537c42e3
# ╠═4814dc6c-da6f-545a-bb80-23d1cd0bfed8
# ╠═96820b5c-b2c9-5058-accd-0c24957f735c
# ╠═31480447-9fc6-5c66-bb2e-91c62ea30e9a
# ╠═db7893ee-be7e-511d-ab9d-b0e8dc7aa3bc
# ╠═bd2538cb-9805-54d9-9576-f669f6a6d760
# ╠═ab4df356-479c-5542-b949-2e6a3fb90352
