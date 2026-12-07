# All the tests:   ] test LinGraph    (or, in this folder: julia --project test/runtests.jl)
#
# Each file is its own module with its own `nfail` count, so any one of them
# can also be run alone, e.g.   julia --project test/report_tests.jl
#
# compare_v03.jl (agreement with the old lingraph.jl notebooks) is not run
# here: it needs DataStructures and Combinatorics, which v0.3 used.

files = ["core_tests.jl"     => :CoreTests,   "integral_tests.jl" => :IntegralTests,
         "excess_tests.jl"   => :ExcessTests, "report_tests.jl"   => :ReportTests,
         "dot_tests.jl"      => :DotTests,    "latex_tests.jl"    => :LatexTests]

failed = String[]
for (f, name) in files
    println("\n==== ", f, " ====")
    include(joinpath(@__DIR__, f))
    m = getfield(@__MODULE__, name)
    m.nfail == 0 || push!(failed, "$f ($(m.nfail))")
end

println()
isempty(failed) || error("checks FAILED in: ", join(failed, ", "))
println("all test files passed")
