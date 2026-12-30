# CE 337 setup: run once, in Julia, with this one line:
#
#   import Downloads; include(Downloads.download("https://raw.githubusercontent.com/jwbaugh/LinGraph.jl/main/setup/ce337.jl"))
#
# It is safe to run again: if something went wrong, run the same line.
#
# What it does, in six steps:
#   1. checks the Julia version and the free disk space
#   2. makes your course folder, ce337, in your home folder
#   3. sets up the course environment, ce337: LinGraph and the packages the
#      course uses (Plots, PlutoUI, GraphViz, Symbolics, Latexify)
#   4. installs Pluto, for notebooks
#   5. finishes compiling (most of it happens during steps 3 and 4)
#   6. checks that it all works, and opens your course folder
#
# The setup guide explains each step and what to do if one fails.

module CE337Setup

import Pkg

const COURSE_JULIA = v"1.13"          # the course's Julia version (major.minor)
const LINGRAPH_URL = "https://github.com/jwbaugh/LinGraph.jl"
const PACKAGES     = ["Plots", "PlutoUI", "GraphViz", "Symbolics", "Latexify"]
const ENVIRONMENT  = "ce337"          # the shared environment's name
const FOLDER       = joinpath(homedir(), "ce337")
const NEED_GB      = 5      # free space to ask for (the setup uses about 2.5 GB)
const STOP_GB      = 3      # below this, stop before downloading anything

heading(n, text) = printstyled("\n[$n/6] ", text, "\n"; bold=true)
say(text) = println("      ", text)

"Print what went wrong and where to look in the guide; return false."
function failed(n, err, guide_section)
    printstyled("\nStep $n did not finish.\n"; bold=true, color=:red)
    println("      ", sprint(showerror, err))
    println("      See \"", guide_section, "\" in the setup guide.")
    println("      You can run the setup line again at any time.")
    false
end

function check_julia()
    heading(1, "Julia version and disk space")
    v = VERSION
    say("You have Julia $(v.major).$(v.minor).$(v.patch).")
    if (v.major, v.minor) != (COURSE_JULIA.major, COURSE_JULIA.minor)
        say("The course uses Julia $(COURSE_JULIA.major).$(COURSE_JULIA.minor).")
        say("Quit Julia, and in Terminal (Mac) or PowerShell (Windows) type:")
        say("    juliaup add $(COURSE_JULIA.major).$(COURSE_JULIA.minor)")
        say("    juliaup default $(COURSE_JULIA.major).$(COURSE_JULIA.minor)")
        say("Then start Julia again and run the setup line again.")
        return false
    end
    free = diskstat(homedir()).available / 2^30
    say("Free disk space: $(round(free; digits=1)) GB.")
    if free < STOP_GB
        say("The setup needs about $NEED_GB GB free. Free some space (see")
        say("\"Before you start\" in the setup guide), then run the setup line again.")
        return false
    elseif free < NEED_GB
        say("That is tight: the setup needs about $NEED_GB GB. It will try, but")
        say("if a later step fails, free some space and run the setup line again.")
    end
    if !all(isascii, homedir())
        say("Note: your home folder's name has letters outside plain ASCII:")
        say("    $(homedir())")
        say("Most of the time that is fine. If a later step fails, see")
        say("\"Home folder problems\" under Troubleshooting in the setup guide.")
    end
    say("ok")
    true
end

function make_folder()
    heading(2, "Course folder")
    mkpath(FOLDER)
    say("Your course folder is")
    say("    $FOLDER")
    say("Keep your notebooks there.")
    true
end

function course_environment()
    heading(3, "Course environment \"$ENVIRONMENT\" (LinGraph and course packages)")
    say("This downloads and compiles packages: the longest step, often 10 to")
    say("15 minutes. Lots of messages scroll by; that is normal.")
    Pkg.activate(ENVIRONMENT; shared=true)
    Pkg.add(url=LINGRAPH_URL)
    Pkg.add(PACKAGES)
    true
end

function install_pluto()
    heading(4, "Pluto (notebooks), a few minutes")
    Pkg.activate()                      # Julia's default environment
    Pkg.add("Pluto")
    Pkg.activate(ENVIRONMENT; shared=true)
    true
end

function compile()
    heading(5, "Finishing compiling")
    Pkg.precompile()
    true
end

function check_all()
    heading(6, "Checking")
    @eval Main using LinGraph, GraphViz, Plots, PlutoUI
    # Packages loaded just now are newer than this function (Julia's "world
    # age" rule), so the checks run through invokelatest.
    Base.invokelatest(run_checks)
end

function run_checks()
    L, P = Main.LinGraph, Main.Plots
    say("LinGraph $(L.LINGRAPH_VERSION)")

    # a spring-mass-damper with numbers: its state equations
    smd = [(0, 1, :force, :Fs), (1, 0, :mass, :m),
           (1, 0, :damper, :b), (1, 0, :spring, :k)]
    sys = L.state_space(smd, Dict(:m => 2, :b => 1//2, :k => 8))
    say("a spring-mass-damper: states $(join(sys.x, ", ")),  A = $(L.fmt(sys.A))")

    # drawing and plotting, written to a scratch folder
    scratch = mktempdir()
    L.save_graph(smd, joinpath(scratch, "graph.svg"))
    say("drawing: ok")
    P.savefig(P.plot(0:0.1:1, x -> x^2), joinpath(scratch, "plot.png"))
    say("plotting: ok")
    true
end

function open_folder()
    try
        if Sys.iswindows()
            run(ignorestatus(`explorer $FOLDER`))
        elseif Sys.isapple()
            run(`open $FOLDER`)
        end
    catch
        # not essential: the folder's path was printed in step 2
    end
end

function main()
    steps = [(check_julia,        "Step 1: Install Julia"),
             (make_folder,        "Troubleshooting"),
             (course_environment, "Troubleshooting"),
             (install_pluto,      "Troubleshooting"),
             (compile,            "Troubleshooting"),
             (check_all,          "Troubleshooting")]
    for (n, (step, section)) in enumerate(steps)
        ok = try
            step()
        catch err
            failed(n, err, section)
        end
        ok || return nothing
    end
    open_folder()
    printstyled("\nAll set.\n"; bold=true, color=:green)
    say("Your course folder ($FOLDER) should now be open in a window.")
    say("To start Pluto, now or any time, type in Julia:")
    say("    using Pluto; Pluto.run()")
    nothing
end

end # module CE337Setup

CE337Setup.main()
