# LinGraphLatexifyExt -- typeset symbolic entries in latex_report
#
# Loaded by itself when Latexify and Symbolics are loaded with LinGraph:
#
#   using LinGraph, Symbolics, Latexify
#   @variables Fs m b k
#   latex_report([(0, 1, :force, Fs), (1, 0, :mass, m), (1, 0, :damper, b), (1, 0, :spring, k)])
#
# Numbers need nothing extra: latex_report typesets them itself.  This
# extension only makes symbolic entries look like math (-b/m as a fraction).

module LinGraphLatexifyExt

using Latexify, Symbolics
import LinGraph

function LinGraph.tex(x::Num)
    s = string(latexify(x; env=:raw))
    replace(s, r"^\$|\$$" => "")
end

end # module
