# LinGraphGraphVizExt -- draw linear graphs
#
# Loaded by itself when GraphViz is loaded with LinGraph:
#
#   using LinGraph, GraphViz
#   to_dot(input)                                  # the graph, inline in Pluto / VS Code
#   to_dot(sys)                                    # with the normal tree in heavy lines
#   to_dot(sys; rows=[[2, 3], [1], [0]])           # node rows, top to bottom
#   save_graph(sys, "graph.pdf"; open=true)        # .svg, .pdf or .png; open in a viewer
#
# GraphViz brings its own copy of the Graphviz programs, so nothing else
# needs installing.

module LinGraphGraphVizExt

using GraphViz
import LinGraph

LinGraph.to_dot(g; kw...) = GraphViz.load(IOBuffer(LinGraph.dot_source(g; kw...)))

function LinGraph.save_graph(g, path; open=false, kw...)
    fmt = lowercase(lstrip(splitext(path)[2], '.'))
    fmt in ("svg", "pdf", "png") || error("save_graph: use a .svg, .pdf or .png file name")
    dot = GraphViz.Graphviz_jll.dot()
    run(pipeline(`$dot -T$fmt -o $path`; stdin=IOBuffer(LinGraph.dot_source(g; kw...))))
    open && open_file(path)
    path
end

function open_file(path)
    cmd = Sys.isapple() ? `open $path` : Sys.iswindows() ? `cmd /c start "" $path` : `xdg-open $path`
    run(cmd; wait=false)
end

end # module
