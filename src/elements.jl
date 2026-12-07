# ---------------------------------------------------------------------------
# Element library
#
# One-port entry:  name => (domain, kind, etype, pform)
#
#   kind   :passive or :source
#   etype  :A (across store), :T (through store), :D (dissipator)
#          for sources, :A = across source, :T = through source
#   pform  how the label maps to the element constant
#
# Every passive element has one constant, c (stores) or r (dissipators):
#
#   A store:   through = c * d(across)/dt      c = C, m, J, C_f, C_t
#   T store:   across  = c * d(through)/dt     c = L, I_f, 1/k
#   D:         across  = r * through           r = R, R_f, R_t, 1/b
#
#   pform :id   ->  c or r = label
#   pform :inv  ->  c or r = 1/label           (spring, damper)
#
# Two-ports (Rowell's SYREP conventions), label = n or k:
#
#   transformer:  v2 = n v1,   f1 = -n f2
#   gyrator:      v1 = -k f2,  v2 = k f1
# ---------------------------------------------------------------------------

const PREFIX = Dict(
    :elec  => (:v, :i),
    :mech  => (:v, :F),
    :rot   => (:Ω, :T),
    :fluid => (:P, :Q),
    :therm => (:T, :Q),
)

const ONEPORT = Dict(
    :capacitor    => (:elec,  :passive, :A, :id),
    :inductor     => (:elec,  :passive, :T, :id),
    :resistor     => (:elec,  :passive, :D, :id),
    :voltage      => (:elec,  :source,  :A, :id),
    :current      => (:elec,  :source,  :T, :id),

    :mass         => (:mech,  :passive, :A, :id),
    :spring       => (:mech,  :passive, :T, :inv),
    :damper       => (:mech,  :passive, :D, :inv),
    :velocity     => (:mech,  :source,  :A, :id),
    :force        => (:mech,  :source,  :T, :id),

    :rmass        => (:rot,   :passive, :A, :id),
    :rspring      => (:rot,   :passive, :T, :inv),
    :rdamper      => (:rot,   :passive, :D, :inv),
    :rvelocity    => (:rot,   :source,  :A, :id),
    :rforce       => (:rot,   :source,  :T, :id),

    :capacitance  => (:fluid, :passive, :A, :id),
    :inertance    => (:fluid, :passive, :T, :id),
    :resistance   => (:fluid, :passive, :D, :id),
    :pressure     => (:fluid, :source,  :A, :id),
    :flow         => (:fluid, :source,  :T, :id),

    :tcapacitance => (:therm, :passive, :A, :id),
    :tresistance  => (:therm, :passive, :D, :id),
    :temperature  => (:therm, :source,  :A, :id),
    :heatflow     => (:therm, :source,  :T, :id),
)

const TWOPORT = Dict(
    :transformer => :TF,
    :gyrator     => :GY,
)

"""
    element_table()

Print the element library: names, domains, types and how the label is used.
"""
function element_table(io::IO=stdout)
    println(io, rpad("element", 14), rpad("domain", 8), rpad("kind", 9), rpad("type", 6), "constant")
    for (name, (dom, kind, et, pf)) in sort(collect(ONEPORT); by=x -> (x[2][1], x[2][2], x[2][3]))
        c = kind == :source ? "input" : (pf == :id ? "label" : "1/label")
        println(io, rpad(string(name), 14), rpad(string(dom), 8), rpad(string(kind), 9),
                rpad(string(et), 6), c)
    end
    println(io, rpad("transformer", 14), rpad("", 8), rpad("two-port", 9), rpad("TF", 6), "v2 = n v1, f1 = -n f2")
    println(io, rpad("gyrator", 14), rpad("", 8), rpad("two-port", 9), rpad("GY", 6), "v1 = -k f2, v2 = k f1")
end
