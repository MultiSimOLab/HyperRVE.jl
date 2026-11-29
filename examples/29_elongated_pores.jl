# Elongated pores: cells stretched along the foaming direction (z), with uniform walls; alone
# and combined with a size and porosity gradient (lengths in mm).
using HyperRVE

law = truncated_lognormal(3.0; cv = 0.25, min = 1.8, max = 5.0)
f = laguerre_foam(Cell((10.0, 10.0, 16.0)); diameter = law, porosity = 0.9, elongation = (1, 1, 1.6), rng = 1)
st = pore_statistics(f)
println(f, "; measured elongation z/x ", round(st.elongation[3] / st.elongation[1]; digits = 2), ", wall ", round(f.wall; digits = 3))
res = generate(RVE(f.cell, Phase(:pores, pores(f); void = true); matrix = :aluminium); h = 1.0, retries = 3,
               output = joinpath(@__DIR__, "elongated_foam.msh"))
println("aluminium ", round(volume_fraction(res, :aluminium); digits = 4))

# graded and elongated, with windows
cell = Cell((12.0, 12.0, 24.0); periodic = (true, true, false))
g = laguerre_foam(cell; diameter = graded(2.5, 4.5), porosity = graded(0.86, 0.92), elongation = (1, 1, 1.5), rng = 1)
a = open_pores(g; open_fraction = graded(0.15, 0.45), rng = 2)
res = generate(RVE(g.cell, foam_phases(a); matrix = :aluminium); h = 1.0, retries = 3,
               output = joinpath(@__DIR__, "elongated_graded_foam.msh"))
println("air ", round(volume_fraction(res, :air); digits = 4), ", aluminium ", round(volume_fraction(res, :aluminium); digits = 4))
