# Graded porosity and windows: the pore size and the porosity grow along z, each pore with the
# wall that gives it its size, and more and wider windows towards the coarse end (lengths in mm).
using HyperRVE

cell   = Cell((10.0, 10.0, 20.0); periodic = (true, true, false))
fine   = truncated_lognormal(2.5; cv = 0.2, min = 1.5, max = 4.0)
coarse = truncated_lognormal(4.5; cv = 0.2, min = 2.5, max = 6.0)
f = laguerre_foam(cell; diameter = graded(fine, coarse), porosity = graded(0.85, 0.93), rng = 1)   # a wall per pore
st = pore_statistics(f; bins = 4)
println(f, "; walls ", round(st.wall_min; digits = 3), " to ", round(st.wall_max; digits = 3))
for b in st.bins
    println("z ", b.range, ": ", b.n, " pores, d ", round(b.mean; digits = 2), ", porosity ", round(b.porosity; digits = 3),
            " (law ", round(b.porosity_law; digits = 3), "), wall ", round(b.wall; digits = 3))
end

# 10 % of the walls open at the fine end, 50 % at the coarse end, with wider windows there
a = open_pores(f; open_fraction = graded(0.1, 0.5), window = graded(0.3, 0.5), rng = 2)
println(a.report.windows, " windows, open porosity ", round(a.report.open_porosity; digits = 3))
res = generate(RVE(f.cell, foam_phases(a); matrix = :aluminium); h = 1.0, retries = 3,
               output = joinpath(@__DIR__, "graded_porosity.msh"))
println("air ", round(volume_fraction(res, :air); digits = 4), ", aluminium ", round(volume_fraction(res, :aluminium); digits = 4))
