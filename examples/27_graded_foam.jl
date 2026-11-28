# Graded metal foam: the pore size grows along z (fine pores on the side of the incident sound,
# coarse at the back); the cell is free along z and periodic in x and y (lengths in mm).
using HyperRVE

cell   = Cell((10.0, 10.0, 20.0); periodic = (true, true, false))
fine   = truncated_lognormal(2.5; cv = 0.2, min = 1.5, max = 4.0)
coarse = truncated_lognormal(4.5; cv = 0.2, min = 2.5, max = 6.0)
f = laguerre_foam(cell; diameter = graded(fine, coarse), porosity = 0.9, rng = 1)   # uniform wall
println(f)
for b in pore_statistics(f; bins = 4).bins
    println("z ", b.range, ": ", b.n, " pores, mean diameter ", round(b.mean; digits = 2), " (law ",
            round(b.law.mean; digits = 2), "), porosity ", round(b.porosity; digits = 3))
end

# windows in 30 % of the walls; the air refined on its walls
a = open_pores(f; open_fraction = 0.3, rng = 2)
res = generate(RVE(f.cell, foam_phases(a; refine = 0.5); matrix = :aluminium); h = 1.0, retries = 3,
               output = joinpath(@__DIR__, "graded_foam.msh"))
println("air ", round(volume_fraction(res, :air); digits = 4), ", aluminium ", round(volume_fraction(res, :aluminium); digits = 4))
