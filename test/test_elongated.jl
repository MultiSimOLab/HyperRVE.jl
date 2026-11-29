using HyperRVE, Test, Random

@testset "elongated pores" begin
    law = truncated_lognormal(3.0; cv=0.25, min=1.8, max=5.0)
    cell = Cell((10.0, 10.0, 16.0))
    f = laguerre_foam(cell; diameter=law, porosity=0.9, elongation=(1, 1, 1.6), rng=1)
    @test all(f.elongation .≈ (1, 1, 1.6) ./ 1.6^(1 / 3))
    @test f.tessellation.cell === cell || f.tessellation.cell.size == cell.size
    st = pore_statistics(f)
    @test st.porosity ≈ 0.9 rtol = 1e-6                    # the volumes are kept by the map
    @test st.elongation[3] / st.elongation[1] ≈ 1.6 rtol = 0.05
    @test st.extents[3] > 1.4 * st.extents[2]
    # the same foam without elongation: same diameters, round pores
    f0 = laguerre_foam(cell; diameter=law, porosity=0.9, rng=1)
    s0 = pore_statistics(f0)
    @test s0.elongation[3] / s0.elongation[1] ≈ 1 atol = 0.1
    @test all(==(1.0), f0.elongation)
    # uniform walls: across every face between two pores, the gap between the two pores (along
    # the face normal) is the wall, whatever the orientation of the face (stretching after
    # making the walls would give 0.09–0.14 here)
    t = f.tessellation
    L = t.cell.size
    gaps = Float64[]
    for (i, j, k, pts, A) in HyperRVE._pore_faces(t)
        Pi, Pj = HyperRVE._shrunk(t, i, f.wall / 2), HyperRVE._shrunk(t, j, f.wall / 2)
        (Pi === nothing || Pj === nothing) && continue
        n = HyperRVE._incircle(pts)[3]
        xi = t.seeds[i] .* L
        xj = t.seeds[j] .* L .+ k .* L
        HyperRVE._dot(n, xj .- xi) < 0 && (n = .-n)
        hi = maximum(v -> HyperRVE._dot(n, v), HyperRVE._vertices(Pi))
        lo = minimum(v -> HyperRVE._dot(n, v .+ k .* L), HyperRVE._vertices(Pj))
        push!(gaps, lo - hi)
    end
    @test minimum(gaps) >= f.wall - 1e-8
    @test count(g -> abs(g - f.wall) < 1e-8, gaps) / length(gaps) > 0.9
    # the map: the same tessellation (fractional) as the foam built in the reference cell
    ê = (1, 1, 1.6) ./ 1.6^(1 / 3)
    fr = laguerre_foam(Cell(cell.size ./ ê); diameter=law, porosity=0.9, rng=1)
    @test t.vertices == fr.tessellation.vertices && t.loops == fr.tessellation.loops
    @test laguerre_foam(cell; diameter=law, porosity=0.9, elongation=(1, 1, 1), rng=1).tessellation.vertices ==
          f0.tessellation.vertices
    @test occursin("elongation", sprint(show, f)) && !occursin("elongation", sprint(show, f0))
    # periodic mesh, solid = 1 - porosity
    res = generate(RVE(cell, Phase(:pores, pores(f); void=true); matrix=:walls); h=1.2, retries=3)
    @test all(x -> x.ok, res.periodicity)
    @test volume_fraction(res, :walls) ≈ 0.1 rtol = 1e-4
    # with windows
    a = open_pores(f; open_fraction=0.3, rng=2)
    @test a.report.windows > 0
    @test perforate(f; diameter=1.2, axis=3).report.crossed_pores > 0
    # with a gradient (along z), graded porosity and local walls
    cz = Cell((12.0, 12.0, 24.0); periodic=(true, true, false))
    fg = laguerre_foam(cz; diameter=graded(2.5, 4.5), porosity=graded(0.86, 0.92), elongation=(1, 1, 1.5), rng=1)
    sg = pore_statistics(fg; bins=4)
    @test fg.gradient_axis == 3 && all(b -> abs(b.porosity - b.porosity_law) < 5e-3, sg.bins)
    @test sg.elongation[3] / sg.elongation[1] > 1.3
    # across the gradient
    fx = laguerre_foam(cz; diameter=graded(2.5, 4.5), porosity=0.9, elongation=(1.5, 1, 1), rng=1)
    @test pore_statistics(fx).elongation[1] > pore_statistics(fx).elongation[3]
    # 2D
    f2 = laguerre_foam(Cell((30.0, 30.0)); diameter=3.0, porosity=0.85, elongation=(1, 2), rng=1)
    s2 = pore_statistics(f2)
    @test s2.porosity ≈ 0.85 rtol = 1e-6
    @test s2.elongation[2] / s2.elongation[1] ≈ 2 rtol = 0.1
    # origin and units do not matter
    k = 1e-3
    ck = Cell(k .* cell.size; origin=(1.0, 2.0, 3.0))
    fk = laguerre_foam(ck; diameter=k * 3.0, porosity=0.9, elongation=(1, 1, 1.6), rng=1)
    f1 = laguerre_foam(cell; diameter=3.0, porosity=0.9, elongation=(1, 1, 1.6), rng=1)
    @test fk.wall ≈ k * f1.wall rtol = 1e-6
    @test collect(pore_statistics(fk).extents) ≈ k .* collect(pore_statistics(f1).extents) rtol = 1e-6
    # errors
    @test_throws r"give neither wall nor rounding" laguerre_foam(cell; diameter=law, porosity=0.9, wall=0.1, elongation=(1, 1, 1.5))
    @test_throws r"polyhedral" laguerre_foam(cell; diameter=law, porosity=0.9, rounding=0.5, elongation=(1, 1, 1.5))
    @test_throws r"elongation must be" laguerre_foam(cell; diameter=law, porosity=0.9, elongation=(1, 1))
    @test_throws r"elongation must be" laguerre_foam(cell; diameter=law, porosity=0.9, elongation=(1, 0, 1))
    @test_throws r"elongation must be" laguerre_foam(cell; diameter=law, porosity=0.9, elongation=(true, true, true))
    @test_throws r"need the cell" laguerre_foam(; n=20, diameter=3.0, porosity=0.9, elongation=(1, 1, 2))
    @test_throws r"stretched by the elongation, does not fit" laguerre_foam(cell; diameter=3.0, porosity=0.9, elongation=(1, 1, 30))
    # strongly stretched pores reach their own periodic image: a warning
    @test_logs (:warn, r"own periodic image.*elongation") match_mode = :any laguerre_foam(Cell((10.0, 10.0, 10.0)); diameter=3.0, porosity=0.9, elongation=(1, 1, 4), rng=1)
end
