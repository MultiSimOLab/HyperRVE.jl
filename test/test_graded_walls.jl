using HyperRVE, Test, Random

@testset "graded walls and windows" begin
    fine = truncated_lognormal(2.5; cv=0.2, min=1.5, max=4.0)
    coarse = truncated_lognormal(5.0; cv=0.2, min=3.0, max=8.0)
    gl = graded(fine, coarse)
    cell = Cell((12.0, 12.0, 24.0); periodic=(true, true, false))
    # graded porosity: a wall per pore (by default), exact diameters and porosity along the axis
    f = laguerre_foam(cell; diameter=gl, porosity=graded(0.85, 0.93), rng=1)
    st = pore_statistics(f; bins=4)
    @test length(f.walls) == st.n && st.wall_min < f.wall < st.wall_max
    @test sort(st.diameters) ≈ sort(f.diameters) rtol = 1e-6
    @test st.porosity ≈ f.porosity rtol = 1e-8
    @test all(b -> abs(b.porosity - b.porosity_law) < 5e-3, st.bins)
    @test issorted([b.porosity for b in st.bins]) && all(b -> b.wall_min <= b.wall <= b.wall_max, st.bins)
    @test st.bins[1].law.cv ≈ 0.2
    # local walls with a uniform porosity: every slice at the porosity
    fl = laguerre_foam(cell; diameter=gl, porosity=0.9, walls=:local, rng=1)
    @test pore_statistics(fl).porosity ≈ 0.9 rtol = 1e-8
    @test all(b -> abs(b.porosity - 0.9) < 2e-3 && b.porosity_law === nothing, pore_statistics(fl; bins=4).bins)
    # local walls and rounding: up to the largest rounding every grain can take
    @test_throws r"largest rounding is about" laguerre_foam(cell; diameter=gl, porosity=graded(0.85, 0.93), rounding=0.95, rng=1)
    fr = laguerre_foam(cell; diameter=gl, porosity=graded(0.85, 0.93), rounding=0.7, rng=1)
    @test fr.rounding == 0.7
    @test pore_statistics(fr).porosity ≈ fr.porosity rtol = 1e-4
    # a graded uniform wall: rounding solved for the porosity
    fg = laguerre_foam(cell; diameter=gl, porosity=0.9, wall=graded(0.06, 0.12), rng=1)
    sg = pore_statistics(fg; bins=4)
    @test fg.rounding > 0 && issorted([b.wall for b in sg.bins])
    @test sg.porosity ≈ 0.9 rtol = 5e-3
    # a uniform wall: one value, as before
    fu = laguerre_foam(cell; diameter=gl, porosity=0.9, rng=1)
    @test all(==(fu.wall), fu.walls) && pore_statistics(fu).wall_min == fu.wall
    fh = laguerre_foam(; n=20, diameter=fine, porosity=0.9, rng=1)
    @test all(==(fh.wall), fh.walls) && fh.porosity_law === nothing
    # pores and pore_rounding with a wall per grain
    @test length(pores(f.tessellation; wall=f.walls)) == length(pores(f))
    @test_throws r"one wall per grain" pores(f.tessellation; wall=[0.1, 0.2])
    @test pore_rounding(fg.tessellation, 0.1; wall=fg.walls) ≈ fg.rounding rtol = 1e-6
    # errors
    @test_throws r"needs walls = :local" laguerre_foam(cell; diameter=gl, porosity=graded(0.85, 0.93), walls=:uniform)
    @test_throws r"is solved" laguerre_foam(cell; diameter=gl, porosity=0.9, walls=:local, wall=0.1)
    @test_throws r"walls must be" laguerre_foam(cell; diameter=gl, porosity=0.9, walls=:smooth)
    @test_throws r"graded porosity must be" laguerre_foam(cell; diameter=gl, porosity=graded(0.5, 1.2))
    @test_throws r"graded wall must be positive" laguerre_foam(cell; diameter=gl, porosity=0.9, wall=graded(0.1, -0.1))
    @test_throws r"graded wall must be positive" laguerre_foam(cell; diameter=gl, porosity=0.9, wall=graded(0.0, 0.2))
    @test_throws r"needs the cell" laguerre_foam(; n=20, diameter=fine, porosity=0.9, wall=graded(0.05, 0.1))
    @test_throws r"needs the cell" laguerre_foam(; n=20, diameter=fine, porosity=graded(0.85, 0.9))
    @test_throws r"needs the cell" laguerre_foam(; n=20, diameter=fine, porosity=0.9, walls=:local)
    # a wall per pore in a periodic cell (homogeneous): exact diameters
    cp = Cell((12.0, 12.0, 12.0))
    fp = laguerre_foam(cp; diameter=fine, porosity=0.9, walls=:local, rng=1)
    @test fp.gradient_axis == 0 && !occursin("graded", sprint(show, fp))
    @test sort(pore_statistics(fp).diameters) ≈ sort(fp.diameters) rtol = 1e-6
    # origin and units do not matter
    k = 1e-3
    ck = Cell(k .* cell.size; origin=(5.0, -3.0, 100.0), periodic=(true, true, false))
    fk = laguerre_foam(ck; diameter=graded(k * 2.5, k * 5.0), porosity=graded(0.85, 0.93), rng=1)
    f1 = laguerre_foam(cell; diameter=graded(2.5, 5.0), porosity=graded(0.85, 0.93), rng=1)
    @test fk.walls ≈ k .* f1.walls rtol = 1e-6
    ak = open_pores(fk; open_fraction=graded(0.1, 0.6), rng=2)
    a1 = open_pores(f1; open_fraction=graded(0.1, 0.6), rng=2)
    @test ak.report.windows == a1.report.windows
    @test all(c -> all(d -> ck.origin[d] <= c[d] <= ck.origin[d] + ck.size[d], 1:3), ak.report.window_centres)
    # graded windows: more and wider windows towards the end with more opening
    up = open_pores(f; open_fraction=graded(0.1, 0.6), window=graded(0.3, 0.5), rng=2)
    dn = open_pores(f; open_fraction=graded(0.6, 0.1), window=graded(0.3, 0.5), rng=2)
    mz(a) = sum(c[3] for c in a.report.window_centres) / length(a.report.window_centres)
    @test length(up.report.window_centres) == up.report.windows > 0
    @test mz(up) > mz(dn) + 1
    # the fraction of the walls opened along the axis follows the law; none where it is 0
    nwalls = HyperRVE._pore_faces(f.tessellation)
    zw = [HyperRVE._incircle(F[4])[1][3] for F in nwalls]
    frac(a, lo, hi) = count(c -> lo <= c[3] < hi, a.report.window_centres) / count(z -> lo <= mod(z, 24) < hi, zw)
    ups = [open_pores(f; open_fraction=graded(0.1, 0.6), isolated=:keep, rng=s) for s in 1:4]
    @test sum(frac(a, 0, 6) for a in ups) / 4 ≈ 0.1 + 0.5 * 0.125 atol = 0.05
    @test sum(frac(a, 18, 24) for a in ups) / 4 ≈ 0.1 + 0.5 * 0.875 atol = 0.06
    st0 = open_pores(f; open_fraction=graded(s -> s < 0.5 ? 0.0 : 0.6), isolated=:keep, rng=1)
    @test all(c -> c[3] >= 11.0, st0.report.window_centres)
    @test_logs (:warn, r"limited") match_mode = :any open_pores(f; open_fraction=graded(0.2, 1.0), isolated=:keep, rng=1)
    # wider windows where window is larger
    wz = open_pores(f; open_fraction=0.3, window=graded(0.2, 0.6), isolated=:keep, rng=1).report
    lo_d = [d for (d, c) in zip(wz.window_diameters, wz.window_centres) if c[3] < 8]
    hi_d = [d for (d, c) in zip(wz.window_diameters, wz.window_centres) if c[3] > 16]
    @test sum(hi_d) / length(hi_d) > sum(lo_d) / length(lo_d)
    @test open_pores(f; open_fraction=graded(0.1, 0.6), select=:area, rng=1).report.windows > 0
    # a small min_window on local walls terminates
    @test open_pores(f; open_fraction=0.2, min_window=1e-12, rng=1).report.windows > 0
    # rounded local walls and graded walls take windows
    @test open_pores(fr; open_fraction=0.3, rng=1).report.windows > 0
    @test open_pores(fg; open_fraction=graded(0.2, 0.4), rng=1).report.windows > 0
    @test_throws r"need the axis" open_pores(fh; open_fraction=graded(0.1, 0.6))
    @test_throws r"windows = \(axis = k,\)" perforate(fh; diameter=1.0, windows=(open_fraction=graded(0.1, 0.6),))
    @test_throws r"must be 1, 2 or 3" open_pores(fh; open_fraction=0.3, axis=7)
    @test open_pores(fh; open_fraction=graded(0.1, 0.6), axis=1, rng=1).report.windows > 0
    @test_throws r"open_fraction must be" open_pores(f; open_fraction=graded(0.1, 1.6))
    p = perforate(f; diameter=1.2, windows=(open_fraction=graded(0.2, 0.5),), rng=3)
    @test p.report.windows > 0 && length(p.report.window_centres) == p.report.windows
    # a graded-porosity foam meshes periodically; the solid is 1 - porosity
    cs = Cell((10.0, 10.0, 14.0); periodic=(true, true, false))
    fs = laguerre_foam(cs; diameter=graded(2.5, 4.0), porosity=graded(0.86, 0.92), rng=1)
    rs = generate(RVE(cs, Phase(:pores, pores(fs); void=true); matrix=:walls); h=1.5, retries=3)
    @test all(x -> x.ok, rs.periodicity)
    @test volume_fraction(rs, :walls) ≈ 1 - fs.porosity rtol = 1e-4
    # 2D
    f2 = laguerre_foam(Cell((20.0, 40.0); periodic=(true, false)); diameter=graded(2.0, 4.0), porosity=graded(0.8, 0.9), rng=1)
    @test all(b -> abs(b.porosity - b.porosity_law) < 1e-2, pore_statistics(f2; bins=2).bins)
end
