using HyperRVE, Test, Random

@testset "graded foams" begin
    # graded values
    g = graded(1.0, 3.0)
    @test g(0) == 1.0 && g(1) == 3.0 && g(0.5) == 2.0 && g(2.0) == 3.0
    @test graded(1.0, 3.0; profile=s -> s^2)(0.5) == 1.5
    @test graded(s -> 2s)(0.25) == 0.5
    fine = truncated_lognormal(2.5; cv=0.2, min=1.5, max=4.0)
    coarse = truncated_lognormal(5.0; cv=0.2, min=3.0, max=8.0)
    gl = graded(fine, coarse)
    @test gl(0).mean ≈ 2.5 && gl(1).mean ≈ 5.0 && gl(0.5).mean ≈ 3.75 && gl(0.5).max ≈ 6.0
    @test_throws r"two numbers" graded(1.0, fine)
    @test_throws r"profile" graded(1.0, 2.0; profile=:quadratic)
    @test_throws r"in \[0, 1\]" graded(1.0, 2.0; profile=s -> 2s)(0.9)
    # a polyhedral foam graded along z (the free direction)
    cell = Cell((12.0, 12.0, 24.0); periodic=(true, true, false))
    f = laguerre_foam(cell; diameter=gl, porosity=0.9, rng=1)
    @test f.gradient_axis == 3 && f.law === gl && occursin("graded along axis 3", sprint(show, f))
    @test f.diameters == laguerre_foam(cell; diameter=gl, porosity=0.9, rng=1).diameters
    st = pore_statistics(f; bins=4)
    @test st.porosity ≈ 0.9 rtol = 1e-6
    @test sum(b.n for b in st.bins) == st.n && all(b -> b.n >= 10, st.bins)
    @test issorted([b.mean for b in st.bins]) && issorted([b.law.mean for b in st.bins])
    @test st.bins[1].porosity < st.bins[end].porosity              # uniform wall: porosity grows with the pores
    @test st.bins[1].range == (0.0, 6.0) && st.bins[end].range == (18.0, 24.0)
    @test all(b -> b.law.min <= b.target.mean <= b.law.max, st.bins)
    @test isempty(pore_statistics(f).bins)
    # rounded: the wall is kept and the rounding solved
    fr = laguerre_foam(cell; diameter=gl, porosity=0.9, wall=0.1, rng=2)
    @test fr.rounding > 0 && fr.gradient_axis == 3
    @test pore_statistics(fr).porosity ≈ 0.9 rtol = 5e-3
    # the axis given when the cell is free along several directions; 2D
    c2 = Cell((24.0, 12.0, 12.0); periodic=(false, true, false))
    @test laguerre_foam(c2; diameter=gl, porosity=0.9, gradient_axis=1, rng=1).gradient_axis == 1
    f2 = laguerre_foam(Cell((20.0, 40.0); periodic=(true, false)); diameter=graded(2.0, 4.0), porosity=0.85, rng=1)
    s2 = pore_statistics(f2; bins=3)
    @test f2.gradient_axis == 2 && issorted([b.mean for b in s2.bins])
    # bins of a homogeneous foam need the axis
    fh = laguerre_foam(; n=30, diameter=fine, porosity=0.9, rng=1)
    @test sum(b.n for b in pore_statistics(fh; bins=3, axis=1).bins) == 30
    @test all(b -> b.law === nothing, pore_statistics(fh; bins=3, axis=1).bins)
    @test_throws r"give axis" pore_statistics(fh; bins=3)
    @test_throws r"bins" pore_statistics(f; bins=0)
    # errors and warnings
    @test_throws r"not periodic along the gradient axis" laguerre_foam(Cell((12.0, 12.0, 24.0)); diameter=gl, porosity=0.9)
    @test_throws r"give gradient_axis" laguerre_foam(c2; diameter=gl, porosity=0.9)
    @test_throws r"must not be periodic" laguerre_foam(cell; diameter=gl, porosity=0.9, gradient_axis=1)
    @test_throws r"needs the cell" laguerre_foam(; n=20, diameter=gl, porosity=0.9)
    @test_throws r"graded porosity needs" laguerre_foam(cell; diameter=gl, porosity=graded(0.85, 0.93), walls=:uniform)
    @test_throws r"gradient_axis needs" laguerre_foam(cell; diameter=fine, porosity=0.9, gradient_axis=3)
    @test_logs (:warn, r"own periodic image") match_mode = :any laguerre_foam(Cell((6.0, 6.0, 24.0); periodic=(true, true, false)); diameter=gl, porosity=0.9, rng=1)
    @test_throws r"positive and finite along the axis" laguerre_foam(cell; diameter=graded(3.0, -1.0), porosity=0.9)
    @test_throws r"cv = 0" graded(2.5, coarse)
    @test_throws r"axis must be" pore_statistics(f; bins=2, axis=4)
    @test_throws r"bins" pore_statistics(f; bins=true)
    @test_throws r"NaN" gl(NaN)
    # law only along the gradient axis; empty slices
    @test all(b -> b.law === nothing, pore_statistics(f; bins=2, axis=1).bins)
    sb = pore_statistics(f; bins=60).bins
    @test any(b -> b.n == 0 && isnan(b.mean) && b.target === nothing, sb) && sum(b.n for b in sb) == st.n
    # origin and units do not matter
    k = 1e-3
    ck = Cell(k .* cell.size; origin=(5.0, -3.0, 100.0), periodic=(true, true, false))
    fk = laguerre_foam(ck; diameter=graded(k * 2.5, k * 5.0), porosity=0.9, rng=1)
    f1 = laguerre_foam(cell; diameter=graded(2.5, 5.0), porosity=0.9, rng=1)
    @test fk.diameters ≈ k .* f1.diameters rtol = 1e-9
    @test [b.n for b in pore_statistics(fk; bins=4).bins] == [b.n for b in pore_statistics(f1; bins=4).bins]
    @test pore_statistics(fk; bins=4).bins[1].range[1] ≈ 100.0
    # decreasing gradient, a profile function and graded(f) with samplers
    fd = laguerre_foam(cell; diameter=graded(coarse, fine; profile=s -> s^2), porosity=0.9, rng=3)
    @test issorted([b.mean for b in pore_statistics(fd; bins=3).bins]; rev=true)
    ff = laguerre_foam(cell; diameter=graded(s -> (rng -> 2.5 + 2.5s + 0.2 * rand(rng))), porosity=0.9, rng=4)
    @test all(b -> b.law === nothing, pore_statistics(ff; bins=2).bins) && ff.gradient_axis == 3
    # closed pores of a graded foam: periodic mesh, solid = 1 - porosity
    cp = Cell((10.0, 10.0, 14.0); periodic=(true, true, false))
    fp = laguerre_foam(cp; diameter=graded(2.5, 4.0), porosity=0.9, rng=1)
    rp = generate(RVE(cp, Phase(:pores, pores(fp); void=true); matrix=:walls); h=1.5, retries=3)
    @test all(x -> x.ok, rp.periodicity)
    @test volume_fraction(rp, :walls) ≈ 0.1 rtol = 1e-3
    # windows, holes along the gradient and foam_phases with a refined air phase
    cs = Cell((10.0, 10.0, 16.0); periodic=(true, true, false))
    fs = laguerre_foam(cs; diameter=graded(truncated_lognormal(2.5; cv=0.2, min=1.5, max=4.0),
                                           truncated_lognormal(4.0; cv=0.2, min=2.5, max=5.0)), porosity=0.9, rng=1)
    a = open_pores(fs; open_fraction=0.3, rng=2)
    ph = foam_phases(a; h=0.8, refine=0.3)
    @test ph[1].h == 0.8 && ph[1].refine !== nothing && foam_phases(a)[1].refine === nothing
    res = generate(RVE(cs, foam_phases(a); matrix=:aluminium); h=1.2, retries=3)
    @test all(x -> x.ok, res.periodicity)
    @test volume_fraction(res, :air) + volume_fraction(res, :aluminium) ≈ 1 - (a.report.porosity - a.report.open_porosity) rtol = 1e-3
    p = perforate(fs; diameter=1.2, axis=3)
    @test p.report.crossed_pores > 0 && p.report.percolates == (false, false, false)
    gp = generate(RVE(cs, foam_phases(p); matrix=:aluminium); geometry_only=true)
    @test 1 - volume_fraction(gp, :air) - volume_fraction(gp, :aluminium) ≈ p.report.porosity - p.report.open_porosity rtol = 1e-6
end
