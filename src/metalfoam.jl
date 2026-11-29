# Closed-cell foams with a pore size distribution on a Laguerre tessellation

"""
    TruncatedLogNormal

Log-normal distribution of sizes truncated to `[min, max]`, made by
[`truncated_lognormal`](@ref). Calling it with a random number generator draws a size:
`d = dist(rng)`.
"""
struct TruncatedLogNormal
    mean::Float64
    cv::Float64
    min::Float64
    max::Float64
    μ::Float64
    σ::Float64
end

Base.show(io::IO, d::TruncatedLogNormal) =
    print(io, "truncated_lognormal(", d.mean, "; cv = ", d.cv, ", min = ", d.min, ", max = ", d.max, ")")

function (d::TruncatedLogNormal)(rng)
    d.σ == 0 && return d.mean
    rng = _rng(rng)
    while true
        x = exp(d.μ + d.σ * randn(rng))
        d.min <= x <= d.max && return x
    end
end

# mean of exp(μ + σ z), z standard normal, restricted to [lo, hi]; and the probability of the window
function _tln_mean(μ, σ, lo, hi)
    # the normal density is negligible beyond ±12: integrate only where it lives
    a, b = max((log(lo) - μ) / σ, -12.0), min((log(hi) - μ) / σ, 12.0)
    a < b || return (exp(μ), 0.0)
    m = 2000
    h = (b - a) / m
    s0 = s1 = 0.0
    for k in 0:m
        z = a + k * h
        w = (k == 0 || k == m) ? 1 : (isodd(k) ? 4 : 2)
        φ = exp(-z^2 / 2)
        s0 += w * φ
        s1 += w * φ * exp(μ + σ * z)
    end
    return s1 / s0, s0 * h / 3 / sqrt(2π)
end

"""
    truncated_lognormal(mean; cv = 0.35, min, max) -> TruncatedLogNormal

Log-normal distribution of sizes (e.g. pore diameters) truncated to `[min, max]`, with the
given `mean` of the truncated distribution and `cv` the coefficient of variation of the
underlying log-normal law. `cv = 0` gives the constant `mean`. Use it as a sampler,
`d = dist(rng)` (an `AbstractRNG` or an integer seed), e.g.
`laguerre_foam(cell; diameter = truncated_lognormal(4.0; min = 2, max = 8), ...)`. In a foam the
bounds apply to the requested diameters; the measured pores are slightly smaller (see
[`pore_statistics`](@ref)).
"""
function truncated_lognormal(mean::Real; cv::Real=0.35, min::Real, max::Real)
    lo, hi, m = Float64(min), Float64(max), Float64(mean)
    isfinite(lo) && isfinite(hi) || throw(ArgumentError("truncated_lognormal: min and max must be finite"))
    0 < lo < hi || throw(ArgumentError("truncated_lognormal: need 0 < min < max"))
    lo < m < hi || throw(ArgumentError("truncated_lognormal: the mean must be between min and max"))
    cv >= 0 || throw(ArgumentError("truncated_lognormal: cv must be >= 0"))
    cv == 0 && return TruncatedLogNormal(m, 0.0, lo, hi, log(m), 0.0)
    σ = sqrt(log(1 + cv^2))
    # the truncated mean increases with μ
    a, b = log(lo) - 6σ, log(hi) + 6σ
    for _ in 1:200
        μ = (a + b) / 2
        _tln_mean(μ, σ, lo, hi)[1] < m ? (a = μ) : (b = μ)
        b - a < 1e-12 && break
    end
    μ = (a + b) / 2
    p = _tln_mean(μ, σ, lo, hi)[2]
    p > 1e-4 || throw(ArgumentError(@sprintf("truncated_lognormal: the law keeps a fraction %.2g of its mass in [min, max] (a mean very close to min or max, or a narrow window for this cv); change cv, mean or the window", p)))
    return TruncatedLogNormal(m, Float64(cv), lo, hi, μ, σ)
end

"""
    Graded

A value that varies along the gradient axis of a foam, made by [`graded`](@ref); `g(s)` gives the
value at the fraction `s ∈ [0, 1]` of the cell along the axis.
"""
struct Graded{F}
    f::F
    desc::String
end

(g::Graded)(s::Real) = isnan(s) ? throw(ArgumentError("graded: s is NaN")) : g.f(clamp(Float64(s), 0.0, 1.0))
Base.show(io::IO, g::Graded) = print(io, g.desc)

"""
    graded(a, b; profile = :linear) -> Graded
    graded(f) -> Graded

A pore diameter (or other value) that varies along the gradient axis of a foam:
[`laguerre_foam`](@ref)`(cell; diameter = graded(fine, coarse), ...)`. `a` is the value at the
minimum face of the axis (`s = 0`) and `b` at the maximum face (`s = 1`): two numbers or two
[`truncated_lognormal`](@ref) laws (their mean, cv, min and max are interpolated).
`profile`: `:linear` or a function `s -> t ∈ [0, 1]` (e.g. `s -> s^2`). `graded(f)` takes any
function `s -> value` (a number or a sampler `rng -> d`).
"""
function graded(a, b; profile=:linear)
    p = profile === :linear ? identity : profile isa Function ? profile :
        throw(ArgumentError("graded: profile must be :linear or a function s -> t in [0, 1]"))
    t(s) = (x = Float64(p(s)); 0 <= x <= 1 || throw(ArgumentError("graded: profile(s) must be in [0, 1], got $x at s = $s")); x)
    foreach(t, range(0.0, 1.0; length=101))           # check the profile once
    if a isa Real && b isa Real
        A, B = Float64(a), Float64(b)
        return Graded(s -> A + (B - A) * t(s), "graded($A, $B)")
    elseif a isa TruncatedLogNormal && b isa TruncatedLogNormal
        lerp(x, y, u) = x + (y - x) * u
        # laws tabulated at 101 points along the axis (building a law solves for its μ)
        law(s) = (u = t(s); try
            truncated_lognormal(lerp(a.mean, b.mean, u); cv=lerp(a.cv, b.cv, u), min=lerp(a.min, b.min, u), max=lerp(a.max, b.max, u))
        catch e
            e isa ArgumentError || rethrow()
            throw(ArgumentError("graded: the law interpolated at s = $s is not valid ($(e.msg))"))
        end)
        table = [law(s) for s in range(0.0, 1.0; length=101)]
        return Graded(s -> table[round(Int, 100s)+1], "graded($a, $b)")
    end
    throw(ArgumentError("graded: a and b must be two numbers or two truncated_lognormal laws"))
end
graded(f::Function) = Graded(f, "graded($f)")
graded(::Real, ::TruncatedLogNormal; kwargs...) = throw(ArgumentError("graded: two numbers or two laws; for a fixed size at one end use truncated_lognormal(d; cv = 0, ...)"))
graded(::TruncatedLogNormal, ::Real; kwargs...) = throw(ArgumentError("graded: two numbers or two laws; for a fixed size at one end use truncated_lognormal(d; cv = 0, ...)"))

"""
    Foam{D}

Closed-cell foam made by [`laguerre_foam`](@ref): `cell`, `tessellation`, `porosity`, `wall`,
`rounding`, the target pore `diameters` (one per grain) and `scale`, the factor applied to the
requested diameters so that the pores fill the porosity of the cell. [`pores`](@ref)`(f)` gives the
pores and [`pore_statistics`](@ref)`(f)` the measured sizes. A graded foam also keeps its
`gradient_axis` (0 if homogeneous), the graded diameter `law` and `porosity_law`; `walls`
holds the wall of every grain (`wall` is their mean), and `elongation` the factors by which the
pores are stretched along each axis (ones if they are not). With a graded porosity, `porosity` is the
total pore volume over the cell.
"""
struct Foam{D}
    cell::Cell{D}
    tessellation::Tessellation{D}
    porosity::Float64
    wall::Float64
    rounding::Float64
    diameters::Vector{Float64}
    scale::Float64                  # requested diameters × scale = diameters (the pores fill the porosity)
    gradient_axis::Int              # 0: homogeneous
    law::Any                        # the Graded diameter, or nothing
    walls::Vector{Float64}          # one wall per grain (all equal to `wall` for a uniform wall)
    porosity_law::Any               # the Graded porosity, or nothing
    elongation::NTuple{D,Float64}   # pore elongation per axis (product 1; ones if none)
end

Foam{D}(cell::Cell{D}, t::Tessellation{D}, φ, w, r, d, scale) where {D} =
    Foam{D}(cell, t, φ, w, r, d, scale, 0, nothing, fill(Float64(w), length(t.loops)), nothing, ntuple(_ -> 1.0, D))

# the wall to give the pore builders: the number when it is uniform (as before), else the vector
_fwall(f::Foam) = all(==(f.wall), f.walls) ? f.wall : f.walls

Base.show(io::IO, f::Foam{D}) where {D} =
    print(io, "Foam{$D}($(length(f.diameters)) pores, porosity ", round(f.porosity; sigdigits=4), ", wall ",
          round(f.wall; sigdigits=4), ", rounding ", round(f.rounding; sigdigits=4),
          f.gradient_axis > 0 ? ", graded along axis $(f.gradient_axis)" : "",
          all(==(1.0), f.elongation) ? "" : ", elongation $(round.(f.elongation; sigdigits=3))", ")")

_check_diameters(d) = (all(x -> x > 0 && isfinite(x), d) ||
                       throw(ArgumentError("laguerre_foam: diameters must be positive and finite")); d)

_porevol(::Val{3}, d) = π * d^3 / 6
_porevol(::Val{2}, d) = π * d^2 / 4

function _draw_diameters(::Val{D}, rng, diameter, target) where {D}
    diameter isa AbstractVector && return _check_diameters(collect(Float64, diameter))
    draw = diameter isa Real ? (_ -> Float64(diameter)) : diameter
    d = Float64[]
    vol = 0.0
    while true
        x = Float64(draw(rng))
        x > 0 && isfinite(x) || throw(ArgumentError("laguerre_foam: a diameter must be positive and finite, got $x"))
        # stop at the count whose total pore volume is closest to the target
        if vol + _porevol(Val(D), x) > target
            target - vol < vol + _porevol(Val(D), x) - target || (push!(d, x))
            break
        end
        push!(d, x)
        vol += _porevol(Val(D), x)
        length(d) > 10^5 && throw(ArgumentError("laguerre_foam: more than 10^5 pores; check the diameters and the cell"))
    end
    return d
end

# sequential filling along the axis: each pore is drawn from the law at the fraction of the cell
# filled so far and takes its share (pore / porosity) of the cell there; returns the diameters
# and the fractions s along the axis where they start
function _draw_graded(::Val{D}, rng, g::Graded, φf, V) where {D}
    d = Float64[]
    s = Float64[]
    vol = 0.0
    while true
        law = g(vol / V)
        x = Float64(law isa Real ? law : law(rng))
        x > 0 && isfinite(x) || throw(ArgumentError("laguerre_foam: a diameter must be positive and finite, got $x"))
        v = _porevol(Val(D), x) / φf(vol / V)
        if vol + v > V
            if V - vol >= vol + v - V
                push!(d, x)
                push!(s, min(1.0, (vol + rand(rng) * v) / V))
            end
            break
        end
        push!(d, x)
        push!(s, (vol + rand(rng) * v) / V)
        vol += v
        length(d) > 10^5 && throw(ArgumentError("laguerre_foam: more than 10^5 pores; check the diameters and the cell"))
    end
    return d, s
end

function _gradient_axis(cell::Cell{D}, axis) where {D}
    free = [d for d in 1:D if !cell.periodic[d]]
    if axis === nothing
        length(free) == 1 && return only(free)
        throw(ArgumentError(isempty(free) ? "laguerre_foam: a graded foam needs a cell that is not periodic along the gradient axis (Cell(size; periodic = (true, true, false)))" :
                                            "laguerre_foam: the cell is not periodic along $(Tuple(free)); give gradient_axis"))
    end
    axis isa Integer && 1 <= axis <= D || throw(ArgumentError("laguerre_foam: gradient_axis must be in 1:$D"))
    cell.periodic[axis] && throw(ArgumentError("laguerre_foam: the cell must not be periodic along the gradient axis $axis"))
    return Int(axis)
end

"""
    laguerre_foam(cell; diameter, porosity, wall = nothing, rounding = nothing, walls = nothing,
                  packing = 0.55, gradient_axis = nothing, elongation = nothing,
                  rng = Random.default_rng()) -> Foam
    laguerre_foam(; n, diameter, porosity, ...)                       # cubic cell for n pores

Closed-cell foam (e.g. a metal foam) whose pores follow a size distribution. `diameter` is the
pore diameter (equivalent volume; 2D: equivalent area): a number, a vector (one per pore) or a
sampler `rng -> d` such as [`truncated_lognormal`](@ref). Diameters are drawn until the pores
fill `porosity` of the cell (with `n`, `n` diameters are drawn and the cubic cell is sized to
hold them). The pore centres are a dense packing of spheres with those relative sizes
([`dense_spheres`](@ref), fraction `packing`), and the cells of the [`laguerre`](@ref)
tessellation get volumes proportional to the pore volumes.

The walls: by default polyhedral pores (`rounding = 0`) and the wall thickness that gives the
porosity; `wall = w` keeps that wall and rounds the pores to reach the porosity
([`pore_rounding`](@ref)); `rounding = r` keeps that rounding and solves the wall. The pore
sizes drift slightly from the targets (a uniform wall removes relatively more from small
pores): [`pore_statistics`](@ref) gives both. Mesh with
`RVE(f.cell, Phase(:pores, pores(f); void = true); matrix = :walls)`.

Graded foams: `diameter = graded(a, b)` (see [`graded`](@ref)) varies the pore size along
`gradient_axis`, by default the only direction along which the cell is not periodic (the cell
must be free along it). The cell is filled along the axis, each pore drawn from the law where
it lies, and the packing starts every pore there. The wall is uniform, so the porosity is
exact over the cell and grows with the pore size along the axis (as in Alporas, whose walls are
about as thick everywhere). The faces normal to the axis are closed skins (half a wall); to have
cut pores there, make the foam longer and mesh a sub-cell. `pore_statistics(f; bins)` gives the
sizes along the axis. The diameter is drawn where a pore starts and the packing moves it a
little, so the sizes along the axis are slightly mixed. A warning is given when the cell is so
narrow across the axis that a pore touches its own periodic image; keep the ratio of the sizes
at both ends moderate (the number of pores at the fine end grows as its cube). For a fixed size
at one end and a distribution at the other, use a law with `cv = 0`.

Walls of graded foams:
- `walls = :uniform` (the default with a number as `porosity`): one wall everywhere, as above;
  `wall = graded(a, b)` sets it along the axis (at the centroid of each grain) and the rounding
  is solved for the porosity.
- `walls = :local` (the default with `porosity = graded(a, b)`; also for homogeneous foams,
  periodic or not): each pore gets the wall that makes its volume exactly the requested one
  (to about 1e-3 with rounding), so the diameters and the porosity along the axis are exact;
  the wall then varies from pore to pore (a few tens of percent, set by the shape of each
  grain; a warning when the thinnest is below a third of the mean). `rounding = r` is accepted
  up to the largest rounding that every grain can take (given in the error).

Elongated pores: `elongation = (ex, ey, ez)` stretches the pores by those factors (only their
ratios matter: they are normalised to a product of 1, so `diameter` stays the equivalent
diameter and the porosity is unchanged), e.g. `(1, 1, 1.5)` for pores 1.5 times longer along z
than across, as the cells of foams stretched along the foaming direction. The tessellation is
built in the cell divided by those factors (shorter along the stretched axis, wider across) and
mapped onto the cell, and the walls are made afterwards, so they are uniform. Polyhedral
pores only (`wall` and `rounding` are not accepted); with a gradient, along or across it. A
warning is given when a pore stretched this way touches its own periodic image (its length is
then set by the cell). The seeds and power weights of the tessellation refer to that reference
cell: rebuilding it with `laguerre` in the cell does not give the same grains.

Rounded graded foams: on
rare geometries Gmsh 4.15 crashes (aborts the Julia process) while copying the mesh of a
periodic face; translating the pores across the gradient before meshing (or another `rng`)
avoids it.
"""
function laguerre_foam(cell::Cell{D}; diameter, porosity, wall=nothing, rounding=nothing, walls=nothing,
                       packing::Real=0.55, gradient_axis=nothing, elongation=nothing, rng=Random.default_rng()) where {D}
    grid = range(0.0, 1.0; length=101)
    phys = nothing
    if elongation !== nothing
        (length(elongation) == D && all(x -> x isa Real && !(x isa Bool) && x > 0 && isfinite(x), elongation)) ||
            throw(ArgumentError("laguerre_foam: elongation must be $D positive factors, one per axis"))
        (wall !== nothing || (rounding !== nothing && rounding != 0)) &&
            throw(ArgumentError("laguerre_foam: elongated pores are polyhedral: the wall is solved for the porosity, so give neither wall nor rounding"))
        ê = ntuple(k -> Float64(elongation[k]) / prod(Float64, elongation)^(1 / D), D)
        phys = cell
        cell = Cell(ntuple(k -> cell.size[k] / ê[k], D); origin=cell.origin, periodic=cell.periodic)
    end
    if porosity isa Graded
        all(x -> (v = porosity(x); v isa Real && 0 < v < 1), grid) ||
            throw(ArgumentError("laguerre_foam: the graded porosity must be in (0, 1) along the axis"))
    else
        porosity isa Real && 0 < porosity < 1 || throw(ArgumentError("laguerre_foam: porosity must be in (0, 1)"))
    end
    0 < packing < (D == 3 ? 0.62 : 0.8) || throw(ArgumentError("laguerre_foam: packing must be in (0, $(D == 3 ? 0.62 : 0.8))"))
    wall === nothing || rounding === nothing || throw(ArgumentError("laguerre_foam: give wall or rounding, not both"))
    wm = walls === nothing ? (porosity isa Graded ? :local : :uniform) : walls
    wm in (:uniform, :local) || throw(ArgumentError("laguerre_foam: walls must be :uniform or :local"))
    porosity isa Graded && wm === :uniform &&
        throw(ArgumentError("laguerre_foam: a graded porosity needs walls = :local (a uniform wall cannot reach it)"))
    wm === :local && wall !== nothing &&
        throw(ArgumentError("laguerre_foam: with walls = :local the wall of every pore is solved; give rounding or nothing"))
    r = _rng(rng)
    V = prod(cell.size)
    if wall isa Graded
        all(x -> (v = wall(x); v isa Real && v > 0 && isfinite(v)), grid) ||
            throw(ArgumentError("laguerre_foam: the graded wall must be positive along the axis"))
    end
    if diameter isa Graded || porosity isa Graded || wall isa Graded
        diameter isa AbstractVector && throw(ArgumentError("laguerre_foam: a graded foam draws its diameters; give a number, a law or graded(...)"))
        ax = _gradient_axis(cell, gradient_axis)
        dlaw = diameter isa Graded ? diameter : Graded(_ -> diameter, string(diameter))
        for x in grid
            v = dlaw(x)
            v isa Real && !(v > 0 && isfinite(v)) &&
                throw(ArgumentError("laguerre_foam: the graded diameter must be positive and finite along the axis, got $v at s = $x"))
        end
        φf = porosity isa Graded ? porosity : (φ0 = Float64(porosity); _ -> φ0)
        d, s = _draw_graded(Val(D), r, dlaw, φf, V)
        φs = porosity isa Graded ? [Float64(φf(x)) for x in _fill_positions(Val(D), d, φf, V)] : nothing
        f = _elongation_errors(phys) do
            _laguerre_foam(cell, d, porosity isa Graded ? NaN : Float64(porosity), wall, rounding, Float64(packing), r;
                           axial=(ax, s), law=dlaw, φs, porosity_law=porosity isa Graded ? porosity : nothing, wm, phys)
        end
        _warn_self_images(f, phys !== nothing ? "reduce the elongation or enlarge the cell" : "widen the cell across the gradient")
        return f
    end
    gradient_axis === nothing || throw(ArgumentError("laguerre_foam: gradient_axis needs a graded foam (diameter, porosity or wall = graded(...))"))
    d = _draw_diameters(Val(D), r, diameter, porosity * V)
    f = _elongation_errors(phys) do
        _laguerre_foam(cell, d, Float64(porosity), wall, rounding, Float64(packing), r; wm, phys)
    end
    phys === nothing || _warn_self_images(f, "reduce the elongation or enlarge the cell")
    return f
end

# a pore that touches its own periodic image: the foam is fine, but its pores are as long as the
# cell (their size and elongation are set by the cell)
function _warn_self_images(f, hint)
    t = f.tessellation
    self = count(i -> any(((j, _),) -> j == i, t.neighbours[i]), eachindex(t.loops))
    self > 0 && @warn "laguerre_foam: $self pores touch their own periodic image (the cell is too narrow for the largest pores); $hint"
    return nothing
end

# with elongation, "does not fit" refers to the stretched pores
function _elongation_errors(build, phys)
    phys === nothing && return build()
    try
        return build()
    catch e
        e isa ArgumentError && occursin("does not fit", e.msg) &&
            throw(ArgumentError("laguerre_foam: the largest pore, stretched by the elongation, does not fit in the cell; reduce the elongation or the diameters, or enlarge the cell"))
        rethrow()
    end
end

# the fraction of the cell filled when each pore was drawn (as in _draw_graded)
function _fill_positions(::Val{D}, d, φf, V) where {D}
    out = Float64[]
    vol = 0.0
    for x in d
        push!(out, vol / V)
        vol += _porevol(Val(D), x) / φf(vol / V)
    end
    return out
end

function laguerre_foam(; n::Integer, diameter, porosity, wall=nothing, rounding=nothing, walls=nothing,
                       packing::Real=0.55, elongation=nothing, rng=Random.default_rng())
    elongation === nothing || throw(ArgumentError("laguerre_foam: elongated pores need the cell (laguerre_foam(cell; ...))"))
    (porosity isa Graded || wall isa Graded) &&
        throw(ArgumentError("laguerre_foam: a graded foam needs the cell (laguerre_foam(cell; ...))"))
    porosity isa Real || throw(ArgumentError("laguerre_foam: porosity must be in (0, 1)"))
    walls === nothing || walls === :uniform ||
        throw(ArgumentError("laguerre_foam: walls = :local needs the cell (laguerre_foam(cell; ...))"))
    n >= 2 || throw(ArgumentError("laguerre_foam: n must be at least 2"))
    0 < porosity < 1 || throw(ArgumentError("laguerre_foam: porosity must be in (0, 1)"))
    0 < packing < 0.62 || throw(ArgumentError("laguerre_foam: packing must be in (0, 0.62)"))
    wall === nothing || rounding === nothing || throw(ArgumentError("laguerre_foam: give wall or rounding, not both"))
    diameter isa Graded && throw(ArgumentError("laguerre_foam: a graded foam needs the cell (laguerre_foam(cell; ...))"))
    r = _rng(rng)
    draw = diameter isa Real ? (_ -> Float64(diameter)) : diameter
    d = _check_diameters(diameter isa AbstractVector ? collect(Float64, diameter) : [Float64(draw(r)) for _ in 1:n])
    length(d) == n || throw(ArgumentError("laguerre_foam: give n diameters"))
    L = (sum(_porevol(Val(3), x) for x in d) / porosity)^(1 / 3)
    return _laguerre_foam(Cell((L, L, L)), d, Float64(porosity), wall, rounding, Float64(packing), r)
end

# packing of spheres in proportion to the pores, each starting at its place along the axis
function _graded_seeds(cell::Cell{D}, d, axial, packing, rng) where {D}
    L = ntuple(k -> Float64(cell.size[k]), D)
    V = prod(L)
    tol = 1e-3
    η = packing
    for _ in 1:8
        k = (η * V / sum(_ballvol(Val(D), x / 2) for x in d))^(1 / D)
        R = k .* d ./ 2
        all(j -> 2maximum(R) < L[j], 1:D) ||
            throw(ArgumentError("laguerre_foam: the largest pore does not fit in the cell; enlarge the cell or reduce the diameters"))
        X, g = _grow!(rng, R .* (1 + tol), L, cell.periodic; tol, axial)
        g == 1 && return [cell.origin .+ x for x in X], R
        η *= 0.85
    end
    throw(ArgumentError("laguerre_foam: could not place the pores; check the diameters and the cell"))
end

function _laguerre_foam(cell::Cell{D}, d, φ, wall, rounding, packing, rng; axial=nothing, law=nothing,
                        φs=nothing, porosity_law=nothing, wm=:uniform, phys=nothing) where {D}
    length(d) >= 2 || throw(ArgumentError("laguerre_foam: the cell holds fewer than 2 pores; reduce the diameters"))
    V = prod(cell.size)
    axial === nothing && sort!(d; rev=true)     # dense_spheres returns the spheres largest first
    pv = [_porevol(Val(D), x) for x in d]
    # sphere radii in proportion to the diameters, packed to `packing`
    # the packing only places the seeds: if it jams (few large pores), pack looser
    s = nothing
    η = packing
    for _ in 1:(axial === nothing ? 8 : 0)
        k = (η * V / sum(_ballvol(Val(D), x / 2) for x in d))^(1 / D)
        s = try
            dense_spheres(cell; radius=k .* d ./ 2, rng)
        catch e
            e isa ArgumentError || rethrow()
            occursin("does not fit", e.msg) && throw(ArgumentError("laguerre_foam: the largest pore does not fit in the cell; enlarge the cell or reduce the diameters"))
            occursin("jammed", e.msg) || rethrow()
            nothing
        end
        s === nothing || break
        η *= 0.85
    end
    cw = φs === nothing ? pv : pv ./ φs          # cell volumes (graded porosity: pore / local porosity)
    if axial === nothing
        s === nothing && throw(ArgumentError("laguerre_foam: could not place the pores; check the diameters and the cell"))
        t = laguerre(cell; spheres=s, volumes=cw ./ sum(cw) .* V)
    else
        X, R = _graded_seeds(cell, d, axial, packing, rng)
        t = laguerre(cell; seeds=X, radii=R, volumes=cw ./ sum(cw) .* V)
    end
    elong = phys === nothing ? ntuple(_ -> 1.0, D) : ntuple(k -> phys.size[k] / cell.size[k], D)
    if phys !== nothing
        # elongated pores: the tessellation of the reference cell (fractional vertices) mapped
        # onto the cell; the walls are made afterwards, so they are uniform
        t = Tessellation{D}(phys, t.periodic, t.seeds, t.vertices, t.loops, t.neighbours, t.moved, t.weights)
        cell = phys
    end
    scale = φs === nothing ? (φ * V / sum(pv))^(1 / D) : (V / sum(cw))^(1 / D)
    φs === nothing || (φ = sum(pv) * scale^D / V)
    target = d .* scale                         # the pores fill the porosity exactly
    abs(scale - 1) > 0.05 && @warn @sprintf("laguerre_foam: the requested diameters are scaled by %.3f so that the pores fill the porosity of the cell (few pores, or diameters that do not match the cell)", scale)
    N = length(t.loops)
    if wm === :local
        ro = rounding === nothing ? 0.0 : _check_rounding(rounding, "laguerre_foam")
        wl = _local_walls(t, pv .* scale^D, ro)
        wmean = sum(wl) / N
        minimum(wl) < wmean / 3 &&
            @warn @sprintf("laguerre_foam: the thinnest wall (%.3g) is below a third of the mean (%.3g); mind the mesh there (lower rounding, or refine)", minimum(wl), wmean)
        return Foam{D}(cell, t, φ, wmean, ro, target, scale, axial === nothing ? 0 : axial[1], law, wl, porosity_law, elong)
    end
    if wall isa Graded
        ax = axial[1]
        wl = [Float64(wall(clamp((_grain_centroid(t, i)[ax]) / cell.size[ax], 0.0, 1.0))) for i in 1:N]
        all(x -> x > 0 && isfinite(x), wl) || throw(ArgumentError("laguerre_foam: the graded wall must be positive"))
        ro = try
            pore_rounding(t, 1 - φ; wall=wl)
        catch e
            e isa ArgumentError || rethrow()
            throw(ArgumentError(@sprintf("laguerre_foam: porosity %.4g with wall = %s is out of reach (%s)", φ, wall,
                                         occursin("below", e.msg) ? "the wall is too thick even for polyhedral pores" :
                                                                    "too thin even for fully rounded pores")))
        end
        lost = count(i -> (P = _shrunk(t, i, wl[i] / 2); P === nothing || _poly_volume(P) <= 1e-9 * V), 1:N)
        lost > 0 && @warn "laguerre_foam: $lost of $N pores vanish with the graded wall; use thinner walls or a narrower size distribution"
        return Foam{D}(cell, t, φ, sum(wl) / N, ro, target, scale, ax, law, wl, porosity_law, elong)
    end
    if wall !== nothing
        wall isa Real && wall > 0 || throw(ArgumentError("laguerre_foam: wall must be a positive number"))
        w = Float64(wall)
        ro = try
            pore_rounding(t, 1 - φ; wall=w)
        catch e
            e isa ArgumentError || rethrow()
            throw(ArgumentError(@sprintf("laguerre_foam: porosity %.4g with wall = %.4g is out of reach (%s)", φ, w,
                                         occursin("below", e.msg) ? "the wall is too thick even for polyhedral pores" :
                                                                    "too thin even for fully rounded pores")))
        end
    else
        ro = rounding === nothing ? 0.0 : _check_rounding(rounding, "laguerre_foam")
        w = wall_thickness(t, 1 - φ; rounding=ro)
    end
    lost = count(i -> (P = _shrunk(t, i, w / 2); P === nothing || _poly_volume(P) <= 1e-9 * V), eachindex(t.loops))
    lost > 0 && @warn "laguerre_foam: $lost of $(length(d)) pores vanish with wall = $(round(w; sigdigits = 3)) (the smallest grains are thinner than the wall); use a narrower size distribution or a higher porosity"
    return Foam{D}(cell, t, φ, w, ro, target, scale, axial === nothing ? 0 : axial[1], law, fill(w, N), porosity_law, elong)
end

# the wall of every grain that gives its pore the volume v[i] (rounding r); an error with the
# largest rounding that every grain can take when one cannot
function _local_walls(t::Tessellation{D}, v, r) where {D}
    N = length(t.loops)
    ok(i, rr) = _pore_volume(t, i, 0.0, rr) >= v[i]
    bad = [i for i in 1:N if !ok(i, r)]
    if !isempty(bad)
        r > 0 || throw(ArgumentError("laguerre_foam: a grain is smaller than its pore; check the diameters"))
        lo, hi = 0.0, r
        for _ in 1:30
            m = (lo + hi) / 2
            all(i -> ok(i, m), 1:N) ? (lo = m) : (hi = m)
        end
        throw(ArgumentError(@sprintf("laguerre_foam: with walls = :local, %d grains cannot hold their pore with rounding = %.4g; the largest rounding is about %.3f",
                                     length(bad), r, lo)))
    end
    tol = 1e-10 * maximum(t.cell.size)
    w = zeros(N)
    for i in 1:N
        lo, hi = 0.0, minimum(t.cell.size)
        for _ in 1:200
            m = (lo + hi) / 2
            _pore_volume(t, i, m, r) > v[i] ? (lo = m) : (hi = m)
            hi - lo < tol && break
        end
        # rounded pores: the volume may jump inside the last bracket; the end closer to the target
        w[i] = r == 0 ? (lo + hi) / 2 :
               abs(_pore_volume(t, i, lo, r) - v[i]) <= abs(_pore_volume(t, i, hi, r) - v[i]) ? lo : hi
    end
    return w
end

pores(f::Foam) = pores(f.tessellation; wall=_fwall(f), rounding=f.rounding)

"""
    pore_statistics(f::Foam; bins = nothing, axis = f.gradient_axis) -> NamedTuple

Measured pore sizes of the foam: `n` pores (`vanished`: grains thinner than the wall, left
out), `diameters` (equivalent diameter of each pore), their `mean`, `volume_weighted_mean`
(the mean a tomography sees), `std`, `min`, `max`, the `porosity` of the geometry, `wall`,
`rounding`, `faces_per_pore` (mean number of walls of a pore with other pores, periodic images
counted), `scale` and `target` (mean, min and max of the requested diameters times `scale`);
`wall` is the mean wall and `wall_min`, `wall_max` its range (a wall per pore); `extents` is
the mean extent (Feret diameter) of the polyhedral pores along each axis (with rounding, of
the polyhedra before rounding) and `elongation` the same normalised to a product of 1 (compare
with `f.elongation`: the uniform wall takes the same off every axis, so the measured ratios
are a few percent above the requested ones).
A uniform wall removes relatively more from small pores, so the measured diameters are a few
percent below the targets for the smallest pores; with few pores the drawn diameters (and
`scale`) depart from the law.

`bins = k` also gives `bins`, the same along `axis` (the gradient axis of a graded foam) in `k`
slices of equal length, each pore in the slice of its centroid: `range` (coordinates along the
axis), `n`, `mean`, `min`, `max`, `std`, `porosity` (pores over their grains), `target` (mean,
min and max of the requested diameters times `scale`) and, for a graded foam, `law` (mean, min
and max of the requested law at the middle of the slice, without `scale`; `nothing` along
another axis or for a law given as a function of other samplers). A slice holds more of its
smaller pores, so its target mean is a few percent below the law at its middle. Each slice also
gives its `wall` (mean, `wall_min`, `wall_max`) and, with a graded porosity, `porosity_law` at
its middle. With fewer than about 10 pores in a slice its numbers say little.
"""
function pore_statistics(f::Foam{D}; bins=nothing, axis=f.gradient_axis) where {D}
    t = f.tessellation
    V = prod(f.cell.size)
    pv = [_pore_volume(t, i, f.walls[i], f.rounding) for i in eachindex(t.loops)]
    keep = pv .> 1e-9 * V
    deq(v) = D == 3 ? (6v / π)^(1 / 3) : sqrt(4v / π)
    d = deq.(pv[keep])
    m = sum(d) / length(d)
    nf = [count(((j, _),) -> j != 0 && j != i, t.neighbours[i]) for i in eachindex(t.loops)]
    bs = _bin_statistics(f, pv, keep, deq, bins, axis)
    ext = _pore_extents(f)
    return (n=length(d), vanished=count(!, keep), diameters=d, mean=m,
            volume_weighted_mean=sum(d .^ (D + 1)) / sum(d .^ D),
            std=sqrt(sum(abs2, d .- m) / max(1, length(d) - 1)),
            min=minimum(d), max=maximum(d), porosity=sum(pv) / V, wall=f.wall, wall_min=minimum(f.walls),
            wall_max=maximum(f.walls), rounding=f.rounding, extents=ext,
            elongation=ext ./ prod(ext)^(1 / D),
            faces_per_pore=sum(nf) / length(nf), scale=f.scale,
            target=(mean=sum(f.diameters) / length(f.diameters), min=minimum(f.diameters), max=maximum(f.diameters)),
            bins=bs)
end


# mean extent (Feret diameter) of the polyhedral pores along each axis
function _pore_extents(f::Foam{D}) where {D}
    t = f.tessellation
    E = zeros(D)
    n = 0
    for i in eachindex(t.loops)
        P = _shrunk(t, i, f.walls[i] / 2)
        (P === nothing || _poly_volume(P) <= 1e-9 * prod(t.cell.size)) && continue
        V = _bodyvertices(P)
        E .+= [maximum(v -> v[k], V) - minimum(v -> v[k], V) for k in 1:D]
        n += 1
    end
    return ntuple(k -> E[k] / max(1, n), D)
end

_law_summary(x::Real) = (mean=Float64(x), min=Float64(x), max=Float64(x), cv=0.0)
_law_summary(l::TruncatedLogNormal) = (mean=l.mean, min=l.min, max=l.max, cv=l.cv)
_law_summary(_) = nothing

function _bin_statistics(f::Foam{D}, pv, keep, deq, bins, axis) where {D}
    bins === nothing && return NamedTuple[]
    bins isa Integer && !(bins isa Bool) && bins >= 1 || throw(ArgumentError("pore_statistics: bins must be a positive integer"))
    axis == 0 && f.gradient_axis == 0 && throw(ArgumentError("pore_statistics: give axis (1:$D) for the bins of a foam that is not graded"))
    axis isa Integer && 1 <= axis <= D || throw(ArgumentError("pore_statistics: axis must be in 1:$D"))
    t = f.tessellation
    L = f.cell.size[axis]
    gv = grain_volumes(t)
    b = map(eachindex(t.loops)) do i
        z = _grain_centroid(t, i)[axis]
        f.cell.periodic[axis] && (z = mod(z, L))
        clamp(floor(Int, z / L * bins) + 1, 1, bins)
    end
    out = NamedTuple[]
    for k in 1:bins
        I = [i for i in eachindex(b) if b[i] == k && keep[i]]
        A = [i for i in eachindex(b) if b[i] == k]
        dk = deq.(pv[I])
        n = length(dk)
        mk = n == 0 ? NaN : sum(dk) / n
        lo = f.cell.origin[axis] + (k - 1) * L / bins
        tg = f.diameters[I]
        push!(out, (range=(lo, lo + L / bins), n=n, mean=mk, min=n == 0 ? NaN : minimum(dk), max=n == 0 ? NaN : maximum(dk),
                    std=n < 2 ? NaN : sqrt(sum(abs2, dk .- mk) / (n - 1)),
                    porosity=isempty(A) ? NaN : sum(pv[A]) / sum(gv[A]),
                    target=n == 0 ? nothing : (mean=sum(tg) / n, min=minimum(tg), max=maximum(tg)),
                    wall=isempty(A) ? NaN : sum(f.walls[A]) / length(A), wall_min=isempty(A) ? NaN : minimum(f.walls[A]),
                    wall_max=isempty(A) ? NaN : maximum(f.walls[A]),
                    law=(f.law === nothing || axis != f.gradient_axis) ? nothing : _law_summary(f.law((k - 0.5) / bins)),
                    porosity_law=(f.porosity_law === nothing || axis != f.gradient_axis) ? nothing : Float64(f.porosity_law((k - 0.5) / bins))))
    end
    return out
end
