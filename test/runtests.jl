using HyperRVE
using Gmsh: gmsh
using Test
using Aqua

include("helpers.jl")

@testset "HyperRVE.jl" begin
    @testset "Types (no Gmsh)" begin include("test_types.jl") end
    @testset "Geometry 3D" begin include("test_geometry3d.jl") end
    @testset "Physical groups" begin include("test_groups.jl") end
    @testset "Periodic meshes" begin include("test_periodicity.jl") end
    @testset "Supercells" begin include("test_supercell.jl") end
    @testset "2D cells" begin include("test_2d.jl") end
    @testset "Mesh control" begin include("test_meshcontrol.jl") end
    @testset "Mesh options" begin include("test_meshoptions.jl") end
    @testset "Thin gaps" begin include("test_gaps.jl") end
    @testset "Interface groups" begin include("test_interfaces.jl") end
    @testset "Capsules and fused phases" begin include("test_fuse.jl") end
    @testset "Strut lattices" begin include("test_lattices.jl") end
    @testset "More lattices (BCCZ, FCCZ, 2D)" begin include("test_lattices_more.jl") end
    @testset "Random packings" begin include("test_random.jl") end
    @testset "Mixtures and clusters" begin include("test_mixtures.jl") end
    @testset "Short fibres (capsules)" begin include("test_capsules.jl") end
    @testset "Orientation tensors" begin include("test_orientation.jl") end
    @testset "Polyhedra and polygons" begin include("test_polyhedra.jl") end
    @testset "Voronoi tessellations" begin include("test_voronoi.jl") end
    @testset "Laguerre tessellations" begin include("test_laguerre.jl") end
    @testset "Void phases and foams" begin include("test_foams.jl") end
    @testset "Rounded pores" begin include("test_rounding.jl") end
    @testset "Metal foams" begin include("test_metalfoam.jl") end
    @testset "Foam windows" begin include("test_windows.jl") end
    @testset "Perforated foams" begin include("test_perforations.jl") end
    @testset "Graded foams" begin include("test_graded.jl") end
    @testset "Graded walls and windows" begin include("test_graded_walls.jl") end
    @testset "Elongated pores" begin include("test_elongated.jl") end
    @testset "Plate lattices" begin include("test_plates.jl") end
    @testset "Hollow struts" begin include("test_hollow.jl") end
    @testset "TPMS kernel" begin include("test_tpms.jl") end
    @testset "TPMS meshes" begin include("test_tpms_mesh.jl") end
    @testset "Particle chains" begin include("test_chains.jl") end
    @testset "Particle arrays and laminates" begin include("test_arrays.jl") end
    @testset "Auxetic 2D cells" begin include("test_auxetic.jl") end
    @testset "Session" begin include("test_session.jl") end
    @testset "Robustness" begin include("test_robustness.jl") end
    @testset "Aqua" begin Aqua.test_all(HyperRVE) end
end
