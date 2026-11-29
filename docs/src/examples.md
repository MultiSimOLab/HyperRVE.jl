# Examples

The folder `examples/` of the repository contains one script per capability; each writes its
mesh next to the script.

| script | shows |
|--------|-------|
| `01_bcc_spheres.jl` | body-centred cubic spheres, periodic images, interface refinement |
| `02_fibres.jl` | hexagonal packing of infinite fibres, named matrix |
| `03_non_unit_cell.jl` | cell of any size and origin, mixed periodicity, rotated ellipsoid |
| `04_supercell.jl` | 3 × 3 × 3 supercell |
| `05_two_dimensional.jl` | 2D cell with disks and a rotated ellipse |
| `06_booleans.jl` | inclusion made with `Intersect`, `Cut` and `Fuse` |
| `07_mesh_control.jl` | phase sizes, graded refinement near a face, order 2, quality report |
| `08_coated_particle_interfaces.jl` | overlapping phases and interface groups |
| `09_porous.jl` | no matrix: porous solid and its pore walls |
| `10_strut_lattices.jl` | strut lattices: presets by density, in a matrix, custom topology, finite block |
| `11_random_packings.jl` | random spheres (target fraction, size distribution), aligned fibres, disks |
| `12_voronoi_polycrystal.jl` | periodic Voronoi polycrystal, grain groups, 2D tessellation |
| `13_foams_and_voids.jl` | closed-cell foam at a density, open-cell foam, void phases |
| `14_particle_chains.jl` | field-structured MRE: particle chains, isotropic reference, variants, 2D |
| `15_more_lattices.jl` | BCCZ and FCCZ lattices; 2D square, triangular, honeycomb, kagome and re-entrant (auxetic) lattices |
| `16_arrays_and_laminates.jl` | regular particle arrays (SC, BCC, FCC, hexagonal 2D) and laminates |
| `17_auxetic_cells.jl` | chiral and anti-chiral lattices, rotating squares and triangles (auxetic 2D) |
| `18_particle_mixtures.jl` | hard + soft particle mixtures, chains with filler, clustered disks |
| `19_short_fibres.jl` | random short fibres: isotropic, in-plane, aligned, and a hybrid with particles |
| `20_plate_lattices.jl` | SC, BCC, FCC plate lattices, isotropic SC + FCC, filled cells |
| `21_hollow_struts.jl` | hollow strut lattices: hollow and solid nodes, core-shell |
| `22_tpms.jl` | triply periodic minimal surfaces (experimental): gyroid sheet in a matrix, Schwarz P network |
| `23_laguerre.jl` | dense polydisperse packing, Laguerre polycrystal with a grain size distribution, closed-cell foam on Laguerre cells, rounded pores (metal foam), 2D |
| `24_metal_foam.jl` | closed-cell metal foam with a truncated log-normal pore size distribution, polyhedral and rounded pores |
| `25_acoustic_foam.jl` | acoustic metal foam: windows between pores, connected air phase alone and with the solid |
| `26_perforated_foam.jl` | perforated metal foam: straight holes through a closed-cell foam, with and without windows |
| `27_graded_foam.jl` | graded metal foam: pore size growing along the free axis, statistics by slice, windows |
| `28_graded_porosity.jl` | graded porosity with a wall per pore and graded windows |
| `29_elongated_pores.jl` | elongated pores with uniform walls, alone and graded with windows |

Run them with `julia --project=. examples/01_bcc_spheres.jl` from the repository root.
