# PhysiSpatial Prism sample project

Planar wall geometry: original cells_prisma.csv inside an ECM tube (ecm_prisma.tsv) that is open towards the drug source plate at x = 510 micron. The domain is centred on the tube in y and z, and prisma_tube_sources.tsv covers exactly the tube interior (100 voxels). BM0 main.cpp differs from BM1/BM2: population selection loads the correct original main, not just an XML.

## Standard PhysiBoSS workflow (from distribution root)

```bash
make physispatial-prism POPULATION=BM0
make -j2 ARCH=x86-64
mkdir output_0  # Must be NEW; otherwise choose a new save/folder in the XML.
./physispatial_prism config/PhysiCell_settings.xml
```

The last command executes the ORIGINAL long horizon, not a cheap test. Prefer the safe preparation/smoke commands in the root README. To change population, reload with POPULATION=BM1 or BM2 and rebuild. D/C changes in the active XML require no recompile. Do not simply change cell_type IDs: historical projects use ID0 for each selected BM population, and files named norm_0.cfg contain different population-specific values.

## Original defaults

- BM0: D=500, C=1e-09, drug activation=35000min, initial cells=1216, sphere radius=None, prescribed source voxels=99.
- BM1: D=500, C=1e-09, drug activation=35000min, initial cells=1216, sphere radius=None, prescribed source voxels=99.
- BM2: D=500, C=1e-09, drug activation=35000min, initial cells=1216, sphere radius=None, prescribed source voxels=99.

## Centred domain (changed from the original)

The original domain spanned -180 to 180 micron in y and z, so the tube (ECM walls at y, z = -90 and 130 micron) was 20 micron off-centre: 40 micron to the border on the +y, +z sides and 80 micron on the -y, -z sides. The drug has no-flux borders, so it piled up in the narrow gap and the tissue front tilted by 6 to 12 micron across the tube. The default domain now spans -160 to 200 micron in y and z (60 micron between the walls and the border on every side). Cells, tube and source plate keep their positions in micron; only the voxel indices change, so the ECM indices j and k are one lower than in the original file. The source plate is prisma_tube_sources.tsv. The original prisma_wall_drug_2.tsv is kept unchanged but unused: it has no header, so its reader skips the first voxel and uses 99, and it was centred on the original domain rather than on the tube. The original geometry is available at the git tag prisma-dominio-descentrado. The voxel TSV files have a header line and no trailing newline: the C++ reader always skips the first line, and with a trailing newline it reads the last line twice.

config/BM0..BM2/PhysiCell_settings.xml contain population-matched configurations; *.original.xml preserve original bytes and historical paths for provenance only. Besides resource paths, the only change from the original XMLs is the centred domain (y_min, y_max, z_min, z_max) and the source plate file. BND/CFG/cell file contents are unchanged. profiles/BM*/main.cpp preserve each population's exact original main. Source TSV numbers are voxel indices, not physical coordinates.

D: microenvironment_setup/variable[@name='drug_A']/physical_parameter_set/diffusion_coefficient (micron²/min). C: user_parameters/drug_conc (original numerical units; unit labels are unresolved). Drug is initially inactive at sources; time_remove_o2 governs its original scheduled activation. Zero early drug field does not imply the concentration setting was ignored.

Do not infer long-time validation from a source-only probe.
