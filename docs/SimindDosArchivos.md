# SIMIND dos archivos (module of SimindFantoma, version 0.4)

3D Slicer module (category *Nuclear Medicine*) that writes a density map (`.dmi`) and a source
map (`.smi`) for the [SIMIND](https://www.msf.lu.se/en/research/simind-monte-carlo-program)
Monte Carlo program, from a CT and a reviewed segmentation (for example, TotalSegmentator).
Both files are int16 little-endian, without header, on the native grid of the CT (no resampling;
anisotropic voxels are kept). For teaching and research only; not for clinical use.

## Use

1. Load the CT and the segmentation. Choose them in the module, then an output folder and a name.
   The table `tabla_slicer_zubal_v4.csv` (segment name → class code) is proposed by default.
   The SIMIND `.zub` file is optional: without it, the class names come from the `nombre_zub`
   column of the table.
2. **1. Revisar la asignación** shows one row per class plus one for the rest of the body.
   A segment that needs its own activity (for example a lesion) is typed in the box
   *Segmentos con actividad propia* and the assignment is reviewed again.
3. In the table, give each structure a *Tipo*: `relativo` (value per voxel) or `absoluto`
   (concentration in Bq/mL, kBq/mL or MBq/mL, or total activity of the structure in Bq, kBq or MBq).
   What stays at 0 does not emit. Profiles can be saved and loaded as CSV.
4. Set the total activity (SIMIND index 25), decide whether to remove the couch and foreign objects
   (off by default: the `.dmi` keeps the whole CT), and press **2. Generar .dmi y .smi**.
5. **2b. Regenerar solo el .smi** reuses the density map and the structure map of the last
   generation to write a `.smi` with another activity distribution (about a second, instead of
   recomputing the body mask). It writes `.smi` and reports under a new name; use the `.dmi` of
   the original generation in SIMIND.

Files written (never overwriting): `.dmi`, `.smi`, `_informe.txt`, `_estructuras.csv`,
`_actividad.csv` (the profile used, reloadable) and `_datos.json` (HU→density curve, body mask,
assignment, SHA-256).

## Activity rule (convention of this module)

Each absolute structure fixes its own activity. What remains of the total is shared among the
relative structures in proportion to value × volume; if all are absolute, the total is their sum.
SIMIND does not distribute activity among structures with `.dmi`/`.smi` files: it only uses the
voxel values of the `.smi`, so the per-structure activity is recorded in the module report.
With a `.zub` file, SIMIND V9.1 beta (Windows build of 2026-12-15) behaved differently:
with `activity_units=-2` as first line, every positive value is an absolute concentration in
kBq/mL, negative values are dropped and total-activity units are rejected.

## Parameters for SIMIND

The report lists them for each case: indices 14 and 15 = −1 (density and source from files),
31 (in-plane pixel, cm), 5 and 2 (half axial length), 34 and 33 (number of slices, first slice),
78/79 and 81/82 (matrix), 25 (total activity, MBq), switches `/FD:` (density), `/FS:` (source)
and `/NN:1`. With `/NN:1` the sum of all `.smi` values is the number of histories per projection.
With MPI add `/MP` (without it every process repeats the whole job); projections divided by
processes must be an integer.

## Validation (SIMIND V9.1 beta)

Two water blocks (16³ voxels of 4 mm, activity 3:1 in SPECT with 64 projections):
- the files run in SIMIND; histories per projection equal the sum of the `.smi`;
- the counts ratio between the blocks is 0.334 (expected 0.333);
- positions and laterality in the projections match the Zubal-code reference
  (rotation radii 9.66 and 8.44 cm against 9.62 and 8.49 cm expected);
- sensitivity differs by about 1.1 % from the Zubal route in SPECT (not yet explained);
- a real CT (512 × 512 × 130, 76 segments): the `.dmi` reproduces the one made with the previous
  script, and the generated files run in SIMIND.

## Not included yet

Replacing the density of a segment by a fixed value; resampling.

## Tests

`tests/dos_archivos/` (`python -m pytest tests/dos_archivos`) tests the activity calculation and
the file writing without Slicer. `crear_prueba_bloques*.py` generate the two-block test.
