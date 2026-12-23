# SimindFantoma — Zubal-style voxel phantoms for SIMIND from a patient CT

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24990446.svg)](https://doi.org/10.5281/zenodo.24990446)

A 3D Slicer scripted module that builds an 8-bit, Zubal-style voxelized phantom for the
[SIMIND](https://www.msf.lu.se/en/research/simind-monte-carlo-program) Monte Carlo program
from a patient CT and a reviewed segmentation (for example, one made with TotalSegmentator).

**Status: version 0.3.** The extension has two modules. **SIMIND Fantoma** (0.2) generates the
single-file phantom (`.dat` + `.zub`). **SIMIND dos archivos** (0.4) generates separate density
and activity maps (`.dmi` / `.smi`), see [`docs/SimindDosArchivos.md`](docs/SimindDosArchivos.md).
For teaching and research only; not for clinical use. The generated phantom should always be
checked visually before use (the module says so in its own report).

Developed by the ESCUDO group (*Estudios por Simulación para CUantificación y DOsimetría*),
Facultad de Ciencias Exactas, UNLP, for the postgraduate courses on internal dosimetry.
Developed with 3D Slicer 5.13.0; tested on macOS and Windows.

## What it does

1. You choose a CT, a segmentation, a SIMIND `.zub` table and a CSV table that maps segment
   names to `.zub` codes.
2. **Review the assignment** shows, in painting order, which segment goes to which code
   (with its density and activity), and which segments were skipped.
3. **Generate the phantom** writes the files below and adds a label map to the Slicer scene
   (in the CT geometry) for visual control.

Output files (written next to each other, never overwriting existing files):

| File | Content |
|---|---|
| `<name>.dat` | uint8 volume, no header (slices S→I, rows A→P, columns R→L) |
| `<name>.zub` | SIMIND code table for this phantom (activities set to 0 if the option is checked) |
| `<name>_informe.csv` | per-code report: voxels, volume (cm³), density, activity |
| `<name>_datos.json` | matrix size, voxel size, orientation, IJK→RAS matrix, SHA-256 of the `.dat`, assignment, overlaps |

## Installation

*From the Extensions Manager (once the extension is accepted in the Slicer catalog):* search for
**SimindFantoma** and install it. Otherwise, install it manually:

1. Install 3D Slicer and, for the segmentation, the *TotalSegmentator* extension.
2. Download this repository (or the release zip) and unzip it.
3. In Slicer: `Edit > Application Settings > Modules > Additional module paths`, add the
   folder `SimindFantoma` (the one that contains `SimindFantoma.py`), and restart Slicer.
4. The module appears as **SIMIND Fantoma**, category *Nuclear Medicine*.

## Use

1. Load the CT and the (reviewed) segmentation.
2. Select the CT and the segmentation. The bundled `phantom_corregido.zub` and
   `tabla_slicer_zubal_v3.csv` (in `SimindFantoma/Resources/`) are proposed by default;
   you can choose your own instead. Then choose an output folder and a name.
3. Click **1. Revisar la asignación**, read the summary, then **2. Generar el fantoma**.

Segmentation made with the TotalSegmentator extension (task `total`), then open the module
from `Nuclear Medicine > SIMIND Fantoma` and fill in the fields:

![Module inputs](docs/img/01_entradas.png)

After **2. Generar el fantoma**, the window reports the matrix size, voxel size and the other
data you need to configure the phantom in SIMIND, and the label map is added to the scene for a
visual check:

![Phantom generated](docs/img/02_fantoma_generado.png)

If a segment has no row in the table (and the "omit" box is unticked), nothing is written:

![Missing segment](docs/img/03_segmento_faltante.png)

### The CSV table

Columns: `segmento;codigo;prioridad;densidad;actividad;nombre_zub;estado;nota`.

- `segmento`: segment name as it appears in Slicer (case and underscores are ignored).
  A segment that is not in the table stops the process and is reported.
- `codigo`: `.zub` code (1–255), or `omitir` to leave the segment out.
- `prioridad`: painting order; lower values are painted first and higher values overwrite them.
  Ties follow the order of the segments in Slicer. Default 10.
- `densidad`, `actividad`: only needed for codes that are not in the `.zub`.
- `estado`, `nota`: free comments. `diccionario` = code taken directly from the `.zub`;
  `analogia` = extended by analogy with similar structures; `pospuesto` = left out on purpose
  for a later version. Rows marked `revisar` are **provisional decisions** (cyst, pulmonary
  vein, scapulae, clavicles, upper jawbone, deep back muscles, costal cartilage, liver lesion,
  face, head, bleeding, brain aneurysm): please review them for your own use.

**Coverage (version 0.2).** The table covers all 117 structures of the TotalSegmentator `total`
task (CT), plus some from other tasks: the head and neck structures that have a code in
Section 1 of the `.zub` (cerebellum, tongue, pharynx, mandible, teeth, sinuses, eyeballs) and
a few vessels. Fine brain structures (ventricles, thalamus, caudate, putamen, hippocampus...)
are not painted yet: they only exist in Section 2 of the `.zub` and need activity values chosen
by the user. Many other TotalSegmentator tasks (MR, hands/feet, head muscles, individual teeth,
etc.) are not in the table yet. Small structures (lens, optic nerve, teeth) may occupy one or
two voxels or vanish, depending on the voxel size of the CT.

### What to do if a segment is missing from the table

The module stops and lists every segment that has no row. You have two options:

1. **Add a row** to the CSV for each one: the name exactly as listed, the `.zub` code (1-255) or
   `omitir`, and priority 10 (copy it from a similar row). The module also writes
   `<name>_filas_faltantes.csv` in the output folder, with the rows ready to complete.
   Keep the Section 1 code list of the `.zub` at hand; if you use a code that is not in it, fill
   in `densidad` and `actividad`.
2. Tick **Omit segments that are not in the table** (off by default). Those segments are not
   painted and their voxels get code 0; they are listed in the summary and in `_datos.json`.
   Not recommended for a final phantom.

All voxels that are not segmented get code 0 (outside the phantom), including those inside the body.

## Modules

- **SIMIND Fantoma** (category *Nuclear Medicine*): builds the voxel phantom (`.dat` + `.zub`)
  from a CT and a segmentation, with a review step and a per-code report.
- **SIMIND dos archivos** (category *Nuclear Medicine*): builds the density map (`.dmi`) and the
  source map (`.smi`), both 16-bit, on the native grid of the CT. The activity of each structure
  is set in a table (relative or absolute, several units); the `.smi` can be regenerated with
  another activity distribution without recomputing the `.dmi`. Details, parameters for SIMIND
  and the validation done: [`docs/SimindDosArchivos.md`](docs/SimindDosArchivos.md).

## License

MIT (see `LICENSE`). Third-party data are covered in *Credits and data* below.

## Credits and data

- `phantom_corregido.zub` is a corrected version of the Section 1 code table distributed with
  SIMIND (M. Ljungberg, Lund University), which is based on the Zubal voxel phantom
  (I. G. Zubal et al.). It is redistributed within this extension with the permission of
  M. Ljungberg. Please cite SIMIND and the Zubal phantom accordingly.
- The code of this module is released under the MIT license (see `LICENSE`). The license does
  not apply to third-party data such as the `.zub` table.

## How to cite

Please cite the archived release on Zenodo.

- This version (v0.2.0): <https://doi.org/10.5281/zenodo.24990447>
- All versions (always resolves to the latest): <https://doi.org/10.5281/zenodo.24990446>

> Illanes, L. H., & Chain, C. Y. (2026). *SimindFantoma: Zubal-style voxel phantoms for SIMIND from a patient CT (3D Slicer module)* (Version v0.2.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24990447

GitHub's *Cite this repository* button uses `CITATION.cff`.

---

# Español

**SimindFantoma** es un módulo de 3D Slicer que genera un fantoma voxelizado de 8 bits "con
lógica Zubal" para SIMIND, a partir de una CT y una segmentación revisada (por ejemplo, de
TotalSegmentator). Versión 0.2, primera versión pública. Genera el fantoma de un solo archivo
(`.dat` + `.zub`); los mapas separados de densidad y actividad (`.dmi` / `.smi`) están en
desarrollo. Uso docente y de investigación, no clínico. Revise siempre el fantoma generado.

**Instalación:** en Slicer, `Edit > Application Settings > Modules > Additional module paths`,
agregue la carpeta `SimindFantoma` (la que contiene `SimindFantoma.py`) y reinicie Slicer.
El módulo aparece como **SIMIND Fantoma**, categoría *Nuclear Medicine*.

**Uso:** elija la CT y la segmentación; el `.zub` y la tabla CSV incluidos (en
`SimindFantoma/Resources/`) se proponen por defecto. Elija la carpeta de salida y un nombre; pulse **1. Revisar la asignación** y luego
**2. Generar el fantoma**. No se sobrescriben archivos existentes. Capturas de pantalla: ver la sección *Use* más arriba. Las filas de la tabla con
estado `revisar` son decisiones provisorias. Los vóxeles sin segmentar quedan con código 0.

**Cobertura:** la tabla incluye las 117 estructuras de la tarea `total` de TotalSegmentator (CT)
y algunas de cabeza y cuello con código en la Sección 1 del `.zub`. Las estructuras finas del
cerebro (ventrículos, tálamo, caudado, putamen, hipocampo...) quedan para una versión posterior.

**Si falta un segmento en la tabla:** el módulo se detiene y lista los segmentos sin fila.
Agregue una fila por segmento (nombre exacto, código del `.zub` u `omitir`, prioridad 10); en la
carpeta de salida queda `<nombre>_filas_faltantes.csv` con las filas listas para completar.
También puede marcar *Omitir segmentos que no figuran en la tabla* (desactivado por defecto):
no se pintan, quedan en 0 y se informan en el resumen y en `_datos.json`.

**Créditos:** `phantom_corregido.zub` es una versión corregida de la tabla de códigos de la
Sección 1 distribuida con SIMIND (M. Ljungberg, Universidad de Lund), basada en el fantoma
voxelizado de Zubal (I. G. Zubal et al.). Se redistribuye dentro de esta extensión con
autorización de M. Ljungberg. Cite SIMIND y el fantoma de Zubal según corresponda.

**Cómo citar:** DOI de todas las versiones: https://doi.org/10.5281/zenodo.24990446 (la versión v0.2.0: https://doi.org/10.5281/zenodo.24990447).

Desarrollado por el grupo ESCUDO (Estudios por Simulación para CUantificación y DOsimetría),
Facultad de Ciencias Exactas, UNLP, para los cursos de posgrado de Dosimetría Interna.
