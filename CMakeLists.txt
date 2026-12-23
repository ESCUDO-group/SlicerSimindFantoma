cmake_minimum_required(VERSION 3.16.3...3.19.7 FATAL_ERROR)

project(SimindFantoma)

#-----------------------------------------------------------------------------
# Extension meta-information
set(EXTENSION_HOMEPAGE "https://github.com/ESCUDO-group/SlicerSimindFantoma")
set(EXTENSION_CATEGORY "Nuclear Medicine")
set(EXTENSION_CONTRIBUTORS "Luis Hector Illanes (Facultad de Ciencias Exactas, UNLP), Cecilia Yamil Chain (Facultad de Ciencias Exactas, UNLP; CONICET)")
set(EXTENSION_DESCRIPTION "Builds voxelized phantoms for the SIMIND Monte Carlo program from a patient CT and its segmentation (for example, one made with TotalSegmentator): a Zubal-style 8-bit phantom (SIMIND Fantoma module) or separate density and activity maps, .dmi and .smi (SIMIND dos archivos module). For teaching and research only; not for clinical use.")
set(EXTENSION_ICONURL "https://raw.githubusercontent.com/ESCUDO-group/SlicerSimindFantoma/main/SimindFantoma.png")
set(EXTENSION_SCREENSHOTURLS "https://raw.githubusercontent.com/ESCUDO-group/SlicerSimindFantoma/main/docs/img/02_fantoma_generado.png https://raw.githubusercontent.com/ESCUDO-group/SlicerSimindFantoma/main/docs/img/01_entradas.png")
set(EXTENSION_DEPENDS "NA") # Specified as a list or "NA" if no dependencies

#-----------------------------------------------------------------------------
# Extension dependencies
find_package(Slicer REQUIRED)
include(${Slicer_USE_FILE})

#-----------------------------------------------------------------------------
# Extension modules
add_subdirectory(SimindFantoma)
add_subdirectory(SimindDosArchivos)
## NEXT_MODULE

#-----------------------------------------------------------------------------
include(${Slicer_EXTENSION_GENERATE_CONFIG})
include(${Slicer_EXTENSION_CPACK})
