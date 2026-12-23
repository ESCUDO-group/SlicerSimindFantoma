#-----------------------------------------------------------------------------
set(MODULE_NAME SimindDosArchivos)

#-----------------------------------------------------------------------------
set(MODULE_PYTHON_SCRIPTS
  ${MODULE_NAME}.py
  SimindDosLib/__init__.py
  SimindDosLib/actividad.py
  SimindDosLib/cuerpo.py
  SimindDosLib/densidad.py
  SimindDosLib/dosarchivos.py
  SimindDosLib/nucleo.py
  )

set(MODULE_PYTHON_RESOURCES
  Resources/Icons/${MODULE_NAME}.png
  Resources/tabla_slicer_zubal_v4.csv
  )

#-----------------------------------------------------------------------------
slicerMacroBuildScriptedModule(
  NAME ${MODULE_NAME}
  SCRIPTS ${MODULE_PYTHON_SCRIPTS}
  RESOURCES ${MODULE_PYTHON_RESOURCES}
  )
