"""SIMIND dos archivos 0.4: .dmi (densidad) y .smi (fuente) de 16 bits desde una CT
y una segmentación revisada. Uso docente y de investigación. No es un producto para uso clínico.

Etapa 2 de SimindFantoma. Cada paso es visible: la máscara del cuerpo, las piezas descartadas,
la actividad por estructura y los parámetros de SIMIND quedan en el informe.
"""
import os

import numpy as np
import qt
import ctk
import vtk
import slicer
from slicer.ScriptedLoadableModule import (ScriptedLoadableModule,
                                           ScriptedLoadableModuleLogic,
                                           ScriptedLoadableModuleWidget)

try:
    from scipy import ndimage  # noqa: F401  (la máscara del cuerpo la necesita)
except ImportError:
    slicer.util.pip_install("scipy")

from SimindDosLib import nucleo, densidad, dosarchivos as da

VERSION = "0.4.0"
COLUMNAS = ["Estructura", "Segmentos", "Tipo", "Valor", "Unidad"]


class SimindDosArchivos(ScriptedLoadableModule):
    def __init__(self, parent):
        super().__init__(parent)
        parent.title = "SIMIND dos archivos"
        parent.categories = ["Nuclear Medicine"]
        parent.dependencies = []
        parent.contributors = ["Luis Hector Illanes https://orcid.org/0000-0003-1432-7752  y Cecilia Yamil Chain https://orcid.org/0000-0002-8234-0556"]
        parent.helpText = ("Genera el mapa de densidad (.dmi) y el de fuente (.smi), ambos int16, "
                           "para SIMIND, desde una CT y una segmentación revisada. "
                           "Permite configurar los valores de Actividad, en concentraciones relativa y absoluta y diferentes unidades. "
                           "Uso docente y de investigación.")
        parent.acknowledgementText =  "Desarrollado para los Cursos de Posgrado de Dosimetría Interna de Radiofármacos (Facultad de Ciencias Exactas - UNLP- República Argentina)"


class SimindDosArchivosWidget(ScriptedLoadableModuleWidget):
    def setup(self):
        super().setup()
        self.preparado = None
        self.estado = None     # resultado de la última generación (para regenerar solo el .smi)
        formulario = qt.QFormLayout()
        self.layout.addLayout(formulario)

        self.ct = self._selector(["vtkMRMLScalarVolumeNode"])
        self.segmentacion = self._selector(["vtkMRMLSegmentationNode"])
        self.zub = self._ruta(["SIMIND (*.zub)"])
        self.zub.toolTip = ("Opcional. Solo aporta los nombres de las clases (códigos). Sin .zub, el "
                            "nombre sale de la columna nombre_zub de la tabla o, si falta, del segmento.")
        self.tabla = self._ruta(["Tabla (*.csv)"])
        # Tabla incluida con el módulo (Resources/), propuesta por defecto
        ruta_tabla = self.resourcePath("tabla_slicer_zubal_v4.csv")
        if os.path.isfile(ruta_tabla):
            self.tabla.currentPath = ruta_tabla
        self.curva = self._ruta(["Curva HU-densidad (*.csv)"])
        self.curva.toolTip = "Opcional. Columnas hu,rho. Vacío = curva genérica de 120 kVp."
        self.carpeta = ctk.ctkDirectoryButton()
        self.nombre = qt.QLineEdit("fantoma_paciente")
        for etiqueta, control in (("CT", self.ct), ("Segmentación", self.segmentacion),
                                  ("Archivo .zub (opcional)", self.zub), ("Tabla por nombres", self.tabla),
                                  ("Curva HU a densidad", self.curva),
                                  ("Carpeta de salida", self.carpeta),
                                  ("Nombre de salida", self.nombre)):
            formulario.addRow(etiqueta, control)

        self.total = qt.QDoubleSpinBox()
        self.total.setDecimals(4)
        self.total.setRange(0.0, 1.0e6)
        self.total.setValue(1.0)
        self.total.suffix = " MBq"
        self.total.toolTip = ("Índice 25 de SIMIND. Si hay estructuras de tipo relativo, reciben "
                              "lo que queda después de las absolutas.")
        formulario.addRow("Actividad total", self.total)

        self.tolerancia = qt.QDoubleSpinBox()
        self.tolerancia.setRange(0.1, 20.0)
        self.tolerancia.setValue(2.5)
        self.tolerancia.suffix = " %"
        self.tolerancia.toolTip = ("Error de redondeo admitido en la actividad de cada estructura "
                                   "cuando hay que escalar las etiquetas. Menos error = etiquetas "
                                   "más grandes = más historias por proyección.")
        formulario.addRow("Tolerancia de redondeo", self.tolerancia)

        self.excepciones = qt.QLineEdit()
        self.excepciones.toolTip = ("Segmentos (por nombre, separados por coma) que tienen actividad "
                                    "propia en vez de la de su clase. Ejemplo: lesion")
        formulario.addRow("Segmentos con actividad propia", self.excepciones)

        self.camilla = qt.QCheckBox("Quitar camilla y objetos ajenos")
        self.camilla.checked = False
        self.camilla.toolTip = ("Desactivada: el .dmi conserva la CT completa. Activada: lo que queda "
                                "fuera del cuerpo pasa a aire en el .dmi y no emite en el .smi. "
                                "La máscara se calcula y se muestra en cualquier caso.")
        formulario.addRow("Camilla", self.camilla)

        revisar = qt.QPushButton("1. Revisar la asignación")
        revisar.connect("clicked()", self._revisar)
        self.layout.addWidget(revisar)

        self.grilla = qt.QTableWidget(0, len(COLUMNAS))
        self.grilla.setHorizontalHeaderLabels(COLUMNAS)
        self.grilla.setMinimumHeight(260)
        self.grilla.horizontalHeader().setStretchLastSection(True)
        self.layout.addWidget(self.grilla)

        fila_perfil = qt.QHBoxLayout()
        guardar = qt.QPushButton("Guardar perfil de actividad...")
        cargar = qt.QPushButton("Cargar perfil de actividad...")
        guardar.connect("clicked()", self._guardar_perfil)
        cargar.connect("clicked()", self._cargar_perfil)
        fila_perfil.addWidget(guardar)
        fila_perfil.addWidget(cargar)
        self.layout.addLayout(fila_perfil)

        generar = qt.QPushButton("2. Generar .dmi y .smi")
        generar.connect("clicked()", self._generar)
        solo = qt.QPushButton("2b. Regenerar solo el .smi (con otra distribución de actividad)")
        solo.toolTip = ("Reutiliza el mapa de estructuras y el .dmi de la última generación (no se "
                        "repite la máscara del cuerpo). Escribe .smi e informes con otro nombre; "
                        "para SIMIND se usa el .dmi de la generación original.")
        solo.connect("clicked()", self._solo_smi)
        self.informe = qt.QPlainTextEdit()
        self.informe.setReadOnly(True)
        self.informe.setMinimumHeight(320)
        self.layout.addWidget(generar)
        self.layout.addWidget(solo)
        self.layout.addWidget(self.informe)
        self.layout.addStretch(1)

    # ---- controles ------------------------------------------------------------------
    def _selector(self, tipos):
        s = slicer.qMRMLNodeComboBox()
        s.nodeTypes = tipos
        s.addEnabled = False
        s.removeEnabled = False
        s.noneEnabled = True
        s.setMRMLScene(slicer.mrmlScene)
        return s

    def _ruta(self, filtros):
        r = ctk.ctkPathLineEdit()
        r.filters = ctk.ctkPathLineEdit.Files
        r.nameFilters = filtros
        return r

    # ---- tabla de actividad ---------------------------------------------------------
    def _llenar_tabla(self, estructuras, previas):
        """Una fila por estructura y una de fondo. Conserva lo ya escrito (por clave)."""
        filas = da.perfil_por_defecto(estructuras)
        self.grilla.setRowCount(len(filas))
        segmentos = {e["clave"]: ", ".join(e["segmentos"]) for e in estructuras}
        segmentos[da.ID_FONDO] = "(vóxeles del cuerpo sin segmento)"
        for r, fila in enumerate(filas):
            fila = dict(fila, **{k: v for k, v in previas.get(fila["objetivo"], {}).items()
                                 if k in ("tipo", "valor", "unidad") and v is not None})
            celda = qt.QTableWidgetItem(fila["nombre"])
            celda.setData(qt.Qt.UserRole, fila["objetivo"])
            celda.setToolTip("Clave: " + fila["objetivo"])
            lista = qt.QTableWidgetItem(segmentos[fila["objetivo"]])
            for item in (celda, lista):
                item.setFlags(item.flags() & ~qt.Qt.ItemIsEditable)
            self.grilla.setItem(r, 0, celda)
            self.grilla.setItem(r, 1, lista)
            tipo = qt.QComboBox()
            tipo.addItems(["relativo", "absoluto"])
            tipo.setCurrentText(fila["tipo"] or "relativo")
            self.grilla.setCellWidget(r, 2, tipo)
            self.grilla.setItem(r, 3, qt.QTableWidgetItem(str(fila["valor"] or "0")))
            unidad = qt.QComboBox()
            unidad.addItems(da.UNIDADES_ABSOLUTAS)
            unidad.setCurrentText(fila["unidad"] or "MBq/mL")
            self.grilla.setCellWidget(r, 4, unidad)
        self.grilla.resizeColumnsToContents()

    def _filas_tabla(self):
        filas = []
        for r in range(self.grilla.rowCount):
            filas.append(dict(
                objetivo=self.grilla.item(r, 0).data(qt.Qt.UserRole),
                nombre=self.grilla.item(r, 0).text(),
                tipo=self.grilla.cellWidget(r, 2).currentText,
                valor=self.grilla.item(r, 3).text().strip(),
                unidad=self.grilla.cellWidget(r, 4).currentText))
        return filas

    def _guardar_perfil(self):
        ruta = qt.QFileDialog.getSaveFileName(None, "Guardar perfil de actividad", "", "CSV (*.csv)")
        if ruta:
            da.escribir_perfil(ruta, self._filas_tabla())

    def _cargar_perfil(self):
        ruta = qt.QFileDialog.getOpenFileName(None, "Cargar perfil de actividad", "", "CSV (*.csv)")
        if not ruta:
            return
        try:
            perfil = da.leer_perfil(ruta)
            usados = 0
            for r in range(self.grilla.rowCount):
                clave = self.grilla.item(r, 0).data(qt.Qt.UserRole)
                if clave in perfil:
                    f = perfil[clave]
                    self.grilla.cellWidget(r, 2).setCurrentText((f.get("tipo") or "relativo").strip())
                    self.grilla.item(r, 3).setText((f.get("valor") or "0").strip())
                    self.grilla.cellWidget(r, 4).setCurrentText((f.get("unidad") or "MBq/mL").strip() or "MBq/mL")
                    usados += 1
            sobran = sorted(set(perfil) - {self.grilla.item(r, 0).data(qt.Qt.UserRole)
                                           for r in range(self.grilla.rowCount)})
            self.informe.setPlainText(f"Perfil cargado: {usados} filas aplicadas."
                                      + (f"\nNo corresponden a esta tabla: {', '.join(sobran)}" if sobran else ""))
        except Exception as e:
            self.informe.setPlainText(f"No se cargó el perfil:\n\n{e}")

    # ---- acciones ---------------------------------------------------------------------
    def _revisar(self):
        self.informe.setPlainText("Procesando...")
        slicer.app.processEvents()
        try:
            seg = self.segmentacion.currentNode()
            if seg is None:
                raise ValueError("Elija la segmentación.")
            previas = {f["objetivo"]: f for f in self._filas_tabla()}
            logica = SimindDosArchivosLogic()
            self.preparado = logica.revisar(seg, self.zub.currentPath, self.tabla.currentPath,
                                            self.excepciones.text)
            self._llenar_tabla(self.preparado["estructuras"], previas)
            self.informe.setPlainText(logica.resumen(self.preparado))
        except Exception as e:
            self.preparado = None
            self.informe.setPlainText(f"NO SE PUDO REVISAR\n\n{e}")
            import traceback
            traceback.print_exc()

    def _generar(self):
        self.informe.setPlainText("Procesando (la máscara del cuerpo tarda unos segundos)...")
        slicer.app.processEvents()
        try:
            ct, seg = self.ct.currentNode(), self.segmentacion.currentNode()
            if ct is None or seg is None:
                raise ValueError("Elija la CT y la segmentación.")
            if self.preparado is None:
                raise ValueError("Primero use '1. Revisar la asignación'.")
            logica = SimindDosArchivosLogic()
            texto = logica.generar(
                ct, seg, self.preparado, self._filas_tabla(), self.total.value,
                self.tolerancia.value / 100.0, self.camilla.checked, self.curva.currentPath,
                self.carpeta.directory, self.nombre.text.strip())
            self.estado = logica.estado
            self.informe.setPlainText(texto)
        except Exception as e:
            self.informe.setPlainText(f"NO SE GENERARON LOS ARCHIVOS\n\n{e}")
            import traceback
            traceback.print_exc()

    def _solo_smi(self):
        self.informe.setPlainText("Procesando...")
        slicer.app.processEvents()
        try:
            if self.estado is None:
                raise ValueError("Primero use '2. Generar .dmi y .smi' (el .smi solo se regenera "
                                 "a partir de una generación hecha en esta sesión).")
            logica = SimindDosArchivosLogic()
            texto = logica.solo_smi(
                self.estado, self.ct.currentNode(), self.segmentacion.currentNode(), self.preparado,
                self._filas_tabla(), self.total.value, self.tolerancia.value / 100.0,
                self.camilla.checked, self.carpeta.directory, self.nombre.text.strip())
            self.informe.setPlainText(texto)
        except Exception as e:
            self.informe.setPlainText(f"NO SE REGENERÓ EL .smi\n\n{e}")
            import traceback
            traceback.print_exc()


class SimindDosArchivosLogic(ScriptedLoadableModuleLogic):
    def revisar(self, nodo_seg, ruta_zub, ruta_tabla, excepciones_texto=""):
        if not os.path.isfile(ruta_tabla):
            raise ValueError("Elija la tabla CSV.")
        if ruta_zub:
            if not os.path.isfile(ruta_zub):
                raise ValueError("El archivo .zub elegido no existe (déjelo vacío para trabajar sin .zub).")
            with open(ruta_zub, encoding="latin-1") as f:
                lineas, entradas, fin = nucleo.leer_zub(f.read())
        else:
            entradas = {}
        seg = nodo_seg.GetSegmentation()
        segmentos = [(sid, seg.GetSegment(sid).GetName()) for sid in seg.GetSegmentIDs()]
        plan, omitidos, usados = nucleo.planificar(
            segmentos, nucleo.leer_tabla(ruta_tabla), entradas, True, exigir_valores=False)
        excepciones = [e.strip() for e in excepciones_texto.split(",") if e.strip()]
        nombres = {nucleo.normalizar(n) for _, n in segmentos}
        ignoradas = [e for e in excepciones if nucleo.normalizar(e) not in nombres]
        if ignoradas:
            raise ValueError("Segmentos con actividad propia que no existen en la segmentación: "
                             + ", ".join(ignoradas))
        estructuras, plan2 = da.definir_estructuras(plan, usados, excepciones)
        return dict(plan=plan, plan2=plan2, omitidos=omitidos, entradas=entradas,
                    estructuras=estructuras)

    def resumen(self, p):
        texto = [f"{len(p['plan'])} segmentos asignados a {len(p['estructuras'])} estructuras.", "",
                 "Complete la tabla (Tipo, Valor, Unidad) y use '2. Generar'.",
                 "  relativo: concentración relativa por vóxel (la etiqueta del .smi es proporcional).",
                 "  absoluto: concentración (Bq/mL, kBq/mL, MBq/mL) o actividad total de la estructura",
                 "            (Bq, kBq, MBq). Mezclar relativas y absolutas es una regla de este módulo.",
                 "Lo que no tenga valor queda en 0.", "",
                 "Omitidos: " + (", ".join(p["omitidos"]) or "ninguno")]
        return "\n".join(texto)

    def _marcas(self, ct, nodo_seg):
        return (ct.GetID(), ct.GetMTime(), nodo_seg.GetID(), nodo_seg.GetMTime())

    def _escribir(self, base, r, forma, voxel, e, filas_tabla, a_total, tolerancia, solo_smi):
        rutas = da.rutas_salida(base, solo_smi)
        texto = da.informe_texto(r, forma, voxel, list(rutas.values()), solo_smi)
        datos = da.datos_json(
            r, forma, voxel, e["curva"][2], e["curva"], e["asignacion"], e["omitidos"], e["vacios"],
            e["superposiciones"], e["m"], VERSION, slicer.app.applicationVersion,
            dict(tolerancia=tolerancia, a_total_pedido_mbq=a_total, solo_smi=solo_smi))
        da.escribir(base, r, texto, datos, filas_tabla, solo_smi)
        return texto

    def generar(self, ct, nodo_seg, p, filas_tabla, a_total, tolerancia, quitar_camilla,
                ruta_curva, carpeta, nombre):
        if not nombre:
            raise ValueError("Escriba un nombre de salida.")
        if ct.GetParentTransformNode() or nodo_seg.GetParentTransformNode():
            raise ValueError("La CT o la segmentación tienen una transformación sin aplicar.")
        base = os.path.join(carpeta, nombre)
        existentes = [r for r in da.rutas_salida(base).values() if os.path.exists(r)]
        if existentes:
            raise ValueError("No se sobrescriben archivos. Ya existen:\n" + "\n".join(existentes))
        curva = densidad.cargar_curva(ruta_curva or None)

        hu = slicer.util.arrayFromVolume(ct)
        forma = hu.shape
        ids, superposiciones, vacios = nucleo.componer(
            forma, p["plan2"],
            lambda sid: slicer.util.arrayFromSegmentBinaryLabelmap(nodo_seg, sid, ct))
        matriz = vtk.vtkMatrix4x4()
        ct.GetIJKToRASMatrix(matriz)
        m = [[matriz.GetElement(r, c) for c in range(4)] for r in range(4)]
        hu_or, voxel = nucleo.orientar(hu, m)
        ids_or, _ = nucleo.orientar(ids, m)

        previo = da.preparar_mapas(hu_or, ids_or, voxel, p["estructuras"], curva, quitar_camilla)
        perfil = {f["objetivo"]: f for f in filas_tabla}
        r = da.asignar_actividad(previo, perfil, a_total, tolerancia)
        e = dict(previo=previo, forma=hu_or.shape, voxel=voxel, m=m, curva=curva,
                 asignacion=[{k: x[k] for k in ("id", "nombre", "codigo", "prioridad")} for x in p["plan2"]],
                 omitidos=p["omitidos"], vacios=vacios, superposiciones=superposiciones,
                 marcas=self._marcas(ct, nodo_seg), quitar_camilla=quitar_camilla,
                 ruta_curva=ruta_curva or "", id_revision=id(p), estructuras=p["estructuras"])
        texto = self._escribir(base, r, hu_or.shape, voxel, e, filas_tabla, a_total, tolerancia, False)
        self.estado = e
        self._mostrar_control(ct, matriz, nombre, r, forma, m)
        return texto

    def solo_smi(self, e, ct, nodo_seg, p, filas_tabla, a_total, tolerancia, quitar_camilla,
                 carpeta, nombre):
        """Regenera .smi (e informes) con otra distribución de actividad, sin recalcular el .dmi
        ni la máscara del cuerpo. Solo vale si nada de lo anterior cambió desde '2. Generar'."""
        if ct is None or nodo_seg is None or p is None:
            raise ValueError("Elija la CT y la segmentación y repita '1. Revisar la asignación'.")
        if self._marcas(ct, nodo_seg) != e["marcas"] or id(p) != e["id_revision"]:
            raise ValueError("La CT, la segmentación o la asignación cambiaron desde la última "
                             "generación. Use '2. Generar .dmi y .smi'.")
        if quitar_camilla != e["quitar_camilla"]:
            raise ValueError("Cambió la opción 'Camilla' desde la última generación. Use '2. Generar'.")
        if not nombre:
            raise ValueError("Escriba un nombre de salida (distinto del de la generación original).")
        base = os.path.join(carpeta, nombre)
        existentes = [r for r in da.rutas_salida(base, True).values() if os.path.exists(r)]
        if existentes:
            raise ValueError("No se sobrescriben archivos. Ya existen:\n" + "\n".join(existentes))
        perfil = {f["objetivo"]: f for f in filas_tabla}
        r = da.asignar_actividad(e["previo"], perfil, a_total, tolerancia)
        return self._escribir(base, r, e["forma"], e["voxel"], e, filas_tabla, a_total, tolerancia, True)

    def _mostrar_control(self, ct, matriz, nombre, r, forma, m):
        """Copias en la geometría de la CT para revisar: estructuras, y cuerpo/descartado."""
        indice = np.arange(int(np.prod(forma)), dtype=np.int64).reshape(forma)
        indice_or, _ = nucleo.orientar(indice, m)

        def a_geometria_ct(arreglo_or, dtype):
            nativo = np.zeros(int(np.prod(forma)), dtype=dtype)
            nativo[indice_or.ravel()] = arreglo_or.ravel()
            return nativo.reshape(forma)

        cuerpo = a_geometria_ct(r["mascara"].astype(np.uint8) + 2 * r["descartado"].astype(np.uint8),
                                np.uint8)
        estructuras = a_geometria_ct(r["ids"], np.uint8)
        nodos = []
        for sufijo, arreglo in (("_estructuras", estructuras), ("_cuerpo_1_y_descartado_2", cuerpo)):
            nodo = slicer.mrmlScene.AddNewNodeByClass(
                "vtkMRMLLabelMapVolumeNode", slicer.mrmlScene.GenerateUniqueName(nombre + sufijo))
            slicer.util.updateVolumeFromArray(nodo, arreglo)
            nodo.SetIJKToRASMatrix(matriz)
            nodo.CreateDefaultDisplayNodes()
            nodos.append(nodo)
        slicer.util.setSliceViewerLayers(background=ct, label=nodos[1], labelOpacity=0.5)
