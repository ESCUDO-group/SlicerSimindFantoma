"""SimindFantoma 0.2: Crea un fantoma de 8 bits 'con lógica Zubal' desde una segmentación.

Uso docente y de investigación. No es un producto para uso clínico.
"""
import csv
import hashlib
import json
import os

import numpy as np
import qt
import ctk
import vtk
import slicer
from slicer.ScriptedLoadableModule import (ScriptedLoadableModule,
                                           ScriptedLoadableModuleLogic,
                                           ScriptedLoadableModuleWidget)

from SimindFantomaLib import nucleo

VERSION = "0.2"


class SimindFantoma(ScriptedLoadableModule):
    def __init__(self, parent):
        super().__init__(parent)
        parent.title = "SIMIND Fantoma"
        parent.categories = ["Nuclear Medicine"]
        parent.dependencies = []
        parent.contributors = ["Luis Hector Illanes https://orcid.org/0000-0003-1432-7752  y Cecilia Yamil Chain https://orcid.org/0000-0002-8234-0556"]
        parent.helpText = ("Genera un fantoma de 8 bits para SIMIND a partir de una CT "
                           "y una segmentación revisada. Uso exclusivo en docencia e investigación.")
        parent.acknowledgementText = "Desarrollado para los Cursos de Posgrado de Dosimetría Interna (Facultad de Ciencias Exactas - UNLP- República Argentina)"


class SimindFantomaWidget(ScriptedLoadableModuleWidget):
    def setup(self):
        super().setup()
        formulario = qt.QFormLayout()
        self.layout.addLayout(formulario)

        self.ct = self._selector(["vtkMRMLScalarVolumeNode"])
        self.segmentacion = self._selector(["vtkMRMLSegmentationNode"])
        self.zub = self._ruta(["SIMIND (*.zub)"])
        self.tabla = self._ruta(["Tabla (*.csv)"])
        # Tablas incluidas con el módulo (Resources/), propuestas por defecto
        for control, archivo in ((self.zub, "phantom_corregido.zub"),
                                 (self.tabla, "tabla_slicer_zubal_v3.csv")):
            ruta = self.resourcePath(archivo)
            if os.path.isfile(ruta):
                control.currentPath = ruta
        self.carpeta = ctk.ctkDirectoryButton()
        self.nombre = qt.QLineEdit("fantoma_paciente")
        for etiqueta, control in (("CT", self.ct), ("Segmentación", self.segmentacion),
                                  ("Archivo .zub", self.zub), ("Tabla por nombres", self.tabla),
                                  ("Carpeta de salida", self.carpeta),
                                  ("Nombre de salida", self.nombre)):
            formulario.addRow(etiqueta, control)
        self.cero = qt.QCheckBox("Poner en 0 las actividades del .zub")
        self.cero.checked = True
        self.cero.toolTip = ("Afecta a la copia de salida (Section 1). "
                             "La columna 'actividad' de la tabla, si tiene valor, prevalece.")
        formulario.addRow("Actividad", self.cero)
        self.sin_tabla = qt.QCheckBox("Omitir segmentos que no figuran en la tabla")
        self.sin_tabla.checked = False
        self.sin_tabla.toolTip = ("No recomendado: esos segmentos no se pintan y quedan con código 0. "
                                  "Se informan en el resumen y en el archivo _datos.json. "
                                  "Lo correcto es agregarlos a la tabla.")
        formulario.addRow("Segmentos sin fila", self.sin_tabla)

        revisar = qt.QPushButton("1. Revisar la asignación")
        generar = qt.QPushButton("2. Generar el fantoma")
        self.informe = qt.QPlainTextEdit()
        self.informe.setReadOnly(True)
        self.informe.setMinimumHeight(300)
        for w in (revisar, generar, self.informe):
            self.layout.addWidget(w)
        revisar.connect("clicked()", lambda: self._ejecutar(False))
        generar.connect("clicked()", lambda: self._ejecutar(True))
        self.layout.addStretch(1)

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

    def _ejecutar(self, exportar):
        self.informe.setPlainText("Procesando...")
        slicer.app.processEvents()
        try:
            ct = self.ct.currentNode()
            seg = self.segmentacion.currentNode()
            if ct is None or seg is None:
                raise ValueError("Elija la CT y la segmentación.")
            logica = SimindFantomaLogic()
            preparado = logica.revisar(seg, self.zub.currentPath, self.tabla.currentPath,
                                       self.cero.checked, self.sin_tabla.checked)
            if exportar:
                texto = logica.generar(ct, seg, preparado, self.carpeta.directory,
                                       self.nombre.text.strip())
            else:
                texto = logica.resumen(preparado)
            self.informe.setPlainText(texto)
        except nucleo.SegmentosFaltantes as e:
            aviso = self._guardar_faltantes(e.faltantes)
            self.informe.setPlainText(f"NO SE GENERÓ EL FANTOMA\n\n{e}\n\n{aviso}")
        except Exception as e:
            self.informe.setPlainText(f"NO SE GENERÓ EL FANTOMA\n\n{e}")
            import traceback
            traceback.print_exc()


    def _guardar_faltantes(self, faltantes):
        """Escribe <nombre>_filas_faltantes.csv en la carpeta de salida, sin sobrescribir."""
        try:
            base = os.path.join(self.carpeta.directory,
                                (self.nombre.text.strip() or "fantoma") + "_filas_faltantes")
            ruta, n = base + ".csv", 1
            while os.path.exists(ruta):
                n += 1
                ruta = f"{base}_{n}.csv"
            with open(ruta, "w", encoding="utf-8-sig", newline="") as f:
                f.write(nucleo.filas_faltantes_csv(faltantes))
            return ("Se guardó un archivo con estas filas para completar (falta el código):\n" + ruta)
        except Exception as err:
            return f"No se pudo escribir el archivo de filas faltantes: {err}"


class SimindFantomaLogic(ScriptedLoadableModuleLogic):
    def revisar(self, nodo_seg, ruta_zub, ruta_tabla, actividad_cero=True, omitir_no_listados=False):
        if not os.path.isfile(ruta_zub) or not os.path.isfile(ruta_tabla):
            raise ValueError("Elija el archivo .zub y la tabla CSV.")
        with open(ruta_zub, encoding="latin-1") as f:
            lineas, entradas, fin = nucleo.leer_zub(f.read())
        seg = nodo_seg.GetSegmentation()
        segmentos = [(sid, seg.GetSegment(sid).GetName()) for sid in seg.GetSegmentIDs()]
        plan, omitidos, usados, no_listados = nucleo.planificar(
            segmentos, nucleo.leer_tabla(ruta_tabla), entradas, actividad_cero,
            omitir_no_listados)
        return dict(lineas=lineas, entradas=entradas, fin=fin, plan=plan,
                    omitidos=omitidos, no_listados=no_listados, usados=usados, actividad_cero=actividad_cero, zub=ruta_zub, tabla=ruta_tabla)

    def resumen(self, p):
        texto = ["ASIGNACIÓN (en orden de pintado; lo posterior sobrescribe)", ""]
        for paso in p["plan"]:
            u = p["usados"][paso["codigo"]]
            texto.append(f"{paso['prioridad']:>3}  {paso['nombre']} -> {paso['codigo']} "
                         f"{u['nombre']} (dens {u['densidad']}, act {u['actividad']})"
                         + ("  [NUEVA]" if u["nueva"] else ""))
        texto += ["", "Omitidos: " + (", ".join(p["omitidos"]) or "ninguno")]
        if p["no_listados"]:
            texto += ["", "ATENCIÓN - SEGMENTOS SIN FILA EN LA TABLA, NO SE PINTAN (código 0):",
                      ", ".join(p["no_listados"])]
        return "\n".join(texto)

    def generar(self, ct, nodo_seg, p, carpeta, nombre):
        if not nombre:
            raise ValueError("Escriba un nombre de salida.")
        if ct.GetParentTransformNode() or nodo_seg.GetParentTransformNode():
            raise ValueError("La CT o la segmentación tienen una transformación sin aplicar.")
        base = os.path.join(carpeta, nombre)
        rutas = {k: base + s for k, s in (("dat", ".dat"), ("zub", ".zub"),
                                          ("informe", "_informe.csv"), ("datos", "_datos.json"))}
        existentes = [r for r in rutas.values() if os.path.exists(r)]
        if existentes:
            raise ValueError("No se sobrescriben archivos. Ya existen:\n" + "\n".join(existentes))

        forma = slicer.util.arrayFromVolume(ct).shape
        fantoma, superposiciones, vacios = nucleo.componer(
            forma, p["plan"],
            lambda sid: slicer.util.arrayFromSegmentBinaryLabelmap(nodo_seg, sid, ct))
        matriz = vtk.vtkMatrix4x4()
        ct.GetIJKToRASMatrix(matriz)
        m = [[matriz.GetElement(r, c) for c in range(4)] for r in range(4)]
        salida, voxel = nucleo.orientar(fantoma, m)

        zub = nucleo.escribir_zub(p["lineas"], p["entradas"], p["fin"], p["usados"],
                                  p["actividad_cero"])
        salida.tofile(rutas["dat"])
        with open(rutas["zub"], "w", encoding="latin-1", newline="") as f:
            f.write(zub)

        voxel_cm3 = float(np.prod(voxel)) / 1000.0
        cuenta = np.bincount(salida.ravel(), minlength=256)
        with open(rutas["informe"], "w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f, delimiter=";")
            w.writerow(["codigo", "estructura", "voxeles", "volumen_cm3", "densidad", "actividad"])
            for c in np.flatnonzero(cuenta):
                u = p["usados"].get(int(c), p["entradas"].get(int(c)))
                if p["actividad_cero"] and int(c) not in p["usados"]:
                    u = dict(u, actividad=0)
                w.writerow([int(c), u["nombre"], int(cuenta[c]),
                            f"{cuenta[c] * voxel_cm3:.3f}", u["densidad"], u["actividad"]])

        datos = dict(
            actividades_en_cero=p["actividad_cero"],
            version_modulo=VERSION, version_slicer=slicer.app.applicationVersion,
            matriz_columnas_filas_cortes=[salida.shape[2], salida.shape[1], salida.shape[0]],
            voxel_mm_columna_fila_corte=[voxel[2], voxel[1], voxel[0]],
            tipo="uint8, sin encabezado",
            orden="corte: S->I; fila: A->P; columna: R->L",
            ijk_a_ras_ct=m,
            sha256_dat=hashlib.sha256(salida.tobytes()).hexdigest(),
            asignacion=[{k: x[k] for k in ("id", "nombre", "codigo", "prioridad")}
                        for x in p["plan"]],
            omitidos=p["omitidos"], sin_fila_en_la_tabla_no_pintados=p["no_listados"],
            segmentos_vacios=vacios,
            superposiciones=[dict(tapado=a, queda=b, voxeles=n) for a, b, n in superposiciones])
        with open(rutas["datos"], "w", encoding="utf-8") as f:
            json.dump(datos, f, indent=2, ensure_ascii=False)

        # Copia visible en Slicer, en la geometría de la CT, para control visual
        control = slicer.mrmlScene.AddNewNodeByClass(
            "vtkMRMLLabelMapVolumeNode", slicer.mrmlScene.GenerateUniqueName(nombre + "_control"))
        slicer.util.updateVolumeFromArray(control, fantoma)
        control.SetIJKToRASMatrix(matriz)
        control.CreateDefaultDisplayNodes()
        slicer.util.setSliceViewerLayers(background=ct, label=control, labelOpacity=0.5)

        c, f_, k = salida.shape[2], salida.shape[1], salida.shape[0]
        texto = ["FANTOMA GENERADO", "",
                 f"Matriz (columnas x filas x cortes): {c} x {f_} x {k}",
                 f"Vóxel en mm (columna, fila, corte): "
                 f"{voxel[2]:.4f}, {voxel[1]:.4f}, {voxel[0]:.4f}",
                 f"Vóxeles con código 0: {100 * cuenta[0] / salida.size:.1f} % "
                 "(incluye TODO lo no segmentado, también dentro del cuerpo)",
                 "Omitidos: " + (", ".join(p["omitidos"]) or "ninguno"),
                 "SIN FILA EN LA TABLA (no pintados): " + (", ".join(p["no_listados"]) or "ninguno"),
                 "Segmentos vacíos: " + (", ".join(vacios) or "ninguno"),
                 "", "Superposiciones (tapado -> queda):"]
        texto += [f"  {a} -> {b}: {n} vóxeles" for a, b, n in superposiciones] or ["  ninguna"]
        texto += ["", "Archivos:"] + list(rutas.values())
        return "\n".join(texto)
