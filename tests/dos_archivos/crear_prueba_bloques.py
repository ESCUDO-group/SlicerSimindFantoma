"""Prueba mínima para SIMIND: dos bloques de agua, asimétricos, con actividad 3:1.

Genera, en la carpeta indicada (por defecto, la actual):
  bloques.dmi / bloques.smi   -> la vía de dos archivos (la del módulo)
  bloques.dat / bloques.zub   -> la misma geometría por la vía Zubal, como referencia independiente
  LEEME_bloques.txt           -> parámetros de SIMIND y qué resultado esperar

Solo usa NumPy. No toca nada fuera de la carpeta de salida y no sobrescribe.
Orden de los datos (igual que el módulo): corte S->I (el primero es el más cefálico),
fila A->P, columna R->L; el primer índice que varía más rápido es la columna.
"""
import os
import sys

import numpy as np

N = 64                 # matriz 64 x 64 x 64
PIXEL_CM = 0.4         # vóxel cúbico de 4 mm
LADO = 16              # cada bloque: 16 x 16 x 16 vóxeles = 6,4 cm de lado
ETIQUETA_A, ETIQUETA_B = 30, 10     # valores del .smi: relación 3 : 1 con igual volumen
ACTIVIDAD_TOTAL_MBQ = 4.0           # A recibe 3 MBq y B recibe 1 MBq

carpeta = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(carpeta, exist_ok=True)

# Bloque A: lado derecho del paciente (columnas bajas), anterior (filas bajas), hacia la cabeza (cortes bajos)
# Bloque B: lado izquierdo (columnas altas), posterior (filas altas), hacia los pies (cortes altos)
A = (slice(8, 8 + LADO), slice(8, 8 + LADO), slice(8, 8 + LADO))            # [corte, fila, columna]
B = (slice(40, 40 + LADO), slice(40, 40 + LADO), slice(40, 40 + LADO))

dmi = np.full((N, N, N), 1, dtype="<i2")        # aire: 0,001 g/cm3
dmi[A] = 1000                                   # agua
dmi[B] = 1000
smi = np.zeros((N, N, N), dtype="<i2")
smi[A], smi[B] = ETIQUETA_A, ETIQUETA_B
dat = np.zeros((N, N, N), dtype=np.uint8)
dat[A], dat[B] = 1, 2

rutas = {e: os.path.join(carpeta, "bloques" + e) for e in (".dmi", ".smi", ".dat", ".zub", ".txt")}
rutas[".txt"] = os.path.join(carpeta, "LEEME_bloques.txt")
ya = [r for r in rutas.values() if os.path.exists(r)]
if ya:
    sys.exit("No se sobrescribe. Ya existen: " + ", ".join(ya))

dmi.tofile(rutas[".dmi"])
smi.tofile(rutas[".smi"])
dat.tofile(rutas[".dat"])
zub = ("== V8.0 Code Section 1 prueba de dos bloques\r\n"
       "outside phantom            0  0000   0\r\n"
       f"bloque A (derecha)         1  1000   {ETIQUETA_A}\r\n"
       f"bloque B (izquierda)       2  1000   {ETIQUETA_B}\r\n")
with open(rutas[".zub"], "w", encoding="latin-1", newline="") as f:
    f.write(zub)

vox = LADO ** 3
historias = (ETIQUETA_A + ETIQUETA_B) * vox
leeme = f"""PRUEBA MÍNIMA: DOS BLOQUES DE AGUA (generada por crear_prueba_bloques.py)

Geometría: {N} x {N} x {N}, vóxel cúbico de {PIXEL_CM * 10:.0f} mm. Cada bloque: {LADO}^3 vóxeles = {vox} vóxeles = {vox * (PIXEL_CM ** 3):.2f} cm3.
Bloque A: derecha del paciente, anterior, hacia la cabeza. Etiqueta {ETIQUETA_A}.
Bloque B: izquierda del paciente, posterior, hacia los pies. Etiqueta {ETIQUETA_B}.
Los dos tienen el mismo volumen, así que A debe recibir el {100 * ETIQUETA_A / (ETIQUETA_A + ETIQUETA_B):.0f} % de la actividad.

PARÁMETROS DE SIMIND (vía de dos archivos)
  Índice 14 = -1   Índice 15 = -1
  /FD:bloques  /FS:bloques  (sin extensión; los archivos bloques.dmi y bloques.smi en la carpeta de trabajo)
  Índice 31 = {PIXEL_CM}   (cm)
  Índice 5 = Índice 2 = {N * PIXEL_CM / 2:.1f}   (semilongitud axial, cm)
  Índice 34 = {N}   Índice 33 = 1
  Índices 78 = 79 = 81 = 82 = {N}
  Índice 25 = {ACTIVIDAD_TOTAL_MBQ}   (MBq)
  Índice 35: mayor que 0 y menor que 0,26 (el aire vale 0,001)
  /NN:1

QUÉ DEBERÍA PASAR
  1. Historias por proyección = suma de los valores del .smi = {historias:,}.
     Compare con PhotonsPerProj de su .res.
  2. Proporción de cuentas en el bloque A frente al B, cerca de 3 : 1 (con atenuación distinta
     por la posición, la relación en la proyección no será exactamente 3, pero A debe ser mayor).
  3. Orientación, en la proyección anterior (estándar): A (derecha del paciente) a la IZQUIERDA de
     la imagen y hacia ARRIBA (cabeza). B a la derecha de la imagen y abajo.
     Si sale reflejado o invertido, anote cómo: se corrige con /OR sin regenerar archivos.
  4. Una proyección lateral permite ver la diferencia anterior/posterior (A más cerca del detector
     anterior que B).

REFERENCIA INDEPENDIENTE (vía Zubal)
  bloques.dat + bloques.zub: misma geometría, código 1 y 2 con valores {ETIQUETA_A} y {ETIQUETA_B}.
  Ejecutada como en la etapa 1, el .res debe informar la actividad de cada estructura:
  A = {ACTIVIDAD_TOTAL_MBQ * ETIQUETA_A / (ETIQUETA_A + ETIQUETA_B):.1f} MBq, B = {ACTIVIDAD_TOTAL_MBQ * ETIQUETA_B / (ETIQUETA_A + ETIQUETA_B):.1f} MBq con Índice 25 = {ACTIVIDAD_TOTAL_MBQ}.
"""
with open(rutas[".txt"], "w", encoding="utf-8") as f:
    f.write(leeme)
print("Listo en", os.path.abspath(carpeta))
print("Historias por proyección con /NN:1:", f"{historias:,}")
