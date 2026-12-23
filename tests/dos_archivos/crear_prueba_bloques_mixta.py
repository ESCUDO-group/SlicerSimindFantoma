"""Prueba mínima 2: bloque A relativo (valor 30) y bloque B absoluto (1 MBq), Índice 25 = 4 MBq.

Misma geometría que crear_prueba_bloques.py (64^3, vóxel 0,4 cm, A anterior-derecha-cabeza,
B posterior-izquierda-pies). Reparto esperado: B = 1 MBq; A = remanente = 3 MBq.

Vía de dos archivos: el .smi sale de SimindDosLib.actividad (la misma cuenta que hace el módulo).
Vía Zubal: tres .zub que difieren solo en dónde va 'activity_units' y en la unidad, para que
SIMIND diga cuál sintaxis acepta.
Uso: python crear_prueba_bloques_mixta.py [carpeta_de_salida]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "SimindDosArchivos"))
from SimindDosLib import actividad, dosarchivos as da   # noqa: E402

N, PIX, LADO, TOTAL = 64, 0.4, 16, 4.0
carpeta = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(carpeta, exist_ok=True)
A = (slice(8, 8 + LADO),) * 3
B = (slice(40, 40 + LADO),) * 3
vox, voxel_ml = LADO ** 3, PIX ** 3

est = [da.fila_a_estructura(dict(tipo="relativo", valor="30"), "bloque A", vox),
       da.fila_a_estructura(dict(tipo="absoluto", valor="1", unidad="MBq"), "bloque B", vox)]
filas, a_total, av = actividad.repartir_actividad(est, TOTAL, voxel_ml)
filas, res, av2 = actividad.elegir_etiquetas(filas, a_total, 0.025)
eA, eB = filas[0]["etiqueta"], filas[1]["etiqueta"]

dmi = np.full((N, N, N), 1, dtype="<i2")
dmi[A] = 1000
dmi[B] = 1000
smi = np.zeros((N, N, N), dtype="<i2")
smi[A], smi[B] = eA, eB
dat = np.zeros((N, N, N), dtype=np.uint8)
dat[A], dat[B] = 1, 2

def zub(unidades, valor_b, linea_antes=True, comentario=False):
    cab = "== V8.0 Code Section 1 prueba mixta\r\n"
    u = f"activity_units={unidades}\r\n"
    filas = ("outside phantom            0  0000   0\r\n"
             "bloque A (derecha)         1  1000   30\r\n"
             f"bloque B (izquierda)       2  1000   {valor_b}\r\n")
    return (u + cab if linea_antes else cab + u) + filas

archivos = {
    "bloques_mixto.dmi": dmi, "bloques_mixto.smi": smi, "bloques_mixto.dat": dat}
zubs = {"bloques_mixto_a.zub": zub(-6, -1, True),            # manual: primera línea del archivo
        "bloques_mixto_b.zub": zub(-6, -1, False),           # después del encabezado de sección
        "bloques_mixto_c.zub": zub(-2, "-3.81", True)}       # unidad kBq/mL, valor con decimales
ya = [n for n in list(archivos) + list(zubs) + ["LEEME_bloques_mixto.txt"] if os.path.exists(os.path.join(carpeta, n))]
if ya:
    sys.exit("No se sobrescribe. Ya existen: " + ", ".join(ya))
for n, a in archivos.items():
    a.tofile(os.path.join(carpeta, n))
for n, t in zubs.items():
    with open(os.path.join(carpeta, n), "w", encoding="latin-1", newline="") as f:
        f.write(t)

leeme = f"""PRUEBA MÍNIMA 2: bloque A relativo + bloque B absoluto (generada por crear_prueba_bloques_mixta.py)

Misma geometría que la prueba 1 (bloques.*): 64^3, vóxel 0,4 cm, bloques de 16^3 vóxeles = {vox * voxel_ml:.2f} mL.
Índice 25 = {TOTAL} MBq. Bloque B absoluto: 1 MBq. Bloque A relativo (valor 30): recibe el remanente, 3 MBq.

VÍA DE DOS ARCHIVOS (la del módulo)
  bloques_mixto.dmi (igual al de la prueba 1) y bloques_mixto.smi con etiquetas A = {eA}, B = {eB}.
  Calculadas con la misma cuenta del módulo: tolerancia 2,5 %, error de redondeo A {100 * filas[0]['error_rel']:+.2f} %, B {100 * filas[1]['error_rel']:+.2f} %.
  Suma de valores = historias por proyección con /NN:1 = {res['suma_valores']:,}.
  Parámetros de SIMIND: los mismos de la prueba 1, con /FD:bloques_mixto /FS:bloques_mixto y Índice 25 = {TOTAL}.
  Para el 'resultado esperado' en las imágenes: A debe tener 3 veces la actividad de B.
  Con el módulo, la tabla se ve así: bloque A = relativo 30; bloque B = absoluto, 1, unidad MBq; actividad total = {TOTAL}.

VÍA ZUBAL (referencia). Usar bloques_mixto.dat con UNO de estos .zub (/fz:<nombre>.zub):
  bloques_mixto_a.zub  activity_units=-6 como PRIMERA línea del archivo (como dice el manual); B = -1 (MBq totales).
  bloques_mixto_b.zub  la misma línea, pero después del encabezado '== V8.0 Code Section 1'.
  bloques_mixto_c.zub  activity_units=-2 (kBq/mL), primera línea; B = -3.81 (con decimales).
  El .res debe informar: bloque A = 3,00 MBq y bloque B = 1,00 MBq.
  Si SIMIND rechaza alguno, anote el mensaje exacto: indica cuál sintaxis es la válida.
  La tercera averigua además si el valor puede llevar decimales (el ejemplo de NotebookLM los traía).
"""
with open(os.path.join(carpeta, "LEEME_bloques_mixto.txt"), "w", encoding="utf-8") as f:
    f.write(leeme)
print(f"etiquetas A={eA} B={eB}  suma={res['suma_valores']:,}  avisos={av + av2}")
