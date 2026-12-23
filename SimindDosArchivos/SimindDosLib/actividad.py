"""Actividad por estructura -> etiquetas enteras del .smi (solo Python y NumPy, sin Slicer).

Regla propia del módulo para repartir la actividad entre estructuras. SIMIND no la aplica en la
vía .dmi/.smi (allí solo suma los valores del .smi), y en la lógica Zubal de V9.1 beta (Windows,
15/12/2026) se comprobó otro comportamiento: con activity_units=x<0 todos los valores positivos
son concentraciones absolutas y no hay filas relativas. Esta regla permite mezclar:

  * estructura ABSOLUTA k:  A_k = concentración_k [MBq/mL] x V_k [mL]
  * remanente:              A_rem = A_total - suma(A_k)          (A_total = Índice 25)
  * estructura RELATIVA i:  A_i = A_rem x (c_i V_i) / suma_j(c_j V_j)
  * si TODAS son absolutas: el Índice 25 se recalcula como suma(A_k)

Luego pasa de la actividad de cada estructura a una etiqueta entera por vóxel:
la etiqueta es proporcional a la concentración (MBq/mL), porque SIMIND reparte la
actividad en proporción al valor de cada vóxel. Las etiquetas se eligen lo más
chicas posible que cumplan una tolerancia de redondeo, porque con /NN:1 la suma de
todos los valores del .smi es el número de historias por proyección.
"""
import math

import numpy as np

INT16_MAX = 32767


def _validar(estructuras, a_total_mbq):
    errores = []
    nombres = set()
    for e in estructuras:
        n = e.get("nombre", "?")
        if n in nombres:
            errores.append(f"'{n}': nombre repetido.")
        nombres.add(n)
        if e["tipo"] not in ("relativo", "absoluto"):
            errores.append(f"'{n}': tipo {e['tipo']!r} (se espera 'relativo' o 'absoluto').")
        if int(e["voxeles"]) <= 0:
            errores.append(f"'{n}': sin vóxeles.")
        if e["tipo"] == "relativo" and not e.get("valor", 0) >= 0:
            errores.append(f"'{n}': el valor relativo debe ser >= 0.")
        if e["tipo"] == "absoluto":
            tiene_c, tiene_a = e.get("conc_mbq_ml") is not None, e.get("mbq") is not None
            if tiene_c == tiene_a:
                errores.append(f"'{n}': una estructura absoluta lleva 'conc_mbq_ml' O 'mbq', no ambos ni ninguno.")
            elif (e.get("conc_mbq_ml") if tiene_c else e.get("mbq")) < 0:
                errores.append(f"'{n}': la actividad absoluta debe ser >= 0.")
    if errores:
        raise ValueError("\n".join(errores))


def repartir_actividad(estructuras, a_total_mbq, voxel_ml):
    """estructuras: lista de dict con 'nombre', 'voxeles', 'tipo' ('relativo'|'absoluto') y
         - relativo: 'valor' (concentración relativa, como en el .zub);
         - absoluto: 'conc_mbq_ml' (MBq/mL, como SIMIND) o 'mbq' (actividad total de la estructura).
       Devuelve (filas, a_total_efectivo, avisos). Cada fila agrega 'volumen_ml',
       'actividad_mbq' y 'conc_mbq_ml'."""
    _validar(estructuras, a_total_mbq)
    avisos, filas = [], []
    for e in estructuras:
        f = dict(e)
        f["volumen_ml"] = int(e["voxeles"]) * voxel_ml
        filas.append(f)

    absolutas = [f for f in filas if f["tipo"] == "absoluto"]
    relativas = [f for f in filas if f["tipo"] == "relativo"]
    for f in absolutas:
        if f.get("conc_mbq_ml") is not None:
            f["actividad_mbq"] = f["conc_mbq_ml"] * f["volumen_ml"]
        else:
            f["actividad_mbq"] = float(f["mbq"])
    suma_abs = sum(f["actividad_mbq"] for f in absolutas)

    if not relativas:
        a_total = suma_abs                      # todas absolutas: el Índice 25 se recalcula
        if a_total_mbq is not None and abs(a_total_mbq - suma_abs) > 1e-9 * max(1.0, suma_abs):
            avisos.append(f"Todas las estructuras son absolutas: el Índice 25 es {suma_abs:.6g} MBq "
                          f"(no los {a_total_mbq:.6g} MBq indicados).")
    else:
        a_total = float(a_total_mbq)
        remanente = a_total - suma_abs
        if remanente < -1e-12 * max(1.0, a_total):
            raise ValueError(f"Las actividades absolutas suman {suma_abs:.6g} MBq y superan la actividad total "
                             f"{a_total:.6g} MBq (Índice 25): no queda remanente para las relativas.")
        remanente = max(remanente, 0.0)
        pesos = [f["valor"] * f["volumen_ml"] for f in relativas]
        s = sum(pesos)
        if s <= 0:
            if remanente > 0:
                avisos.append(f"Quedan {remanente:.6g} MBq sin asignar: ninguna estructura relativa tiene valor > 0.")
            for f in relativas:
                f["actividad_mbq"] = 0.0
            a_total = suma_abs
        else:
            for f, w in zip(relativas, pesos):
                f["actividad_mbq"] = remanente * w / s
    for f in filas:
        f["conc_mbq_ml"] = f["actividad_mbq"] / f["volumen_ml"]
    return filas, a_total, avisos


def elegir_etiquetas(filas, a_total_mbq, tolerancia=0.025, historias_max=None):
    """Etiquetas enteras (una por estructura) proporcionales a la concentración.

    Busca la escala más chica con la que el error de redondeo de la actividad de cada
    estructura (<= tolerancia) y las etiquetas entran en 1..32767. Agrega a cada fila
    'etiqueta', 'actividad_real_mbq' y 'error_rel'. Devuelve (filas, resumen, avisos).
    """
    avisos = []
    activas = [f for f in filas if f["actividad_mbq"] > 0]
    for f in filas:
        f["etiqueta"], f["actividad_real_mbq"], f["error_rel"] = 0, 0.0, 0.0 if f["actividad_mbq"] == 0 else None
    if not activas:
        return filas, dict(escala=0.0, suma_valores=0, a_total_mbq=a_total_mbq, tolerancia_cumplida=True), avisos

    conc = np.array([f["conc_mbq_ml"] for f in activas])
    vox = np.array([f["voxeles"] for f in activas], dtype=np.float64)
    objetivo = np.array([f["actividad_mbq"] for f in activas])
    etiqueta_min = max(1, math.ceil(0.5 / tolerancia))        # error de redondeo <= 0.5/etiqueta
    k = etiqueta_min / conc.min()
    mejor = None
    while True:
        lab = np.rint(k * conc)
        if lab.max() > INT16_MAX:
            break
        lab = np.maximum(lab, 1)
        suma = float((lab * vox).sum())
        real = a_total_mbq * lab * vox / suma
        err = np.abs(real / objetivo - 1.0)
        if mejor is None or err.max() < mejor[0]:
            mejor = (err.max(), k, lab.copy(), real.copy(), err.copy(), suma)
        if err.max() <= tolerancia:
            break
        k *= 1.01
    if mejor is None:
        raise ValueError("El rango de concentraciones es demasiado grande para etiquetas de 16 bits: "
                         "la etiqueta mínima no entra en 1..32767 junto con la máxima.")
    error_max, k, lab, real, err, suma = mejor
    cumple = error_max <= tolerancia
    if not cumple:
        avisos.append(f"No se logró la tolerancia de {100 * tolerancia:.1f} %: el mejor error máximo es "
                      f"{100 * error_max:.1f} % (rango de concentraciones muy amplio).")
    if historias_max is not None and suma > historias_max:
        avisos.append(f"La suma de valores es {suma:,.0f}: con /NN:1 serían {suma:,.0f} historias por proyección.")
    for f, l, r, e in zip(activas, lab, real, err):
        f["etiqueta"], f["actividad_real_mbq"], f["error_rel"] = int(l), float(r), float(e)
    return filas, dict(escala=float(k), suma_valores=int(suma), a_total_mbq=a_total_mbq,
                       error_max=float(error_max), tolerancia_cumplida=bool(cumple)), avisos


def etiquetas_directas(filas, a_total_mbq):
    """Modo valor relativo directo (como el .zub): la etiqueta ES el valor escrito, sin escalado.
    Solo para tablas con todas las estructuras relativas y valores enteros en 0..32767."""
    for f in filas:
        if f["tipo"] != "relativo":
            raise ValueError("El modo directo solo admite estructuras relativas.")
        v = f["valor"]
        if v != int(v) or not 0 <= v <= INT16_MAX:
            raise ValueError(f"'{f['nombre']}': el valor {v} no es un entero entre 0 y {INT16_MAX}.")
        f["etiqueta"] = int(v)
    suma = sum(f["etiqueta"] * int(f["voxeles"]) for f in filas)
    for f in filas:
        f["actividad_real_mbq"] = a_total_mbq * f["etiqueta"] * int(f["voxeles"]) / suma if suma else 0.0
        f["error_rel"] = 0.0
    return filas, dict(escala=1.0, suma_valores=int(suma), a_total_mbq=a_total_mbq,
                       error_max=0.0, tolerancia_cumplida=True), []
