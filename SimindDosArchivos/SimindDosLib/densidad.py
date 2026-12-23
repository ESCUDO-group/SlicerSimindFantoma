"""HU -> densidad (g/cm3) -> int16 para el .dmi de SIMIND. Solo Python y NumPy.

Es el paso 3 y el 5 de tu ct2dmi.py, sin la lectura DICOM (Slicer ya entrega la CT en HU).
"""
import csv

import numpy as np

# Curva genérica ~120 kVp (Schneider 2000 simplificada), la misma de ct2dmi.py.
# Es del equipo, no del paciente: para la del escáner se carga un CSV con columnas hu,rho.
GENERICA_120KVP = [
    (-1000, 0.001), (-800, 0.20), (-100, 0.93), (0, 1.00), (100, 1.07),
    (300, 1.20), (1000, 1.60), (1800, 1.85), (3071, 1.92),
]
INT16_MAX = 32767


def cargar_curva(ruta=None):
    """Devuelve (hu, rho, descripcion). Sin ruta: la curva genérica."""
    if not ruta:
        puntos, fuente = list(GENERICA_120KVP), "generica_120kVp (Schneider simplificada)"
    else:
        with open(ruta, newline="", encoding="utf-8-sig") as f:
            texto = f.read()
        sep = ";" if ";" in texto.split("\n", 1)[0] else ","
        lector = csv.DictReader(texto.splitlines(), delimiter=sep)
        cols = {c.strip().lower(): c for c in (lector.fieldnames or [])}
        if "hu" not in cols or "rho" not in cols:
            raise ValueError("El CSV de la curva debe tener las columnas 'hu' y 'rho'.")
        puntos = [(float(r[cols["hu"]]), float(r[cols["rho"]])) for r in lector]
        fuente = str(ruta)
    puntos.sort()
    if len(puntos) < 2:
        raise ValueError("La curva necesita al menos 2 puntos.")
    hu, rho = (np.array(v, dtype=np.float64) for v in zip(*puntos))
    if np.any(np.diff(hu) <= 0):
        raise ValueError("Hay HU repetidos en la curva.")
    if np.any(np.diff(rho) < 0):
        raise ValueError("La curva debe ser monótona no decreciente.")
    if rho.min() < 0:
        raise ValueError("La curva tiene densidades negativas.")
    if rho.max() > INT16_MAX / 1000.0:
        raise ValueError("La densidad máxima de la curva no entra en int16 (x1000).")
    return hu, rho, fuente


def hu_a_densidad(hu, curva):
    """Interpolación lineal por tramos; satura fuera del rango de la curva."""
    return np.interp(hu, curva[0], curva[1])


def a_int16(densidad):
    """g/cm3 -> entero x1000, little-endian explícito (no depende del sistema)."""
    return np.rint(np.asarray(densidad) * 1000.0).clip(0, INT16_MAX).astype("<i2")


def controles(hu):
    """Chequeos de sentido común sobre la CT en HU (devuelve texto de avisos)."""
    avisos = []
    hu = np.asarray(hu)
    muestra = hu[::4, ::4, ::4] if hu.ndim == 3 else hu
    aire = muestra[muestra < -900]
    if aire.size and not -1030 <= float(np.median(aire)) <= -970:
        avisos.append(f"La mediana del aire es {np.median(aire):.0f} HU (se espera cerca de -1000): "
                      "revise que la CT esté en HU reales.")
    if float(muestra.max()) >= 3071:
        n = int((hu >= 3071).sum())
        avisos.append(f"{n} vóxeles con HU >= 3071 (metal o saturación): la curva los limita a 1,92 g/cm3.")
    return avisos


def densidad_int16(hu, curva, bloque=16):
    """HU -> int16 (g/cm3 x 1000) por bloques de cortes, para no duplicar la CT en coma flotante."""
    salida = np.empty(hu.shape, dtype="<i2")
    for k in range(0, hu.shape[0], bloque):
        salida[k:k + bloque] = a_int16(hu_a_densidad(hu[k:k + bloque], curva))
    return salida
