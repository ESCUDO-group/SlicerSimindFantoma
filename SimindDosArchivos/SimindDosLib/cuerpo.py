"""Máscara del cuerpo (separa camilla y objetos ajenos). NumPy + SciPy.

Se calcula sobre el mapa de densidad en enteros (g/cm3 x 1000, el mismo del .dmi), ya orientado
[corte, fila, columna]; así no hace falta guardar una copia en coma flotante de toda la CT.
Los vóxeles dentro de la máscara conservan su densidad real: incluir de más aire es inocuo;
lo dañino es dejar tejido afuera. Por eso el último paso es una envolvente convexa por corte.

Método (probado sobre el caso real):
  1. umbral de densidad;
  2. apertura 2D elíptica de radio fijo en mm (corta las uniones finas con la camilla);
  3. componente conexo 3D más grande;
  4. recuperar la piel: dilatar el núcleo y quedarse con lo que supera el umbral;
  5. envolvente convexa por corte (cierra canales de aire como el del ombligo).
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import ConvexHull, Delaunay

UMBRAL_DENSIDAD = 0.72      # g/cm3, ~ -300 HU en la curva genérica
RADIO_APERTURA_MM = 6.0
VOLUMEN_MINIMO_CM3 = 0.2    # lo descartado más chico que esto se agrupa como "motas"


def _disco(radio_mm, voxel_fila_mm, voxel_col_mm):
    rf = max(1, int(round(radio_mm / voxel_fila_mm)))
    rc = max(1, int(round(radio_mm / voxel_col_mm)))
    f, c = np.ogrid[-rf:rf + 1, -rc:rc + 1]
    disco = (f / rf) ** 2 + (c / rc) ** 2 <= 1.0
    return disco[np.newaxis]           # (1, filas, columnas): actúa corte por corte


def _envolvente_por_corte(mascara):
    salida = np.zeros_like(mascara)
    for k in np.flatnonzero(mascara.any(axis=(1, 2))):
        pts = np.argwhere(mascara[k])
        if len(pts) < 4:
            salida[k] = mascara[k]
            continue
        try:
            hull = ConvexHull(pts)
        except Exception:               # puntos alineados: no hay envolvente
            salida[k] = mascara[k]
            continue
        f0, c0 = pts.min(axis=0)
        f1, c1 = pts.max(axis=0)
        ff, cc = np.mgrid[f0:f1 + 1, c0:c1 + 1]
        rejilla = np.column_stack([ff.ravel(), cc.ravel()])
        dentro = Delaunay(pts[hull.vertices]).find_simplex(rejilla) >= 0
        sub = np.zeros((f1 - f0 + 1, c1 - c0 + 1), dtype=bool)
        sub.ravel()[:] = dentro
        salida[k, f0:f1 + 1, c0:c1 + 1] = sub
    return salida | mascara


def calcular_cuerpo(dmi, voxel_mm, umbral=UMBRAL_DENSIDAD, radio_mm=RADIO_APERTURA_MM):
    """dmi: densidad x 1000 (int16) [corte, fila, columna]; voxel_mm: [corte, fila, columna].

    Devuelve (cuerpo: bool, descartado: bool), donde descartado = sobre el umbral pero fuera
    del cuerpo (camilla, objetos ajenos).
    """
    sobre = dmi > int(round(umbral * 1000))
    disco = _disco(radio_mm, voxel_mm[1], voxel_mm[2])
    abierto = ndi.binary_opening(sobre, structure=disco)
    etiquetas, n = ndi.label(abierto, structure=np.ones((3, 3, 3), dtype=bool))
    if n == 0:
        raise ValueError("No se encontró cuerpo con ese umbral de densidad.")
    tamanos = np.bincount(etiquetas.ravel())[1:]
    nucleo = etiquetas == (1 + int(np.argmax(tamanos)))
    recuperado = ndi.binary_dilation(nucleo, structure=disco) & sobre
    cuerpo = _envolvente_por_corte(recuperado)
    return cuerpo, sobre & ~cuerpo


def piezas_descartadas(descartado, dmi, voxel_mm):
    """Lista de piezas conexas descartadas: [(volumen_cm3, centro[c,f,col], caja)], de mayor a menor.
    Las menores a VOLUMEN_MINIMO_CM3 se devuelven sumadas en el segundo valor."""
    cm3 = float(np.prod(voxel_mm)) / 1000.0
    etiquetas, n = ndi.label(descartado, structure=np.ones((3, 3, 3), dtype=bool))
    piezas, motas = [], 0.0
    if n:
        cuentas = np.bincount(etiquetas.ravel(), minlength=n + 1)
        cajas = ndi.find_objects(etiquetas)
        for i in range(1, n + 1):
            vol = cuentas[i] * cm3
            if vol < VOLUMEN_MINIMO_CM3:
                motas += vol
                continue
            caja = cajas[i - 1]
            sel = etiquetas[caja] == i
            piezas.append(dict(
                volumen_cm3=float(vol),
                densidad_media=float(dmi[caja][sel].mean()) / 1000.0,
                cortes=(int(caja[0].start), int(caja[0].stop - 1)),
                filas=(int(caja[1].start), int(caja[1].stop - 1)),
                columnas=(int(caja[2].start), int(caja[2].stop - 1))))
    piezas.sort(key=lambda p: -p["volumen_cm3"])
    return piezas, float(motas)
