"""Ensamblado de la etapa 2: de CT + segmentación + tabla de actividad a .dmi y .smi.

Solo NumPy/SciPy, sin Slicer: las funciones reciben arreglos y devuelven arreglos o texto,
así se pueden probar con datos reales fuera de Slicer.
"""
import csv
import hashlib
import json

import numpy as np

from . import actividad, cuerpo, densidad, nucleo

ID_FONDO = "fondo"
COLUMNAS_PERFIL = ["objetivo", "nombre", "tipo", "valor", "unidad"]
# unidad -> (factor a MBq/mL o a MBq, clase, x equivalente de activity_units). Las unidades son del
# módulo; el tercer valor es solo informativo: en SIMIND V9.1 beta (Windows, 15/12/2026) solo se
# probó -2 (kBq/mL) y las unidades de actividad total (-4 a -6) fueron rechazadas.
UNIDADES = {"Bq/mL": (1e-6, "conc", -1), "kBq/mL": (1e-3, "conc", -2), "MBq/mL": (1.0, "conc", -3),
            "Bq": (1e-6, "total", -4), "kBq": (1e-3, "total", -5), "MBq": (1.0, "total", -6)}
UNIDADES_ABSOLUTAS = tuple(UNIDADES)


# ----------------------------------------------------------------------------------------
# Estructuras: unidad a la que se le asigna actividad (una clase del .zub o una excepción)
# ----------------------------------------------------------------------------------------
def definir_estructuras(plan, entradas, excepciones=()):
    """Agrupa los segmentos del plan (ya con código de clase) en estructuras.

    Cada clase del .zub (código) es una estructura. Un segmento listado en `excepciones`
    (por nombre) es una estructura aparte. Devuelve (estructuras, plan2): `estructuras` es una
    lista de dict (clave, nombre, segmentos) y `plan2` es el plan con 'codigo' = número de
    estructura (1..N), listo para nucleo.componer.
    """
    claves, estructuras, plan2 = {}, [], []
    excepciones = {nucleo.normalizar(e) for e in excepciones}
    for paso in plan:
        if nucleo.normalizar(paso["nombre"]) in excepciones:
            clave, nombre = f"segmento:{paso['nombre']}", f"{paso['nombre']} (excepción)"
        else:
            clave = str(paso["codigo"])
            nombre = entradas[paso["codigo"]]["nombre"] if paso["codigo"] in entradas else paso["nombre"]
        if clave not in claves:
            claves[clave] = len(estructuras) + 1
            estructuras.append(dict(clave=clave, nombre=nombre, segmentos=[]))
        estructuras[claves[clave] - 1]["segmentos"].append(paso["nombre"])
        plan2.append(dict(paso, codigo=claves[clave]))
    if len(estructuras) > 254:
        raise ValueError(f"Hay {len(estructuras)} estructuras; el máximo es 254.")
    return estructuras, plan2


def perfil_por_defecto(estructuras):
    """Una fila por estructura más el fondo; todo en 0 relativo (nada emite hasta que se lo pide)."""
    filas = [dict(objetivo=e["clave"], nombre=e["nombre"], tipo="relativo", valor="0", unidad="")
             for e in estructuras]
    filas.append(dict(objetivo=ID_FONDO, nombre="Resto del cuerpo (fondo)", tipo="relativo",
                      valor="0", unidad=""))
    return filas


def escribir_perfil(ruta, filas):
    with open(ruta, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNAS_PERFIL, delimiter=";", extrasaction="ignore")
        w.writeheader()
        w.writerows(filas)


def leer_perfil(ruta):
    """CSV con columnas objetivo;nombre;tipo;valor;unidad. Devuelve {objetivo: fila}."""
    with open(ruta, encoding="utf-8-sig", newline="") as f:
        texto = f.read()
    sep = ";" if ";" in texto.split("\n", 1)[0] else ","
    lector = csv.DictReader(texto.splitlines(), delimiter=sep)
    faltan = {"objetivo", "tipo", "valor"} - set(lector.fieldnames or [])
    if faltan:
        raise ValueError(f"Faltan columnas en el perfil de actividad: {sorted(faltan)}")
    perfil = {}
    for fila in lector:
        clave = (fila["objetivo"] or "").strip()
        if clave:
            perfil[clave] = fila
    return perfil


def _numero(texto, que):
    try:
        return float(str(texto).strip().replace(",", "."))
    except ValueError:
        raise ValueError(f"{que}: '{texto}' no es un número.")


def fila_a_estructura(fila, nombre, voxeles):
    """Pasa una fila del perfil (texto) al dict que usa actividad.repartir_actividad."""
    tipo = (fila.get("tipo") or "relativo").strip().lower()
    valor = _numero(fila.get("valor") or "0", f"'{nombre}', valor")
    if valor < 0:
        raise ValueError(f"'{nombre}': el valor no puede ser negativo (el tipo se elige en la columna Tipo).")
    est = dict(nombre=nombre, voxeles=int(voxeles), tipo=tipo)
    if tipo == "relativo":
        est["valor"] = valor
    elif tipo == "absoluto":
        unidad = (fila.get("unidad") or "MBq/mL").strip()
        if unidad not in UNIDADES:
            raise ValueError(f"'{nombre}': unidad {unidad!r} (se espera una de {', '.join(UNIDADES)}).")
        factor, clase, _ = UNIDADES[unidad]
        est["conc_mbq_ml" if clase == "conc" else "mbq"] = valor * factor
    else:
        raise ValueError(f"'{nombre}': tipo {tipo!r} (se espera 'relativo' o 'absoluto').")
    return est


# ----------------------------------------------------------------------------------------
# Construcción de los dos mapas
# ----------------------------------------------------------------------------------------
def preparar_mapas(hu, ids, voxel_mm, estructuras, curva, quitar_camilla=False):
    """Parte lenta y que no depende de la actividad: .dmi, máscara del cuerpo y mapa de estructuras.
    hu e ids: arreglos YA ORIENTADOS [corte, fila, columna]; ids: uint8 con el número de
    estructura (0 = sin asignar). El resultado se puede reutilizar con asignar_actividad."""
    cm3 = float(np.prod(voxel_mm)) / 1000.0
    dmi = densidad.densidad_int16(hu, curva)
    avisos = list(densidad.controles(hu))

    mascara, descartado = cuerpo.calcular_cuerpo(dmi, voxel_mm)
    piezas, motas = cuerpo.piezas_descartadas(descartado, dmi, voxel_mm)

    ids = ids.copy()
    fondo = len(estructuras) + 1
    ids[(ids == 0) & mascara] = fondo                 # cuerpo no segmentado = fondo
    nombres = {i + 1: e for i, e in enumerate(estructuras)}
    nombres[fondo] = dict(clave=ID_FONDO, nombre="Resto del cuerpo (fondo)", segmentos=[])

    if quitar_camilla:
        dmi[~mascara] = densidad.a_int16(curva[1][0])  # aire de la curva (0,001 g/cm3 -> 1)
        ids[~mascara] = 0
    cuenta = np.bincount(ids.ravel(), minlength=fondo + 1)
    return dict(dmi=dmi, mascara=mascara, descartado=descartado, piezas=piezas, motas_cm3=motas,
                ids=ids, fondo=fondo, nombres=nombres, cuenta=cuenta, voxel_cm3=cm3,
                quitar_camilla=quitar_camilla, avisos=avisos)


def asignar_actividad(base, perfil, a_total_mbq, tolerancia=0.025, modo="auto"):
    """Parte rápida: del perfil de actividad al .smi. `base` es el resultado de preparar_mapas
    (no se modifica). Devuelve un dict completo: dmi, smi, filas, avisos, etc."""
    avisos = list(base["avisos"])
    cm3, fondo, nombres, cuenta = base["voxel_cm3"], base["fondo"], base["nombres"], base["cuenta"]
    sin_fila = []
    est, indice = [], []
    for i in range(1, fondo + 1):
        e = nombres[i]
        n = int(cuenta[i])
        if n == 0:
            continue
        fila = perfil.get(e["clave"])
        if fila is None:
            sin_fila.append(e["nombre"])
            fila = dict(tipo="relativo", valor="0", unidad="")
        est.append(fila_a_estructura(fila, e["nombre"], n))
        indice.append(i)
    if sin_fila:
        avisos.append("Sin fila en el perfil de actividad (quedan en 0): " + ", ".join(sin_fila))

    filas, a_total, av = actividad.repartir_actividad(est, a_total_mbq, cm3)
    avisos += av
    todas_relativas_enteras = all(f["tipo"] == "relativo" and float(f["valor"]).is_integer()
                                  for f in filas)
    if modo == "directo" or (modo == "auto" and todas_relativas_enteras):
        filas, resumen, av = actividad.etiquetas_directas(filas, a_total)
    else:
        filas, resumen, av = actividad.elegir_etiquetas(filas, a_total, tolerancia)
    avisos += av

    lut = np.zeros(fondo + 1, dtype="<i2")
    for i, f in zip(indice, filas):
        lut[i] = f["etiqueta"]
    smi = lut[base["ids"]].astype("<i2", copy=False)

    return dict(base, smi=smi, filas=filas, indice=indice, resumen=resumen, a_total=a_total,
                avisos=avisos)


def construir(hu, ids, voxel_mm, estructuras, perfil, a_total_mbq, curva, quitar_camilla=False,
              tolerancia=0.025, modo="auto"):
    """hu e ids: arreglos YA ORIENTADOS [corte, fila, columna]; ids: uint8 con el número de
    estructura (0 = sin asignar). Devuelve dict con dmi, smi, filas del informe y avisos."""
    base = preparar_mapas(hu, ids, voxel_mm, estructuras, curva, quitar_camilla)
    return asignar_actividad(base, perfil, a_total_mbq, tolerancia, modo)


def indices_simind(forma, voxel_mm, a_total_mbq):
    """Parámetros de SIMIND que corresponden a estos archivos. forma = (cortes, filas, columnas)."""
    cortes, filas, cols = forma
    dz, dy, dx = voxel_mm
    texto = {
        "14 (modo densidad)": "-1", "15 (modo fuente)": "-1",
        "31 (píxel en el plano, cm)": f"{dx / 10:.5f}",
        "5 y 2 (semilongitud axial, cm)": f"{cortes * dz / 10 / 2:.4f}",
        "34 (nº de cortes)": str(cortes), "33 (primer corte)": "1",
        "78 y 79 (columnas densidad/fuente)": str(cols),
        "81 y 82 (filas densidad/fuente)": str(filas),
        "25 (actividad total, MBq)": f"{a_total_mbq:.6g}",
        "35 (borde del fantoma, g/cm3)": "> 0 y menor que 0,26 (el aire exterior vale 0,001)",
    }
    avisos = []
    if abs(dx - dy) > 1e-3 * dx:
        avisos.append(f"El vóxel no es cuadrado en el plano ({dx:.4f} x {dy:.4f} mm): "
                      "el Índice 31 admite un solo valor.")
    return texto, avisos


def informe_texto(r, forma, voxel_mm, nombres_archivos, solo_smi=False):
    cortes, filas_, cols = forma
    dz, dy, dx = voxel_mm
    titulo = ("ARCHIVO .smi REGENERADO (el .dmi no se vuelve a escribir: use el de la corrida original)"
              if solo_smi else "ARCHIVOS .dmi / .smi GENERADOS")
    L = [titulo, "",
         f"Matriz (columnas x filas x cortes): {cols} x {filas_} x {cortes}",
         f"Vóxel en mm (columna, fila, corte): {dx:.4f}, {dy:.4f}, {dz:.4f}",
         f"Cuerpo: {r['mascara'].sum() * r['voxel_cm3']:.0f} cm3   "
         f"camilla y objetos descartados: {r['descartado'].sum() * r['voxel_cm3']:.0f} cm3",
         "Quitar camilla y objetos ajenos: " + ("SÍ (aire en el .dmi, sin actividad)" if r["quitar_camilla"]
                                                else "NO (el .dmi conserva la CT completa)"), ""]
    if r["piezas"]:
        L.append("Piezas fuera del cuerpo (revisar que sean camilla/objetos y no anatomía):")
        for p in r["piezas"]:
            L.append(f"  {p['volumen_cm3']:8.1f} cm3  dens. media {p['densidad_media']:.2f}  "
                     f"cortes {p['cortes'][0]}-{p['cortes'][1]}  filas {p['filas'][0]}-{p['filas'][1]}  "
                     f"columnas {p['columnas'][0]}-{p['columnas'][1]}")
        if r["motas_cm3"]:
            L.append(f"  (más motas menores a {cuerpo.VOLUMEN_MINIMO_CM3} cm3 por pieza: "
                     f"{r['motas_cm3']:.2f} cm3 en total)")
        L.append("")
    L += ["ACTIVIDAD POR ESTRUCTURA", "",
          f"{'estructura':32}{'vóxeles':>10}{'cm3':>9}{'etiq.':>7}{'MBq pedidos':>13}{'MBq reales':>12}{'error':>8}"]
    for f in r["filas"]:
        err = "" if f["actividad_mbq"] == 0 else f"{100 * f['error_rel']:+.1f}%"
        L.append(f"{f['nombre'][:31]:32}{f['voxeles']:>10}{f['volumen_ml']:>9.1f}{f['etiqueta']:>7}"
                 f"{f['actividad_mbq']:>13.4g}{f['actividad_real_mbq']:>12.4g}{err:>8}")
    L += ["", "Regla de reparto (convención de este módulo; SIMIND no reparte actividad entre estructuras en la",
          "vía .dmi/.smi): cada estructura absoluta fija su actividad; el remanente del total se reparte entre",
          "las relativas en proporción a valor x volumen; si todas son absolutas, el total es su suma.",
          f"Actividad total (Índice 25): {r['a_total']:.6g} MBq",
          f"Suma de todos los valores del .smi: {r['resumen']['suma_valores']:,}  "
          f"= historias por proyección con /NN:1 (sin otros switches)"]
    for a in r["avisos"]:
        L.append("AVISO: " + a)
    L += ["", "PARÁMETROS DE SIMIND PARA ESTOS ARCHIVOS", ""]
    texto, av = indices_simind(forma, voxel_mm, r["a_total"])
    L += [f"  Índice {k}: {v}" for k, v in texto.items()]
    L += ["  Switches: /FD:<nombre> (.dmi) y /FS:<nombre> (.smi), sin extensión; /NN:1",
          "  Con MPI agregue /MP: sin él cada proceso repite todo el trabajo y no se gana tiempo.",
          "  Con /MP, proyecciones / procesos debe ser un entero (64 con 6 procesos no lo es)."]
    L += ["AVISO: " + a for a in av]
    L += ["", "Archivos:"] + list(nombres_archivos)
    return "\n".join(L)


def sha256(arreglo):
    return hashlib.sha256(np.ascontiguousarray(arreglo).tobytes()).hexdigest()


def datos_json(r, forma, voxel_mm, curva_fuente, curva, asignacion, omitidos, vacios,
               superposiciones, ijk_a_ras, version, version_slicer, parametros):
    cortes, filas_, cols = forma
    return dict(
        version_modulo=version, version_slicer=version_slicer,
        matriz_columnas_filas_cortes=[cols, filas_, cortes],
        voxel_mm_columna_fila_corte=[voxel_mm[2], voxel_mm[1], voxel_mm[0]],
        tipo="int16 little-endian, sin encabezado",
        orden="corte: S->I (primero el más cefálico); fila: A->P; columna: R->L",
        ijk_a_ras_ct=ijk_a_ras,
        curva=dict(fuente=curva_fuente, hu=[float(x) for x in curva[0]], rho=[float(x) for x in curva[1]]),
        cuerpo=dict(umbral_densidad=cuerpo.UMBRAL_DENSIDAD, apertura_mm=cuerpo.RADIO_APERTURA_MM,
                    quitar_camilla=r["quitar_camilla"], volumen_cm3=float(r["mascara"].sum() * r["voxel_cm3"]),
                    descartado_cm3=float(r["descartado"].sum() * r["voxel_cm3"]),
                    piezas=r["piezas"], motas_cm3=r["motas_cm3"]),
        actividad=dict(a_total_mbq=r["a_total"], parametros=parametros, resumen=r["resumen"],
                       estructuras=[{k: f[k] for k in ("nombre", "tipo", "voxeles", "volumen_ml",
                                                        "actividad_mbq", "conc_mbq_ml", "etiqueta",
                                                        "actividad_real_mbq", "error_rel")}
                                    for f in r["filas"]]),
        asignacion=asignacion, omitidos=omitidos, segmentos_vacios=vacios,
        superposiciones=[dict(tapado=a, queda=b, voxeles=n) for a, b, n in superposiciones],
        avisos=r["avisos"], sha256_dmi=sha256(r["dmi"]), sha256_smi=sha256(r["smi"]))


def rutas_salida(base, solo_smi=False):
    claves = (("dmi", ".dmi"), ("smi", ".smi"), ("informe", "_informe.txt"),
              ("estructuras", "_estructuras.csv"), ("perfil", "_actividad.csv"), ("datos", "_datos.json"))
    return {k: base + s for k, s in claves if not (solo_smi and k == "dmi")}


def escribir(base, r, texto_informe, datos, filas_perfil, solo_smi=False):
    """Escribe los archivos. No sobrescribe nada: si alguno existe, no escribe ninguno."""
    rutas = rutas_salida(base, solo_smi)
    existentes = [p for p in rutas.values() if __import__("os").path.exists(p)]
    if existentes:
        raise ValueError("No se sobrescriben archivos. Ya existen:\n" + "\n".join(existentes))
    mapas = (("smi", r["smi"]),) if solo_smi else (("dmi", r["dmi"]), ("smi", r["smi"]))
    for clave, arreglo in mapas:
        arreglo.astype("<i2", copy=False).tofile(rutas[clave])
    # comprobación: se relee lo escrito y se compara
    for clave, esperado in mapas:
        leido = np.fromfile(rutas[clave], dtype="<i2")
        if leido.size != esperado.size or not np.array_equal(leido, esperado.ravel()):
            raise IOError(f"El archivo {rutas[clave]} no coincide con lo calculado.")
    with open(rutas["informe"], "w", encoding="utf-8") as f:
        f.write(texto_informe)
    with open(rutas["estructuras"], "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["estructura", "voxeles", "volumen_ml", "tipo", "etiqueta_smi", "actividad_pedida_MBq",
                    "actividad_real_MBq", "concentracion_MBq_ml", "error_rel"])
        for x in r["filas"]:
            w.writerow([x["nombre"], x["voxeles"], f"{x['volumen_ml']:.3f}", x["tipo"], x["etiqueta"],
                        f"{x['actividad_mbq']:.6g}", f"{x['actividad_real_mbq']:.6g}",
                        f"{x['conc_mbq_ml']:.6g}", f"{x['error_rel']:.4f}" if x["error_rel"] is not None else ""])
    escribir_perfil(rutas["perfil"], filas_perfil)
    with open(rutas["datos"], "w", encoding="utf-8") as f:
        json.dump(datos, f, indent=2, ensure_ascii=False, default=float)
    return rutas
