"""Núcleo de SimindFantoma: solo Python y NumPy, sin Slicer (se puede probar aparte).

Copia de las funciones del nucleo.py de la etapa 1 (SimindFantoma 0.2) que usa la etapa 2
(se omite escribir_zub, que acá no se usa).
"""
import csv
import re

import numpy as np

NUM = r"-?\d+(?:\.\d+)?"
LINEA_ZUB = re.compile(rf"^(.+?)\s+(\d+)\s+({NUM})\s+({NUM})\s*$")
LINEA_UNIDADES = re.compile(r"^\s*activity_units\s*=\s*(-?\d+)\s*$", re.IGNORECASE)


def leer_unidades(texto):
    """Valor x de 'activity_units=x' (0 si no está). El manual la pide como primera línea del
    archivo; se acepta en cualquier lugar. Solo se lee: la etapa 2 no usa el valor.
    Comprobado en SIMIND V9.1 beta (Windows, compilación del 15/12/2026): con x < 0 todos los
    valores POSITIVOS de la 4a columna son concentraciones absolutas en la unidad de x (la
    única probada es -2 = kBq/mL), los valores negativos se descartan y las unidades de actividad
    total (-4 a -6) se rechazan. No se asume que otras versiones se comporten igual."""
    for linea in texto.splitlines():
        m = LINEA_UNIDADES.match(linea)
        if m:
            return int(m[1])
    return 0


def normalizar(nombre):
    """Ignora mayúsculas, guiones bajos y espacios sobrantes. No adivina sinónimos."""
    return " ".join(nombre.replace("_", " ").lower().split())


def leer_zub(texto):
    """Lee la Section 1. Devuelve (lineas, entradas, indice_fin_de_seccion)."""
    lineas = texto.splitlines()
    cabeceras = [i for i, l in enumerate(lineas) if "Code Section" in l]
    if not cabeceras:
        raise ValueError("El .zub no tiene ninguna línea 'Code Section'.")
    inicio = cabeceras[0]
    fin = cabeceras[1] if len(cabeceras) > 1 else len(lineas)
    entradas, errores = {}, []
    for i in range(inicio + 1, fin):
        if not lineas[i].strip() or lineas[i].lstrip().startswith("!") or LINEA_UNIDADES.match(lineas[i]):
            continue
        m = LINEA_ZUB.match(lineas[i])
        if not m:
            errores.append(f"Línea {i + 1} del .zub no reconocida: {lineas[i]!r}")
            continue
        nombre, codigo, densidad, actividad = m[1].strip(), int(m[2]), float(m[3]), float(m[4])
        if codigo in entradas:
            errores.append(f"Código {codigo} repetido en el .zub: "
                           f"{entradas[codigo]['nombre']} / {nombre}")
        entradas[codigo] = dict(nombre=nombre, densidad=densidad, actividad=actividad, linea=i)
    exterior = entradas.get(0)
    if exterior is None:
        errores.append("Falta el código 0 (exterior) en la Section 1.")
    elif exterior["densidad"] or exterior["actividad"]:
        errores.append("El código 0 (exterior) debe tener densidad 0 y actividad 0.")
    if errores:
        raise ValueError("\n".join(errores))
    return lineas, entradas, fin


def _entero(valor, que):
    valor = (valor or "").strip()
    if not valor:
        return None
    if not valor.isdigit():
        raise ValueError(f"{que}: se esperaba un entero no negativo y dice {valor!r}")
    return int(valor)


def leer_tabla(ruta):
    """Tabla CSV: segmento;codigo;prioridad;densidad;actividad;nombre_zub;..."""
    try:
        with open(ruta, encoding="utf-8-sig", newline="") as f:
            texto = f.read()
    except UnicodeDecodeError:
        with open(ruta, encoding="cp1252", newline="") as f:
            texto = f.read()
    primera = texto.split("\n", 1)[0]
    separador = ";" if ";" in primera else ","
    lector = csv.DictReader(texto.splitlines(), delimiter=separador)
    faltan = {"segmento", "codigo", "prioridad"} - set(lector.fieldnames or [])
    if faltan:
        raise ValueError(f"Faltan columnas en la tabla: {sorted(faltan)}")
    tabla = {}
    for fila in lector:
        clave = normalizar(fila["segmento"] or "")
        if not clave:
            continue
        if clave in tabla:
            raise ValueError(f"Segmento repetido en la tabla: {fila['segmento']}")
        tabla[clave] = fila
    return tabla


def planificar(segmentos, tabla, entradas, actividad_cero=False, exigir_valores=True):
    """segmentos: lista [(id, nombre)] en el orden de Slicer.

    Devuelve (plan ordenado por prioridad, omitidos, estructuras por código).
    Junta todos los errores antes de detenerse.

    exigir_valores=False (etapa 2): un código que no está en el .zub no necesita densidad ni
    actividad en la tabla (la densidad sale de la CT y la actividad del perfil de actividad);
    alcanza con 'nombre_zub' o, si falta, el nombre del segmento. `entradas` puede estar vacío.
    """
    plan, omitidos, usados, errores = [], [], {}, []
    for orden, (sid, nombre) in enumerate(segmentos):
        fila = tabla.get(normalizar(nombre))
        if fila is None:
            errores.append(f"'{nombre}': no figura en la tabla.")
            continue
        texto = (fila["codigo"] or "").strip().lower()
        if texto == "omitir":
            omitidos.append(nombre)
            continue
        try:
            codigo = _entero(texto, f"'{nombre}', codigo")
            prioridad = _entero(fila["prioridad"], f"'{nombre}', prioridad")
            densidad = _entero(fila.get("densidad"), f"'{nombre}', densidad")
            actividad = _entero(fila.get("actividad"), f"'{nombre}', actividad")
        except ValueError as e:
            errores.append(str(e))
            continue
        if codigo is None:
            errores.append(f"'{nombre}': sin código (escriba un número u 'omitir').")
            continue
        if not 1 <= codigo <= 255:
            errores.append(f"'{nombre}': el código {codigo} está fuera de 1-255.")
            continue
        base = entradas.get(codigo)
        if codigo not in usados:
            if base:
                usados[codigo] = dict(nombre=base["nombre"], densidad=base["densidad"],
                                      actividad=0 if actividad_cero else base["actividad"],
                                      nueva=False, fijados={})
            else:
                etiqueta = (fila.get("nombre_zub") or "").strip() or nombre
                usados[codigo] = dict(nombre=etiqueta[:25], densidad=None,
                                      actividad=0 if actividad_cero else None,
                                      nueva=True, fijados={})
        u = usados[codigo]
        for campo, valor in (("densidad", densidad), ("actividad", actividad)):
            if valor is None:
                continue
            if u["fijados"].get(campo, valor) != valor:
                errores.append(f"Código {codigo}: dos valores distintos de {campo}.")
            u["fijados"][campo] = valor
            u[campo] = valor
        plan.append(dict(id=sid, nombre=nombre, codigo=codigo,
                         prioridad=10 if prioridad is None else prioridad, orden=orden))
    for codigo, u in usados.items():
        if exigir_valores and (u["densidad"] is None or u["actividad"] is None):
            errores.append(f"Código {codigo} ('{u['nombre']}') no está en el .zub: "
                           "complete densidad y actividad en la tabla.")
    if errores:
        raise ValueError("\n".join(errores))
    plan.sort(key=lambda p: (p["prioridad"], p["orden"]))
    return plan, omitidos, usados


def componer(forma, plan, obtener_mascara):
    """Pinta en orden de prioridad: lo posterior sobrescribe a lo anterior."""
    fantoma = np.zeros(forma, dtype=np.uint8)
    dueno = np.zeros(forma, dtype=np.uint16)   # qué paso del plan pintó cada vóxel
    superposiciones, vacios = [], []
    for n, paso in enumerate(plan, start=1):
        mascara = np.asarray(obtener_mascara(paso["id"])) > 0
        if mascara.shape != tuple(forma):
            raise ValueError(f"'{paso['nombre']}': la máscara no coincide con la grilla de la CT.")
        if not mascara.any():
            vacios.append(paso["nombre"])
            continue
        previos, cuenta = np.unique(dueno[mascara], return_counts=True)
        for p, c in zip(previos, cuenta):
            if p:
                superposiciones.append((plan[p - 1]["nombre"], paso["nombre"], int(c)))
        fantoma[mascara] = paso["codigo"]
        dueno[mascara] = n
    return fantoma, superposiciones, vacios


def orientar(arreglo, ijk_a_ras, tolerancia=1e-3):
    """Reordena un arreglo de Slicer [k, j, i] a [corte, fila, columna] con
    corte creciente hacia Inferior (primero el más cefálico),
    fila creciente hacia Posterior y columna creciente hacia Left.
    Solo permuta e invierte ejes: no interpola.
    Devuelve (arreglo, tamaño de vóxel en mm [corte, fila, columna]).
    """
    m = np.asarray(ijk_a_ras, dtype=float)[:3, :3]
    columnas = m[:, ::-1]                      # vectores de los ejes k, j, i
    paso = np.linalg.norm(columnas, axis=0)
    direccion = columnas / paso
    mundo = np.argmax(np.abs(direccion), axis=0)   # 0=R, 1=A, 2=S
    signos = direccion[mundo, range(3)]
    if sorted(mundo) != [0, 1, 2] or np.any(np.abs(np.abs(signos) - 1) > tolerancia):
        raise ValueError("La CT es oblicua. Esta versión no remuestrea: no se exporta.")
    ejes = [list(mundo).index(w) for w in (2, 1, 0)]   # S, A, R
    salida = np.transpose(arreglo, ejes)
    for destino, origen in enumerate(ejes):
        if signos[origen] > 0:   # debe crecer hacia I, P, L (negativos en RAS)
            salida = np.flip(salida, axis=destino)
    return np.ascontiguousarray(salida), [float(paso[a]) for a in ejes]
