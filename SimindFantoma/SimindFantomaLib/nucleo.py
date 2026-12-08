"""Núcleo de SimindFantoma: solo Python y NumPy, sin Slicer (se puede probar aparte)."""
import csv
import re

import numpy as np

CABECERA_TABLA = "segmento;codigo;prioridad;densidad;actividad;nombre_zub;estado;nota"


class SegmentosFaltantes(ValueError):
    """Hay segmentos que no figuran en la tabla CSV. Lleva la lista para poder
    escribir un archivo con las filas por completar."""

    def __init__(self, faltantes, otros_errores=()):
        self.faltantes = list(faltantes)
        self.otros_errores = list(otros_errores)
        lista = "\n".join(f"  - {n}" for n in self.faltantes)
        texto = (f"{len(self.faltantes)} segmento(s) de la segmentación NO figuran en la "
                 f"tabla CSV:\n{lista}\n\n"
                 "Qué hacer (elija una):\n"
                 "  A) Agregue una fila por segmento a la tabla CSV: el nombre tal como "
                 "aparece arriba, y en la 2.ª columna el código del .zub (un número de "
                 "1 a 255) o la palabra 'omitir'. Copie la prioridad de una fila parecida "
                 "(normalmente 10). Se puede partir del archivo de filas faltantes que se "
                 "guarda en la carpeta de salida, si el módulo pudo escribirlo.\n"
                 "  B) Marque la casilla 'Omitir segmentos que no figuran en la tabla': "
                 "esos segmentos no se pintan y sus vóxeles quedan con código 0 "
                 "(se informan en el resumen y en el archivo _datos.json).")
        if self.otros_errores:
            texto += "\n\nOtros problemas:\n" + "\n".join(self.otros_errores)
        super().__init__(texto)


def filas_faltantes_csv(faltantes):
    """Texto CSV con una fila por segmento faltante, listo para completar el código."""
    filas = [CABECERA_TABLA] + [f"{n};;10;;;;por completar;" for n in faltantes]
    return "\r\n".join(filas) + "\r\n"


LINEA_ZUB = re.compile(r"^(.+?)\s+(\d+)\s+(\d+)\s+(\d+)\s*$")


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
        if not lineas[i].strip():
            continue
        m = LINEA_ZUB.match(lineas[i])
        if not m:
            errores.append(f"Línea {i + 1} del .zub no reconocida: {lineas[i]!r}")
            continue
        nombre, codigo, densidad, actividad = m[1].strip(), int(m[2]), int(m[3]), int(m[4])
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


def planificar(segmentos, tabla, entradas, actividad_cero=False, omitir_no_listados=False):
    """segmentos: lista [(id, nombre)] en el orden de Slicer.

    Devuelve (plan ordenado por prioridad, omitidos, estructuras por código,
    no_listados). Junta todos los errores antes de detenerse.
    Si un segmento no figura en la tabla: con omitir_no_listados=False se detiene
    (SegmentosFaltantes); con True no se pinta y queda en la lista no_listados.
    """
    plan, omitidos, usados, errores, no_listados = [], [], {}, [], []
    for orden, (sid, nombre) in enumerate(segmentos):
        fila = tabla.get(normalizar(nombre))
        if fila is None:
            no_listados.append(nombre)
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
        if u["densidad"] is None or u["actividad"] is None:
            errores.append(f"Código {codigo} ('{u['nombre']}') no está en el .zub: "
                           "complete densidad y actividad en la tabla.")
    if no_listados and not omitir_no_listados:
        raise SegmentosFaltantes(no_listados, errores)
    if errores:
        raise ValueError("\n".join(errores))
    plan.sort(key=lambda p: (p["prioridad"], p["orden"]))
    return plan, omitidos, usados, (no_listados if omitir_no_listados else [])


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


def escribir_zub(lineas, entradas, fin, usados, actividad_cero=False):
    """Copia del .zub: solo cambian las líneas modificadas y se agregan las nuevas."""
    def formato(nombre, codigo, densidad, actividad):
        return f"{nombre:<26}{codigo:>3}  {densidad:04d}   {actividad}"

    salida, nuevas = list(lineas), []
    if actividad_cero:   # toda la Section 1, también las estructuras que no se usan
        for e in entradas.values():
            salida[e["linea"]] = re.sub(r"\d+(\s*)$", r"0\1", lineas[e["linea"]])
    for codigo, u in sorted(usados.items()):
        texto = formato(u["nombre"], codigo, u["densidad"], u["actividad"])
        if u["nueva"]:
            nuevas.append(texto)
        else:
            e = entradas[codigo]
            previa = 0 if actividad_cero else e["actividad"]
            if (e["densidad"], previa) != (u["densidad"], u["actividad"]):
                salida[e["linea"]] = texto
    salida[fin:fin] = nuevas
    return "\r\n".join(salida) + "\r\n"
