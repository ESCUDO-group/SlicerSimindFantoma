"""Pruebas de la versión 0.4: .zub opcional y regeneración del .smi sin recalcular el .dmi."""
import os, sys
import numpy as np, pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "SimindDosArchivos"))
from SimindDosLib import nucleo, densidad, dosarchivos as da

TABLA = os.path.join(os.path.dirname(__file__), "tabla_mini.csv")


def _tabla(tmp_path):
    ruta = tmp_path / "t.csv"
    ruta.write_text("segmento;codigo;prioridad;densidad;actividad;nombre_zub;estado;nota\n"
                    "liver;12;10;;;liver;x;\nspleen;31;10;;;;x;\nurinary bladder;40;10;;;bladder;x;\n"
                    "left femur;8;10;;;long bones;x;\nright femur;8;10;;;long bones;x;\n"
                    "cyst;omitir;;;;;x;\n", encoding="utf-8")
    return str(ruta)


def test_planificar_sin_zub_no_exige_valores(tmp_path):
    seg = [(0, "liver"), (1, "spleen"), (2, "left femur"), (3, "right femur"), (4, "cyst")]
    tabla = nucleo.leer_tabla(_tabla(tmp_path))
    plan, omitidos, usados = nucleo.planificar(seg, tabla, {}, True, exigir_valores=False)
    assert omitidos == ["cyst"] and sorted(usados) == [8, 12, 31]
    # nombre_zub si existe; si no, el del segmento
    assert usados[8]["nombre"] == "long bones" and usados[31]["nombre"] == "spleen"
    est, plan2 = da.definir_estructuras(plan, usados)
    assert [e["nombre"] for e in est] == ["liver", "spleen", "long bones"]
    assert est[2]["segmentos"] == ["left femur", "right femur"]


def test_planificar_exigente_sigue_igual_en_etapa1(tmp_path):
    tabla = nucleo.leer_tabla(_tabla(tmp_path))
    with pytest.raises(ValueError, match="no está en el .zub"):
        nucleo.planificar([(0, "liver")], tabla, {})


def _caso():
    rng = np.random.default_rng(1)
    hu = np.full((20, 40, 40), -1000.0)
    hu[:, 8:32, 8:32] = 20.0
    ids = np.zeros(hu.shape, np.uint8)
    ids[3:15, 10:20, 10:20] = 1
    ids[3:15, 22:30, 22:30] = 2
    est = [dict(clave="12", nombre="liver", segmentos=["liver"]),
           dict(clave="31", nombre="spleen", segmentos=["spleen"])]
    return hu, ids, est


def test_asignar_actividad_reutiliza_la_base_y_coincide_con_construir():
    hu, ids, est = _caso()
    curva = densidad.cargar_curva(None)
    voxel = [3.0, 1.0, 1.0]
    perfil1 = {"12": dict(tipo="relativo", valor="20"), "31": dict(tipo="relativo", valor="10"),
               da.ID_FONDO: dict(tipo="relativo", valor="0")}
    perfil2 = {"12": dict(tipo="absoluto", valor="2", unidad="MBq"), "31": dict(tipo="relativo", valor="5"),
               da.ID_FONDO: dict(tipo="relativo", valor="1")}
    base = da.preparar_mapas(hu, ids, voxel, est, curva)
    copia = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in base.items()}
    r1 = da.asignar_actividad(base, perfil1, 1.0)
    r2 = da.asignar_actividad(base, perfil2, 5.0)
    # la base no se modifica y el .dmi es el mismo
    for k in ("dmi", "ids", "mascara"):
        assert np.array_equal(base[k], copia[k])
    assert np.array_equal(r1["dmi"], r2["dmi"]) and not np.array_equal(r1["smi"], r2["smi"])
    # equivale a construir de cero
    c2 = da.construir(hu, ids, voxel, est, perfil2, 5.0, curva)
    assert np.array_equal(c2["smi"], r2["smi"]) and np.array_equal(c2["dmi"], r2["dmi"])
    assert c2["a_total"] == r2["a_total"]
    # la actividad pedida se respeta en la estructura absoluta (2 MBq en el hígado)
    h = [f for f in r2["filas"] if f["nombre"] == "liver"][0]
    assert h["actividad_mbq"] == pytest.approx(2.0)
    assert abs(h["error_rel"]) <= 0.025


def test_escribir_solo_smi(tmp_path):
    hu, ids, est = _caso()
    curva = densidad.cargar_curva(None)
    base = da.preparar_mapas(hu, ids, [3.0, 1.0, 1.0], est, curva)
    perfil = {"12": dict(tipo="relativo", valor="20"), "31": dict(tipo="relativo", valor="10"),
              da.ID_FONDO: dict(tipo="relativo", valor="0")}
    r = da.asignar_actividad(base, perfil, 1.0)
    rutas = da.rutas_salida(str(tmp_path / "x"), True)
    assert "dmi" not in rutas and "smi" in rutas
    texto = da.informe_texto(r, hu.shape, [3.0, 1.0, 1.0], list(rutas.values()), True)
    assert "REGENERADO" in texto and "convención de este módulo" in texto
    da.escribir(str(tmp_path / "x"), r, texto, {"ok": 1}, [], True)
    assert not (tmp_path / "x.dmi").exists()
    leido = np.fromfile(rutas["smi"], "<i2")
    assert np.array_equal(leido, r["smi"].ravel()) and int(leido.sum()) == r["resumen"]["suma_valores"]
    with pytest.raises(ValueError, match="No se sobrescriben"):
        da.escribir(str(tmp_path / "x"), r, texto, {"ok": 1}, [], True)
