import numpy as np, pytest, sys
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__file__), "..", "..", "SimindDosArchivos"))
from SimindDosLib.actividad import repartir_actividad, elegir_etiquetas, etiquetas_directas
VOX = 0.9765625**2*3/1000     # mL por vóxel del caso de prueba

def caso(tipo_hig="absoluto"):
    return [dict(nombre="higado",  voxeles=539775, tipo="absoluto", mbq=10.0),
            dict(nombre="rinones", voxeles=91689,  tipo="absoluto", mbq=2.0),
            dict(nombre="bazo",    voxeles=641,    tipo="absoluto", mbq=1.0)]

def test_todas_absolutas_recalcula_indice25():
    filas, a_tot, av = repartir_actividad(caso(), 99.0, VOX)
    assert a_tot == pytest.approx(13.0) and any("Índice 25" in a for a in av)
    filas, res, av = elegir_etiquetas(filas, a_tot)
    et = {f["nombre"]: f["etiqueta"] for f in filas}
    assert et == {"higado": 20, "rinones": 24, "bazo": 1684}          # = ejemplo mostrado a Luis
    assert res["suma_valores"] == 14075480 and res["tolerancia_cumplida"]
    for f in filas: assert abs(f["error_rel"]) <= 0.025
    assert sum(f["actividad_real_mbq"] for f in filas) == pytest.approx(13.0)

def test_regla_propia_mezcla_absolutas_y_relativas():
    # riñones absolutos (concentración), hígado y bazo relativos; Índice 25 = 13 MBq
    est = [dict(nombre="rinones", voxeles=91689, tipo="absoluto", conc_mbq_ml=0.0076),
           dict(nombre="higado",  voxeles=539775, tipo="relativo", valor=20),
           dict(nombre="bazo",    voxeles=641,    tipo="relativo", valor=1684)]
    filas, a_tot, av = repartir_actividad(est, 13.0, VOX)
    f = {x["nombre"]: x for x in filas}
    a_rin = 0.0076 * 91689 * VOX
    assert f["rinones"]["actividad_mbq"] == pytest.approx(a_rin)
    rem = 13.0 - a_rin
    w_h, w_b = 20*539775*VOX, 1684*641*VOX
    assert f["higado"]["actividad_mbq"] == pytest.approx(rem*w_h/(w_h+w_b))
    assert f["bazo"]["actividad_mbq"]   == pytest.approx(rem*w_b/(w_h+w_b))
    assert sum(x["actividad_mbq"] for x in filas) == pytest.approx(13.0)   # conserva el total
    assert a_tot == 13.0

def test_absolutas_superan_el_total():
    with pytest.raises(ValueError, match="superan"):
        repartir_actividad(caso()+[dict(nombre="x", voxeles=10, tipo="relativo", valor=1)], 5.0, VOX)

def test_modo_directo_etiqueta_igual_al_valor_y_suma_confirmada_con_res():
    est = [dict(nombre="bazo", voxeles=641, tipo="relativo", valor=10),
           dict(nombre="rinones", voxeles=91689, tipo="relativo", valor=5),
           dict(nombre="higado", voxeles=539775, tipo="relativo", valor=20),
           dict(nombre="estomago", voxeles=160182, tipo="relativo", valor=2)]
    filas, a_tot, _ = repartir_actividad(est, 1.0, VOX)
    filas, res, _ = etiquetas_directas(filas, a_tot)
    assert [f["etiqueta"] for f in filas] == [10, 5, 20, 2]
    assert res["suma_valores"] == 11580719          # PhotonsPerProj de tu festejo.res
    assert sum(f["actividad_real_mbq"] for f in filas) == pytest.approx(1.0)

def test_modo_directo_rechaza_decimales():
    filas, a, _ = repartir_actividad([dict(nombre="a", voxeles=5, tipo="relativo", valor=2.5)], 1.0, VOX)
    with pytest.raises(ValueError): etiquetas_directas(filas, a)

def test_relativas_con_escala_automatica_conserva_proporciones():
    est = [dict(nombre="a", voxeles=1000, tipo="relativo", valor=1.0),
           dict(nombre="b", voxeles=500,  tipo="relativo", valor=3.37)]
    filas, a, _ = repartir_actividad(est, 2.0, VOX)
    filas, res, _ = elegir_etiquetas(filas, a)
    conc = [f["conc_mbq_ml"] for f in filas]
    assert conc[1]/conc[0] == pytest.approx(3.37)
    assert filas[1]["etiqueta"]/filas[0]["etiqueta"] == pytest.approx(3.37, rel=0.03)
    assert all(abs(f["error_rel"]) <= 0.025 for f in filas)

def test_tolerancia_estricta_sube_las_etiquetas():
    f1,a,_ = repartir_actividad(caso(), None, VOX); _,r1,_ = elegir_etiquetas(f1, a, 0.025)
    f2,a,_ = repartir_actividad(caso(), None, VOX); _,r2,_ = elegir_etiquetas(f2, a, 0.002)
    assert r2["suma_valores"] >= r1["suma_valores"] and r2["error_max"] <= 0.002

def test_rango_imposible_avisa_o_falla():
    est = [dict(nombre="a", voxeles=100, tipo="absoluto", mbq=1e-9),
           dict(nombre="b", voxeles=100, tipo="absoluto", mbq=1e3)]
    filas, a, _ = repartir_actividad(est, None, VOX)
    with pytest.raises(ValueError, match="demasiado grande"):
        elegir_etiquetas(filas, a)

def test_estructura_sin_actividad_queda_en_cero():
    est = caso()+[dict(nombre="pulmon", voxeles=1000, tipo="absoluto", mbq=0.0)]
    filas, a, _ = repartir_actividad(est, None, VOX); filas,res,_ = elegir_etiquetas(filas, a)
    assert [f["etiqueta"] for f in filas if f["nombre"]=="pulmon"] == [0]

def test_validaciones():
    with pytest.raises(ValueError): repartir_actividad([dict(nombre="a", voxeles=5, tipo="absoluto")], 1, VOX)
    with pytest.raises(ValueError): repartir_actividad([dict(nombre="a", voxeles=0, tipo="relativo", valor=1)], 1, VOX)


# ---- lector del .zub tolerante y unidades (14 a 20/12)
def test_zub_tolerante_y_unidades():
    from SimindDosLib import nucleo, dosarchivos as da
    texto = ("activity_units = -2\n!===\n== V4.3 Code Section 1 mi_fantoma!======!\n!Name ID Density Activity\n"
             "Fondo                  0        0.0          0.0\nHigado                 30    1060.0        -15.0\n"
             "Lesion                 45    1050.0        -45.5\nBlando                 1     1000.0          1.0\n")
    lineas, ent, fin = nucleo.leer_zub(texto)
    assert nucleo.leer_unidades(texto) == -2 and set(ent) == {0, 30, 45, 1} and ent[45]["actividad"] == -45.5
    # la línea de unidades también puede estar después del encabezado
    t2 = texto.replace("activity_units = -2\n", "").replace("!Name ID", "activity_units=-6\n!Name ID")
    assert nucleo.leer_unidades(t2) == -6 and set(nucleo.leer_zub(t2)[1]) == {0, 30, 45, 1}
    assert nucleo.leer_unidades("== V8.0 Code Section 1\nx 1 1000 1\n") == 0

def test_unidades_equivalentes():
    from SimindDosLib import dosarchivos as da
    base = {"1 MBq": ("MBq", 1.0), "1000 kBq": ("kBq", 1000), "1e6 Bq": ("Bq", 1e6)}
    for u, v in base.values():
        e = da.fila_a_estructura(dict(tipo="absoluto", valor=str(v), unidad=u), "x", 10)
        assert abs(e["mbq"] - 1.0) < 1e-12
    for u, v in (("kBq/mL", 3.81), ("Bq/mL", 3810), ("MBq/mL", 0.00381)):
        e = da.fila_a_estructura(dict(tipo="absoluto", valor=str(v), unidad=u), "x", 10)
        assert abs(e["conc_mbq_ml"] - 0.00381) < 1e-12
