"""Pruebas automáticas (pytest) del Neighbor-Joining propio.  Ejecutar:  python -m pytest -q"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from arboles import (a_newick, biparticiones, canonica, enraizar_punto_medio, hojas,  # noqa: E402
                     leer_newick, matriz_entre_hojas, profundidades_hojas, topologia)
from neighbor_joining import elegir_par, leer_matriz, neighbor_joining, validar_matriz  # noqa: E402
from verificar_y_comparar import (arbol_aditivo_aleatorio, biopython_arbol,  # noqa: E402
                                  comparar_aristas, matriz_y_aristas_reales,
                                  prueba_cuarteto_ramas_largas, prueba_matriz_pequena, upgma)

DOCENTE = Path(__file__).resolve().parents[1] / "material_docente"
ABCD = (list("ABCD"), np.array([[0, 5, 9, 9], [5, 0, 10, 10], [9, 10, 0, 8], [9, 10, 8, 0]], float))


# ----------------------------------------------------------------------- validación
def test_matriz_valida_se_acepta():
    nombres, D = ABCD
    assert validar_matriz(nombres, D).shape == (4, 4)


@pytest.mark.parametrize("cambio, mensaje", [
    (lambda D: D[:, :3], "cuadrada"),
    (lambda D: D + np.eye(4) * 0.5, "diagonal"),
    (lambda D: np.where(np.eye(4) == 1, 0, -D), "negativ"),
    (lambda D: np.triu(D) + 0.1 * np.tril(np.ones((4, 4)), -1), "simétrica"),
    (lambda D: np.where((np.arange(4)[:, None] == 0) & (np.arange(4)[None, :] == 1), np.nan, D),
     "finitos"),
    (lambda D: np.where((np.arange(4)[:, None] == 0) & (np.arange(4)[None, :] == 1), np.inf, D),
     "finitos"),
])
def test_matrices_invalidas_se_rechazan(cambio, mensaje):
    nombres, D = ABCD
    with pytest.raises(ValueError, match=mensaje):
        validar_matriz(nombres, cambio(D.copy()))


def test_etiquetas_repetidas_y_pocos_taxones():
    nombres, D = ABCD
    with pytest.raises(ValueError, match="repetidas"):
        validar_matriz(["A", "A", "C", "D"], D)
    with pytest.raises(ValueError, match="al menos 3"):
        validar_matriz(["A", "B"], D[:2, :2])


def test_tolerancia_numerica():
    nombres, D = ABCD
    D = D.copy()
    D[0, 1] += 1e-10  # asimetría por redondeo: aceptable
    assert validar_matriz(nombres, D)[0, 1] == pytest.approx(validar_matriz(nombres, D)[1, 0])


def test_lectura_csv_cox1():
    nombres, D = leer_matriz(DOCENTE / "distancias.csv")
    assert nombres[0] == "Homo sapiens" and D.shape == (5, 5)
    assert D[0, 1] == pytest.approx(0.086900130)


# ------------------------------------------------------------------- algoritmo y Newick
def test_matriz_pequena_resultado_conocido():
    resultado = prueba_matriz_pequena()
    assert resultado["ok"]
    assert resultado["r_i_paso1"] == [23.0, 25.0, 27.0, 27.0]
    assert resultado["Q_AB_paso1"] == resultado["Q_CD_paso1"] == -38.0


def test_tres_taxones_union_final():
    raiz, registro = neighbor_joining(list("XYZ"), np.array([[0, 3, 4], [3, 0, 5], [4, 5, 0.]]))
    assert len(registro) == 1
    assert sorted(h.longitud for h in raiz.hijos) == pytest.approx([1, 2, 3])


def test_aditivas_aleatorias_exactas():
    rng = np.random.default_rng(7)
    for _ in range(40):
        nombres, aristas = arbol_aditivo_aleatorio(int(rng.integers(4, 11)), rng)
        D, reales = matriz_y_aristas_reales(nombres, aristas)
        raiz, _ = neighbor_joining(nombres, D)
        obtenido = biparticiones(raiz)
        assert set(obtenido) == set(reales)
        assert max(abs(obtenido[k] - reales[k]) for k in reales) < 1e-9


def test_igual_que_biopython_en_matrices_ruidosas():
    rng = np.random.default_rng(11)
    for _ in range(40):
        nombres, aristas = arbol_aditivo_aleatorio(int(rng.integers(5, 10)), rng)
        D, _ = matriz_y_aristas_reales(nombres, aristas)
        ruido = rng.uniform(0, 0.3, D.shape)
        D = D + (ruido + ruido.T) / 2
        np.fill_diagonal(D, 0)
        propio, _ = neighbor_joining(nombres, D)
        ref, patr = biopython_arbol(nombres, D)
        misma, dif = comparar_aristas(propio, ref)
        assert misma and dif < 1e-9
        assert np.abs(matriz_entre_hojas(propio, nombres) - patr).max() < 1e-9


def test_topologia_independiente_del_orden_de_entrada():
    rng = np.random.default_rng(3)
    nombres, aristas = arbol_aditivo_aleatorio(8, rng)
    D, _ = matriz_y_aristas_reales(nombres, aristas)
    ruido = rng.uniform(0, 0.2, D.shape)
    D = D + (ruido + ruido.T) / 2
    np.fill_diagonal(D, 0)
    base, _ = neighbor_joining(nombres, D)
    for _ in range(5):
        p = rng.permutation(8)
        otro, _ = neighbor_joining([nombres[i] for i in p], D[np.ix_(p, p)])
        assert topologia(otro) == topologia(base)


def test_newick_ida_y_vuelta():
    raiz, _ = neighbor_joining(*ABCD)
    texto = a_newick(raiz)
    assert a_newick(leer_newick(texto)) == texto
    assert sorted(hojas(leer_newick(texto))) == list("ABCD")


def test_newick_malformado():
    with pytest.raises(ValueError):
        leer_newick("(A:1,B:2")
    with pytest.raises(ValueError):
        leer_newick("(A:1,(B:2,C:3);")


def test_empate_estructural_con_cuatro_nodos():
    Q = np.array([[np.nan, -38, -32, -32], [-38, np.nan, -32, -32],
                  [-32, -32, np.nan, -38], [-32, -32, -38, np.nan]])
    i, j, empates = elegir_par(Q)
    assert (i, j) == (0, 1) and empates == [(0, 1), (2, 3)]


def test_no_trunca_ramas_negativas():
    # Matriz que viola la desigualdad triangular: aparece una rama negativa y se conserva
    # (truncarla alteraría las distancias que el árbol reproduce).
    D = np.array([[0, 1, 5.], [1, 0, 1], [5, 1, 0]])
    raiz, _ = neighbor_joining(list("ABC"), D)
    assert min(h.longitud for h in raiz.hijos) < 0
    assert matriz_entre_hojas(raiz, list("ABC")) == pytest.approx(D)


# ------------------------------------------------------------- UPGMA, raíz y comparación
def test_cuarteto_ramas_largas_nj_acierta_y_upgma_no():
    r = prueba_cuarteto_ramas_largas()
    assert r["NJ_correcto"] and not r["UPGMA_correcto"]


def test_upgma_propio_igual_al_docente_en_cox1():
    nombres, D = leer_matriz(DOCENTE / "distancias.csv")
    docente = leer_newick((DOCENTE / "arbol-upgma.nwk").read_text(encoding="utf-8"))
    misma, dif = comparar_aristas(docente, upgma(nombres, D))
    assert misma and dif < 1e-8


def test_upgma_propio_igual_a_scipy():
    scipy = pytest.importorskip("scipy.cluster.hierarchy")
    from scipy.spatial.distance import squareform
    nombres, D = leer_matriz(DOCENTE / "distancias.csv")
    alturas = scipy.linkage(squareform(D), "average")[:, 2] / 2
    assert max(profundidades_hojas(upgma(nombres, D)).values()) == pytest.approx(alturas[-1])


def test_enraizado_punto_medio_conserva_distancias():
    nombres, D = leer_matriz(DOCENTE / "distancias.csv")
    raiz, _ = neighbor_joining(nombres, D)
    nn = [n.replace(" ", "_") for n in nombres]
    enraizado, extremos = enraizar_punto_medio(raiz)
    assert matriz_entre_hojas(enraizado, nn) == pytest.approx(matriz_entre_hojas(raiz, nn))
    assert topologia(enraizado) == topologia(raiz)
    prof = profundidades_hojas(enraizado)
    assert prof[extremos[0]] == pytest.approx(prof[extremos[1]])


def test_canonica():
    assert canonica("AB", "ABCD") == frozenset("CD")
    assert canonica("CD", "ABCD") == frozenset("CD")
