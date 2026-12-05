"""Práctica A - Verificación del NJ propio y comparación con UPGMA.

Ejecuta, con las mismas distancias p de COX1:
  1. Pruebas con matrices pequeñas cuyo resultado se conoce de antemano.
  2. Pruebas masivas: árboles aditivos aleatorios y matrices ruidosas contra Biopython NJ.
  3. Comparación NJ propio / Biopython NJ / UPGMA docente (topología, ramas, ajuste, raíz);
     el UPGMA docente se audita con un UPGMA ponderado propio.
  4. Comprobaciones complementarias (reloj molecular, aditividad, corrección de Jukes-Cantor,
     posiciones de codón) y generación de figuras y tablas LaTeX para el informe.

Biopython se usa SOLO como referencia independiente del NJ (DistanceTreeConstructor.nj).
Salidas: resultados/verificacion.json, resultados/comparacion/*.csv, resultados/cifras.tex,
figuras/*.pdf|png
"""

from __future__ import annotations

import csv
import itertools
import json
from pathlib import Path

import numpy as np

from arboles import (Nodo, a_newick, biparticiones, canonica, dibujar_filograma, dibujar_sin_raiz,
                     enraizar_punto_medio, etiqueta_corta, hojas, leer_newick,
                     matriz_entre_hojas, normalizar_nombre, profundidades_hojas, topologia)
from neighbor_joining import leer_matriz, neighbor_joining

RAIZ = Path(__file__).resolve().parent
DOCENTE = RAIZ / "material_docente"
RESULTADOS = RAIZ / "resultados"
FIGURAS = RAIZ / "figuras"
TOL = 1e-9


# ------------------------------------------------------------------- referencias Biopython
def _clado_a_nodo(clado, es_raiz=False):
    hijos = [_clado_a_nodo(c) for c in clado.clades]
    longitud = 0.0 if es_raiz else float(clado.branch_length or 0.0)
    return Nodo(None if hijos else clado.name, longitud, hijos)


def biopython_arbol(nombres, D, metodo="nj"):
    """Árbol de referencia de Biopython convertido a Nodo + matriz de distancias entre hojas
    calculada por la propia Biopython (comprobación independiente)."""
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

    nn = [normalizar_nombre(n) for n in nombres]
    dm = DistanceMatrix(nn, [[float(D[i, j]) for j in range(i + 1)] for i in range(len(nn))])
    constructor = DistanceTreeConstructor()
    arbol = constructor.nj(dm) if metodo == "nj" else constructor.upgma(dm)
    patr = np.array([[0.0 if a == b else arbol.distance(a, b) for b in nn] for a in nn])
    return _clado_a_nodo(arbol.root, es_raiz=True), patr


def upgma(nombres, D):
    """UPGMA (Sokal y Michener, 1958) con media ponderada por tamaño de grupo.

    Implementación propia SOLO para auditar el código docente. No se usa
    DistanceTreeConstructor.upgma de Biopython porque promedia con pesos iguales (WPGMA).
    """
    D = np.array(D, dtype=float)
    grupos = [[Nodo(normalizar_nombre(n)), 1, 0.0] for n in nombres]  # nodo, tamaño, altura
    while len(grupos) > 1:
        i_s, j_s = np.triu_indices(len(grupos), 1)
        k = int(np.argmin(D[i_s, j_s]))
        i, j = int(i_s[k]), int(j_s[k])
        altura = D[i, j] / 2
        (ni, ti, hi), (nj, tj, hj) = grupos[i], grupos[j]
        ni.longitud, nj.longitud = altura - hi, altura - hj
        resto = [m for m in range(len(grupos)) if m not in (i, j)]
        nuevo = (ti * D[i, resto] + tj * D[j, resto]) / (ti + tj)
        D_nueva = np.zeros((len(resto) + 1,) * 2)
        D_nueva[:-1, :-1] = D[np.ix_(resto, resto)]
        D_nueva[-1, :-1] = D_nueva[:-1, -1] = nuevo
        grupos = [grupos[m] for m in resto] + [[Nodo(None, 0.0, [ni, nj]), ti + tj, altura]]
        D = D_nueva
    return grupos[0][0]


def ajuste(D_obs, D_arbol):
    """Residuos (distancia del árbol - distancia observada) sobre los pares i<j."""
    i, j = np.triu_indices(len(D_obs), 1)
    res = (D_arbol - D_obs)[i, j]
    return {"SCR": float((res ** 2).sum()), "RECM": float(np.sqrt((res ** 2).mean())),
            "max_abs": float(np.abs(res).max()), "media_abs": float(np.abs(res).mean())}


def comparar_aristas(a, b):
    """Compara dos árboles (cualquier raíz) arista a arista. Devuelve (misma_topologia, dif_max)."""
    ba, bb = biparticiones(a), biparticiones(b)
    if set(ba) != set(bb):
        return False, float("inf")
    return topologia(a) == topologia(b), max(abs(ba[k] - bb[k]) for k in ba)


# ------------------------------------------------------------------- árboles de prueba
def arbol_aditivo_aleatorio(n, rng):
    """Árbol sin raíz con n hojas y longitudes aleatorias; devuelve (hojas, aristas)."""
    nombres = [f"T{i}" for i in range(n)]
    aristas = [(nombres[i], "I0", float(rng.uniform(0.05, 1.0))) for i in range(3)]
    for k in range(3, n):
        u, v, largo = aristas.pop(int(rng.integers(len(aristas))))
        t, m = float(rng.uniform(0.2, 0.8)), f"I{k}"
        aristas += [(u, m, largo * t), (m, v, largo * (1 - t)),
                    (nombres[k], m, float(rng.uniform(0.05, 1.0)))]
    return nombres, aristas


def matriz_y_aristas_reales(nombres, aristas):
    """Matriz de distancias del árbol y {bipartición: longitud} reales."""
    ady = {}
    for u, v, l in aristas:
        ady.setdefault(u, []).append((v, l))
        ady.setdefault(v, []).append((u, l))

    def desde(origen, prohibido=None):
        dist, pila = {origen: 0.0}, [origen]
        while pila:
            x = pila.pop()
            for y, l in ady[x]:
                if y not in dist and (x, y) != prohibido and (y, x) != prohibido:
                    dist[y] = dist[x] + l
                    pila.append(y)
        return dist

    D = np.array([[desde(a).get(b) for b in nombres] for a in nombres])
    todas, reales = frozenset(nombres), {}
    for u, v, l in aristas:
        reales[canonica([x for x in desde(u, (u, v)) if x in todas], todas)] = l
    return D, reales


def prueba_matriz_pequena():
    """A,B,C,D: matriz aditiva con árbol conocido (ramas 2,3,4,4 y arista interna 3)."""
    nombres = list("ABCD")
    D = np.array([[0, 5, 9, 9], [5, 0, 10, 10], [9, 10, 0, 8], [9, 10, 8, 0]], float)
    raiz, registro = neighbor_joining(nombres, D)
    todas = frozenset(nombres)
    esperado = {canonica(g, todas): largo for g, largo in
                [("A", 2), ("B", 3), ("C", 4), ("D", 4), ("AB", 3)]}
    obtenido = biparticiones(raiz)
    dif = max(abs(obtenido[k] - v) for k, v in esperado.items())
    ok = set(obtenido) == set(esperado) and dif < TOL
    return {"ok": bool(ok), "newick": a_newick(raiz, 6), "r_i_paso1": registro[0]["r"],
            "Q_AB_paso1": registro[0]["Q"][0][1], "Q_CD_paso1": registro[0]["Q"][2][3],
            "dif_max_ramas": float(dif)}


def prueba_cuarteto_ramas_largas():
    """Cuarteto con A y C de rama larga: NJ recupera AB|CD (real), UPGMA agrupa B,D."""
    nombres = ["A", "B", "C", "D"]
    D = np.array([[0, 6, 11, 7], [6, 0, 7, 3], [11, 7, 0, 6], [7, 3, 6, 0]], float)
    raiz, _ = neighbor_joining(nombres, D)
    nj_top = {tuple(sorted(b)) for b in topologia(raiz)}
    up_top = {tuple(sorted(b)) for b in topologia(upgma(nombres, D))}
    return {"NJ": sorted(nj_top), "UPGMA": sorted(up_top), "real": [("A", "B")],
            "NJ_correcto": nj_top == {("A", "B")} or nj_top == {("C", "D")},
            "UPGMA_correcto": up_top == {("A", "B")} or up_top == {("C", "D")}}


def pruebas_aditivas_aleatorias(n_arboles=200, semilla=2026):
    """NJ debe recuperar exactamente (topología y ramas) cualquier matriz aditiva."""
    rng = np.random.default_rng(semilla)
    fallos, dif_ramas, dif_dist = 0, 0.0, 0.0
    for k in range(n_arboles):
        n = int(rng.integers(4, 13))
        nombres, aristas = arbol_aditivo_aleatorio(n, rng)
        D, reales = matriz_y_aristas_reales(nombres, aristas)
        raiz, _ = neighbor_joining(nombres, D)
        obtenido = biparticiones(raiz)
        if set(obtenido) != set(reales):
            fallos += 1
            continue
        dif_ramas = max(dif_ramas, max(abs(obtenido[b] - reales[b]) for b in reales))
        dif_dist = max(dif_dist, float(np.abs(matriz_entre_hojas(raiz, nombres) - D).max()))
    return {"n_arboles": n_arboles, "taxones": "4-12", "semilla": semilla, "fallos": fallos,
            "dif_max_ramas": dif_ramas, "dif_max_distancias": dif_dist}


def pruebas_contra_biopython(n_matrices=200, semilla=2026):
    """Matrices ruidosas (no aditivas): NJ propio frente a Bio...DistanceTreeConstructor.nj."""
    rng = np.random.default_rng(semilla + 1)
    distintas, dif_aristas, dif_dist, negativas = 0, 0.0, 0.0, 0
    for _ in range(n_matrices):
        n = int(rng.integers(5, 11))
        nombres, aristas = arbol_aditivo_aleatorio(n, rng)
        D, _ = matriz_y_aristas_reales(nombres, aristas)
        ruido = rng.uniform(0, 0.3, D.shape)
        D = D + (ruido + ruido.T) / 2
        np.fill_diagonal(D, 0.0)
        propio, _ = neighbor_joining(nombres, D)
        ref, patr_ref = biopython_arbol(nombres, D, "nj")
        misma, dif = comparar_aristas(propio, ref)
        if not misma:
            distintas += 1
            continue
        dif_aristas = max(dif_aristas, dif)
        dif_dist = max(dif_dist, float(np.abs(matriz_entre_hojas(propio, [
            normalizar_nombre(x) for x in nombres]) - patr_ref).max()))
        negativas += any(b < 0 for b in biparticiones(propio).values())
    return {"n_matrices": n_matrices, "taxones": "5-10", "topologias_distintas": distintas,
            "dif_max_ramas": dif_aristas, "dif_max_distancias": dif_dist,
            "matrices_con_rama_negativa": negativas}


# ------------------------------------------------------------- comprobaciones auxiliares
def desviacion_cuatro_puntos(D):
    """Máxima desviación relativa de la condición de cuatro puntos (0 = matriz aditiva)."""
    peor = 0.0
    for i, j, k, l in itertools.combinations(range(len(D)), 4):
        s = sorted([D[i, j] + D[k, l], D[i, k] + D[j, l], D[i, l] + D[j, k]], reverse=True)
        peor = max(peor, (s[0] - s[1]) / s[0])
    return peor


def desviacion_ultrametrica(D):
    """Máxima desviación relativa de la condición ultramétrica en triples (0 = reloj exacto)."""
    peor = 0.0
    for i, j, k in itertools.combinations(range(len(D)), 3):
        x, y, z = sorted([D[i, j], D[i, k], D[j, k]])
        peor = max(peor, (z - y) / z)
    return peor


def diferencias_por_codon():
    """Reparte las diferencias de la alineación docente por posición de codón (1, 2, 3)."""
    datos = json.loads((DOCENTE / "resultados.json").read_text(encoding="utf-8"))
    msa, nombres = datos["msa"], datos["names"]
    ref, pos_cds, total = msa[nombres[0]], {}, 0
    for col, base in enumerate(ref):
        if base != "-":
            pos_cds[col] = total
            total += 1
    cuentas = [0, 0, 0]
    comparables = 0
    for a, b in itertools.combinations(nombres, 2):
        for col, (x, y) in enumerate(zip(msa[a], msa[b])):
            if x in "ACGT" and y in "ACGT":
                comparables += 1
                if x != y:
                    cuentas[pos_cds[col] % 3] += 1
    return {"diferencias_codon_1_2_3": cuentas, "total": sum(cuentas),
            "fraccion_tercera_posicion": cuentas[2] / sum(cuentas),
            "posiciones_comparables_totales": comparables}


# ----------------------------------------------------------------------------- COX1
def analisis_cox1():
    nombres, D = leer_matriz(DOCENTE / "distancias.csv")
    nn = [normalizar_nombre(n) for n in nombres]
    nj, registro = neighbor_joining(nombres, D)
    ref_nj, patr_ref = biopython_arbol(nombres, D, "nj")
    up_docente = leer_newick((DOCENTE / "arbol-upgma.nwk").read_text(encoding="utf-8"))
    up_ref = upgma(nombres, D)

    misma_nj, dif_aristas_nj = comparar_aristas(nj, ref_nj)
    patr_nj = matriz_entre_hojas(nj, nn)
    patr_up = matriz_entre_hojas(up_docente, nn)
    misma_up, dif_aristas_up = comparar_aristas(up_docente, up_ref)
    prof_up = profundidades_hojas(up_docente)

    raiz_pm, extremos = enraizar_punto_medio(nj)
    prof_nj = profundidades_hojas(raiz_pm)
    valores = np.array(list(prof_nj.values()))

    b_nj, b_up = biparticiones(nj), biparticiones(up_docente)
    jc = -0.75 * np.log(1 - 4 * D / 3)
    nj_jc, _ = neighbor_joining(nombres, jc)
    up_jc = upgma(nombres, jc)

    sin_raiz_igual = topologia(nj) == topologia(up_docente)
    pares = [(nombres[i], nombres[j]) for i, j in zip(*np.triu_indices(len(nombres), 1))]
    res = {
        "nj_vs_biopython": {"misma_topologia": misma_nj, "dif_max_ramas": dif_aristas_nj,
                            "dif_max_distancias_hojas": float(np.abs(patr_nj - patr_ref).max())},
        "upgma_docente_vs_upgma_propio": {"misma_topologia": misma_up,
                                          "dif_max_ramas": dif_aristas_up},
        "topologia_sin_raiz_NJ_igual_UPGMA": sin_raiz_igual,
        "biparticiones_NJ": sorted(sorted(b) for b in topologia(nj)),
        "biparticiones_UPGMA": sorted(sorted(b) for b in topologia(up_docente)),
        "ajuste": {"NJ_propio": ajuste(D, patr_nj), "UPGMA_docente": ajuste(D, patr_up)},
        "longitud_total": {"NJ": sum(b_nj.values()), "UPGMA": sum(b_up.values())},
        "reloj": {"UPGMA_profundidad_hojas": prof_up,
                  "NJ_punto_medio_extremos": list(extremos),
                  "NJ_punto_medio_profundidades": prof_nj,
                  "NJ_rango": float(valores.max() - valores.min()),
                  "NJ_cv_porcentaje": float(100 * valores.std() / valores.mean()),
                  "altura_raiz_UPGMA": float(next(iter(prof_up.values())))},
        "aditividad_max_desviacion": desviacion_cuatro_puntos(D),
        "ultrametricidad_max_desviacion": desviacion_ultrametrica(D),
        "jukes_cantor": {"NJ_misma_topologia": topologia(nj_jc) == topologia(nj),
                         "UPGMA_misma_topologia": topologia(up_jc) == topologia(up_docente),
                         "p_maximo": float(D.max()), "d_JC_maximo": float(jc.max())},
        "codones": diferencias_por_codon(),
    }
    contexto = dict(nombres=nombres, nn=nn, D=D, registro=registro, nj=nj, up=up_docente,
                    raiz_pm=raiz_pm, patr_nj=patr_nj, patr_up=patr_up, pares=pares,
                    b_nj=b_nj, b_up=b_up)
    return res, contexto


# ----------------------------------------------------------------------------- figuras
def lado_menor(lado, todas):
    return lado if len(lado) <= len(todas) / 2 else todas - lado


def filas_aristas(ctx):
    """Filas (etiqueta, L_NJ, L_UPGMA) para las aristas del árbol sin raíz."""
    todas = frozenset(ctx["nn"])
    orden = {n: i for i, n in enumerate(ctx["nn"])}
    claves = sorted(ctx["b_nj"], key=lambda b: (len(lado_menor(b, todas)),
                                                 min(orden[x] for x in lado_menor(b, todas))))
    filas = []
    for b in claves:
        grupo = sorted(lado_menor(b, todas), key=orden.get)
        etiqueta = (etiqueta_corta(grupo[0]) if len(grupo) == 1
                    else "{" + ", ".join(etiqueta_corta(g) for g in grupo) + "}")
        filas.append((etiqueta, ctx["b_nj"][b], ctx["b_up"][b]))
    return filas


def dibujar_figuras(ctx):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "serif", "pdf.fonttype": 42, "font.size": 8})
    FIGURAS.mkdir(exist_ok=True)
    orden = ctx["nn"]

    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.45), gridspec_kw={"width_ratios": [1.15, 1, 1]})
    dibujar_sin_raiz(axs[0], ctx["nj"], orden=orden, rotacion=0.55)
    dibujar_filograma(axs[1], ctx["raiz_pm"], orden=orden, barra=0.02)
    dibujar_filograma(axs[2], ctx["up"], orden=orden, barra=0.02, color="#7a4f9a")
    fig.tight_layout(rect=(0, 0, 1, 0.9), w_pad=0.8)
    for a, t in zip(axs, ["(a) NJ propio, sin raíz", "(b) NJ enraizado (punto medio)",
                          "(c) UPGMA docente, enraizado"]):
        caja = a.get_position()
        fig.text((caja.x0 + caja.x1) / 2, 0.97, t, ha="center", va="top", fontsize=8.5)
    fig.savefig(FIGURAS / "fig1_arboles.pdf")
    fig.savefig(FIGURAS / "fig1_arboles.png", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.2, 2.8))
    dibujar_filograma(ax, ctx["up"], orden=orden, barra=0.02, color="#7a4f9a")
    ax.set_title("UPGMA (código docente) · COX1, distancia p", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIGURAS / "arbol-upgma-enraizado.png", dpi=200)
    plt.close(fig)

    # Residuos de cada árbol respecto a la matriz observada
    obs = ctx["D"][np.triu_indices(5, 1)]
    nj_d = ctx["patr_nj"][np.triu_indices(5, 1)]
    up_d = ctx["patr_up"][np.triu_indices(5, 1)]
    etiquetas = [f"{abrev(a)}–{abrev(b)}" for a, b in ctx["pares"]]
    fig, ax = plt.subplots(figsize=(3.6, 2.3))
    x = np.arange(len(obs))
    ax.bar(x - 0.2, (nj_d - obs) * 1e3, 0.4, color="#9c3d1a", label="NJ")
    ax.bar(x + 0.2, (up_d - obs) * 1e3, 0.4, color="#7a4f9a", label="UPGMA")
    ax.axhline(0, color="black", lw=0.6)
    ax.set_xticks(x, etiquetas, rotation=50, ha="right", fontsize=6.5)
    ax.set_ylabel("árbol $-$ observada ($\\times10^{-3}$)", fontsize=7.5)
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURAS / "fig2_residuos.pdf")
    fig.savefig(FIGURAS / "fig2_residuos.png", dpi=220)
    plt.close(fig)


# ------------------------------------------------------------------------ salida LaTeX
def num(x, d=4):
    """Número con coma decimal y signo menos tipográfico, para LaTeX."""
    return f"{x:.{d}f}".replace(".", "{,}").replace("-", "$-$")


def abrev(nombre):
    """'Homo_sapiens' -> 'Hs' (iniciales de género y especie)."""
    return "".join(w[0] for w in etiqueta_corta(nombre).replace(".", "").split())


def escribir_cifras(res, ctx, verif):
    """Genera resultados/cifras.tex: macros y tablas que el informe incluye con \\input."""
    RESULTADOS.mkdir(exist_ok=True)
    nn, D, reg = ctx["nn"], ctx["D"], ctx["registro"]
    val = list(csv.DictReader((DOCENTE / "validacion-cox1.csv").open(encoding="utf-8")))
    up_csv = list(csv.DictReader((DOCENTE / "iteraciones-upgma.csv").open(encoding="utf-8")))
    docente = json.loads((DOCENTE / "resultados.json").read_text(encoding="utf-8"))
    ab = [abrev(n) for n in nn]

    L = []

    def definir(nombre, valor):
        L.append(f"\\newcommand{{\\{nombre}}}{{{valor}}}")

    # Tabla 1: datos y matriz de distancias p (triángulo inferior)
    L.append(r"\newcommand{\tablaDatos}{%")
    L.append(r"\begin{tabular}{@{}llcr" + "c" * 4 + r"@{}}\toprule")
    L.append(r"Especie & Acceso GenBank & Abr. & CDS (nt) & " + " & ".join(ab[:4]) + r" \\ \midrule")
    for i, n in enumerate(nn):
        fila = [f"\\textit{{{etiqueta_corta(n)}}}", val[i]["accesion"].replace("_", "\\_"), ab[i],
                val[i]["longitud_nt"]]
        fila += [num(D[i, j], 4) if j < i else "" for j in range(4)]
        L.append(" & ".join(fila) + r" \\")
    L.append(r"\bottomrule\end{tabular}}")

    # Tabla 2: matriz Q del paso 1 (triángulo inferior; mínimo en negrita)
    q1 = reg[0]["Q"]
    minimo = min(q1[i][j] for i in range(5) for j in range(i))
    L.append(r"\newcommand{\tablaQ}{%")
    L.append(r"\begin{tabular}{@{}l" + "c" * 4 + r"@{}}\toprule")
    L.append(" & " + " & ".join(ab[:4]) + r" \\ \midrule")
    for i in range(1, 5):
        celdas = [("" if j >= i else (f"\\textbf{{{num(q1[i][j], 4)}}}" if q1[i][j] == minimo
                                      else num(q1[i][j], 4))) for j in range(4)]
        L.append(f"{ab[i]} & " + " & ".join(celdas) + r" \\")
    L.append(r"\bottomrule\end{tabular}}")

    # Tabla 3: fusiones sucesivas NJ y UPGMA
    miembros = {n: [normalizar_nombre(n)] for n in ctx["nombres"]}
    miembros.update({normalizar_nombre(n): [normalizar_nombre(n)] for n in ctx["nombres"]})

    def grupo(nombres_):
        g = [abrev(x) for x in nombres_]
        return g[0] if len(g) == 1 else "\\{" + ",\\,".join(g) + "\\}"

    nj_filas = []
    for it in reg[:-1]:
        a_, b_ = it["par"]
        miembros[it["nuevo_nodo"]] = miembros[a_] + miembros[b_]
        la, lb = it["ramas"][a_], it["ramas"][b_]
        nj_filas.append((f"{grupo(miembros[a_])} + {grupo(miembros[b_])}", num(it["Q_minimo"], 4),
                         f"{num(la, 4)}; {num(lb, 4)}"))
    final = reg[-1]
    nj_filas.append(("unión final de " + ", ".join(grupo(miembros[x]) for x in final["nodos"]),
                     "---", "; ".join(num(v, 4) for v in final["ramas"].values())))
    up_ids = {}
    up_filas = []
    for fila in up_csv:
        ma = [normalizar_nombre(x) for x in fila["miembros_A"].split(";")]
        mb = [normalizar_nombre(x) for x in fila["miembros_B"].split(";")]
        up_filas.append((f"{grupo(ma)} + {grupo(mb)}", num(float(fila["distancia"]), 4),
                         num(float(fila["altura"]), 4)))
    L.append(r"\newcommand{\tablaFusiones}{%")
    L.append(r"\begin{tabular}{@{}cllrcllr@{}}\toprule")
    L.append(r" & \multicolumn{3}{c}{NJ propio} & & \multicolumn{3}{c}{UPGMA docente} \\")
    L.append(r"\cmidrule(lr){2-4}\cmidrule(l){6-8}")
    L.append(r"Paso & Unión & $Q_{\min}$ & Ramas nuevas && Unión & $d$ & $d/2$ \\ \midrule")
    for k in range(max(len(nj_filas), len(up_filas))):
        izq = nj_filas[k] if k < len(nj_filas) else ("", "", "")
        der = up_filas[k] if k < len(up_filas) else ("", "", "")
        L.append(f"{k + 1} & {izq[0]} & {izq[1]} & {izq[2]} && {der[0]} & {der[1]} & {der[2]} \\\\")
    L.append(r"\bottomrule\end{tabular}}")

    # Tabla 4: ramas NJ frente a UPGMA (UPGMA sin raíz)
    L.append(r"\newcommand{\tablaRamas}{%")
    L.append(r"\begin{tabular}{@{}lrrr@{}}\toprule")
    L.append(r"Arista (grupo que separa) & NJ & UPGMA & UPGMA $-$ NJ \\ \midrule")
    for etiqueta, a_, b_ in filas_aristas(ctx):
        e = ("\\{" + etiqueta[1:-1].replace(", ", ",\\,") + "\\}" if etiqueta.startswith("{")
             else f"\\textit{{{etiqueta}}}")
        L.append(f"{e} & {num(a_, 4)} & {num(b_, 4)} & {num(b_ - a_, 4)} \\\\")
    L.append(r"\midrule")
    lt = res["longitud_total"]
    L.append(f"Longitud total & {num(lt['NJ'], 4)} & {num(lt['UPGMA'], 4)} & "
             f"{num(lt['UPGMA'] - lt['NJ'], 4)} \\\\")
    L.append(r"\bottomrule\end{tabular}}")

    # Tabla 5: ajuste a la matriz observada
    aj = res["ajuste"]
    L.append(r"\newcommand{\tablaAjuste}{%")
    L.append(r"\begin{tabular}{@{}lrrc@{}}\toprule")
    L.append(r"Árbol & SCR ($\times10^{-6}$) & Residuo máx. & Parám.\\ \midrule")
    L.append(f"NJ propio & {num(aj['NJ_propio']['SCR'] * 1e6, 1)} & {num(aj['NJ_propio']['max_abs'], 4)} & 7 \\\\")
    L.append(f"UPGMA docente & {num(aj['UPGMA_docente']['SCR'] * 1e6, 1)} & "
             f"{num(aj['UPGMA_docente']['max_abs'], 4)} & 4 \\\\")
    L.append(r"\bottomrule\end{tabular}}")

    # Cifras sueltas citadas en el texto
    mant, exp = f"{res['nj_vs_biopython']['dif_max_distancias_hojas']:.1e}".split("e")
    definir("cifraDifBiopython", f"{mant.replace('.', '{,}')}\\times10^{{{int(exp)}}}")
    am, ae = f"{verif['aditivas']['dif_max_ramas']:.0e}".split("e")
    definir("cifraDifAditivas", f"{am}\\times10^{{{int(ae)}}}")
    bm, be = f"{verif['biopython_aleatorias']['dif_max_ramas']:.0e}".split("e")
    definir("cifraDifRuidosas", f"{bm}\\times10^{{{int(be)}}}")
    um, ue = f"{res['upgma_docente_vs_upgma_propio']['dif_max_ramas']:.0e}".split("e")
    definir("cifraDifUPGMA", f"{um}\\times10^{{{int(ue)}}}")
    definir("cifraRvalores", "; ".join(num(x, 3) for x in reg[0]["r"]))
    definir("cifraLongNJ", num(lt["NJ"], 4))
    definir("cifraLongUP", num(lt["UPGMA"], 4))
    definir("cifraSCRnj", num(aj["NJ_propio"]["SCR"] * 1e6, 1))
    definir("cifraSCRup", num(aj["UPGMA_docente"]["SCR"] * 1e6, 1))
    definir("cifraNarboles", verif["aditivas"]["n_arboles"])
    definir("cifraNmatrices", verif["biopython_aleatorias"]["n_matrices"])
    definir("cifraColumnas", docente["alignment_length"])
    definir("cifraRangoPM", num(res["reloj"]["NJ_rango"], 4))
    definir("cifraProfMin", num(min(res["reloj"]["NJ_punto_medio_profundidades"].values()), 4))
    definir("cifraProfMax", num(max(res["reloj"]["NJ_punto_medio_profundidades"].values()), 4))
    definir("cifraCVPM", num(res["reloj"]["NJ_cv_porcentaje"], 1))
    definir("cifraAlturaUPGMA", num(res["reloj"]["altura_raiz_UPGMA"], 4))
    definir("cifraUltrametrica", num(100 * res["ultrametricidad_max_desviacion"], 1))
    definir("cifraAditividad", num(100 * res["aditividad_max_desviacion"], 1))
    definir("cifraTercera", num(100 * res["codones"]["fraccion_tercera_posicion"], 0))
    definir("cifraDifTotal", res["codones"]["total"])
    definir("cifraDifTercera", res["codones"]["diferencias_codon_1_2_3"][2])
    definir("cifraDJC", num(res["jukes_cantor"]["d_JC_maximo"], 3))
    definir("cifraPmax", num(res["jukes_cantor"]["p_maximo"], 3))
    (RESULTADOS / "cifras.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


def guardar_csv(res, ctx):
    carpeta = RESULTADOS / "comparacion"
    carpeta.mkdir(parents=True, exist_ok=True)
    with (carpeta / "ramas_NJ_vs_UPGMA.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["arista", "longitud_NJ", "longitud_UPGMA_sin_raiz", "diferencia"])
        for etiqueta, a, b in filas_aristas(ctx):
            w.writerow([etiqueta, f"{a:.9f}", f"{b:.9f}", f"{b - a:.9f}"])
    with (carpeta / "distancias_observadas_vs_arboles.csv").open("w", newline="",
                                                                 encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["especie_1", "especie_2", "p_observada", "NJ", "UPGMA"])
        for (a, b), i, j in zip(ctx["pares"], *np.triu_indices(5, 1)):
            w.writerow([a, b, f"{ctx['D'][i, j]:.9f}", f"{ctx['patr_nj'][i, j]:.9f}",
                        f"{ctx['patr_up'][i, j]:.9f}"])


def main():
    verif = {
        "matriz_pequena": prueba_matriz_pequena(),
        "cuarteto_ramas_largas": prueba_cuarteto_ramas_largas(),
        "aditivas": pruebas_aditivas_aleatorias(),
        "biopython_aleatorias": pruebas_contra_biopython(),
    }
    res, ctx = analisis_cox1()
    verif["cox1"] = res
    verif["newick_NJ"] = a_newick(ctx["nj"])
    RESULTADOS.mkdir(exist_ok=True)
    (RESULTADOS / "verificacion.json").write_text(
        json.dumps(verif, indent=2, ensure_ascii=False, default=lambda o: sorted(o)
                   if isinstance(o, (set, frozenset)) else str(o)), encoding="utf-8")
    guardar_csv(res, ctx)
    dibujar_figuras(ctx)
    escribir_cifras(res, ctx, verif)
    print(json.dumps({k: v for k, v in verif.items() if k != "cox1"}, indent=2,
                     ensure_ascii=False, default=str))
    print(json.dumps(res, indent=2, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
