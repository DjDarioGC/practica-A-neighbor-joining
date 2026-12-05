"""Práctica A - Implementación propia de Neighbor-Joining (Saitou y Nei, 1987).

Entrada : matriz de distancias en CSV (por defecto la calculada por procesar_datos.py).
Salidas : árbol Newick, registro de iteraciones (JSON y texto), matrices Q (CSV) y figura.

No se usa ninguna función de biblioteca que construya el árbol: el algoritmo está en
`neighbor_joining()`. Biopython solo se emplea en `verificar_y_comparar.py` como referencia.

Uso:  python neighbor_joining.py [--matriz RUTA.csv] [--salida CARPETA] [--figura RUTA.png]
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from arboles import Nodo, a_newick, normalizar_nombre

RAIZ_PROYECTO = Path(__file__).resolve().parent
TOLERANCIA = 1e-8  # simetría, diagonal nula y negativos por redondeo del CSV (9 decimales)
TOL_EMPATE = 1e-12  # dos valores de Q se consideran empatados si difieren menos que esto


# ------------------------------------------------------------------ lectura y validación
def validar_matriz(nombres, D, tolerancia=TOLERANCIA, columnas=None):
    """Comprueba que `D` es una matriz de distancias válida para NJ; si no, ValueError.

    Requisitos: cuadrada, etiquetas únicas (y columnas = filas si se dan), valores finitos,
    diagonal nula, simétrica, no negativa (todo con `tolerancia`) y al menos 3 taxones.
    Devuelve una copia limpia: simetrizada, con diagonal 0 y sin negativos por redondeo.
    """
    D = np.asarray(D, dtype=float)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError(f"La matriz no es cuadrada (forma {D.shape})")
    if len(nombres) != D.shape[0]:
        raise ValueError("El número de etiquetas no coincide con el tamaño de la matriz")
    if len(set(nombres)) != len(nombres):
        raise ValueError("Hay etiquetas de taxón repetidas")
    if columnas is not None and list(columnas) != list(nombres):
        raise ValueError("Las etiquetas de columnas no coinciden con las de filas")
    if not np.isfinite(D).all():
        raise ValueError("La matriz contiene valores no finitos (NaN o infinito)")
    if np.abs(np.diag(D)).max() > tolerancia:
        raise ValueError("La diagonal debe ser nula")
    if D.min() < -tolerancia:
        raise ValueError("Hay distancias negativas")
    if np.abs(D - D.T).max() > tolerancia:
        raise ValueError("La matriz no es simétrica")
    if D.shape[0] < 3:
        raise ValueError("Neighbor-Joining necesita al menos 3 taxones")
    limpia = (D + D.T) / 2
    np.fill_diagonal(limpia, 0.0)
    return np.clip(limpia, 0.0, None)


def leer_matriz(ruta, tolerancia=TOLERANCIA):
    """Lee un CSV (primera fila y columna con nombres) y lo valida. Devuelve (nombres, D)."""
    with open(ruta, newline="", encoding="utf-8-sig") as f:
        filas = [fila for fila in csv.reader(f) if any(c.strip() for c in fila)]
    if len(filas) < 2:
        raise ValueError("El archivo no contiene una matriz")
    columnas = [c.strip() for c in filas[0][1:]]
    nombres = [f[0].strip() for f in filas[1:]]
    if any(len(f) != len(columnas) + 1 for f in filas[1:]):
        raise ValueError("Las filas del CSV tienen longitudes distintas")
    try:
        D = np.array([[float(x) for x in f[1:]] for f in filas[1:]])
    except ValueError as error:
        raise ValueError(f"Hay valores no numéricos en la matriz: {error}") from None
    return nombres, validar_matriz(nombres, D, tolerancia, columnas)


# --------------------------------------------------------------------------- algoritmo
def elegir_par(Q, tol=TOL_EMPATE):
    """Par (i<j) con Q mínimo. Con empates (diferencia < tol) gana el primero por orden
    de matriz. Devuelve (i, j, lista_de_pares_empatados)."""
    i_s, j_s = np.triu_indices(Q.shape[0], 1)
    valores = Q[i_s, j_s]
    minimo = valores.min()
    umbral = minimo + tol * max(1.0, abs(minimo))
    candidatos = [(int(i), int(j)) for i, j, v in zip(i_s, j_s, valores) if v <= umbral]
    i, j = candidatos[0]
    return i, j, candidatos


def neighbor_joining(nombres, D):
    """Construye el árbol NJ (sin raíz) y el registro de todas las iteraciones.

    En cada paso, con n nodos activos:
        r_i      = sum_j d(i,j)
        Q(i,j)   = (n-2) d(i,j) - r_i - r_j
        se unen i, j = argmin Q
        L(i,u)   = d(i,j)/2 + (r_i - r_j) / (2 (n-2)),   L(j,u) = d(i,j) - L(i,u)
        d(u,k)   = (d(i,k) + d(j,k) - d(i,j)) / 2
    Con 3 nodos restantes se resuelve el sistema de tres ecuaciones y se cierra el árbol.
    Las longitudes negativas (posibles si la matriz no es aditiva) no se truncan.

    Devuelve (raiz, registro). `raiz` es un Nodo con tres hijos (árbol sin raíz).
    """
    D = validar_matriz(nombres, D)
    etiquetas = list(nombres)
    subarboles = [Nodo(normalizar_nombre(n)) for n in nombres]
    registro = []
    paso = 0

    while len(etiquetas) > 3:
        paso += 1
        n = len(etiquetas)
        r = D.sum(axis=1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.nan)
        i, j, empates = elegir_par(Q)

        dij = D[i, j]
        l_i = dij / 2 + (r[i] - r[j]) / (2 * (n - 2))
        l_j = dij - l_i
        nuevo = f"N{paso}"
        restantes = [k for k in range(n) if k not in (i, j)]
        d_nuevo = (D[i, restantes] + D[j, restantes] - dij) / 2

        D_nueva = np.zeros((len(restantes) + 1,) * 2)
        D_nueva[:-1, :-1] = D[np.ix_(restantes, restantes)]
        D_nueva[-1, :-1] = D_nueva[:-1, -1] = d_nuevo

        registro.append({
            "paso": paso, "n": n, "nodos": etiquetas, "D": D.tolist(), "r": r.tolist(),
            "Q": [[None if np.isnan(x) else float(x) for x in fila] for fila in Q],
            "par": [etiquetas[i], etiquetas[j]], "Q_minimo": float(Q[i, j]),
            "pares_empatados": [[etiquetas[a], etiquetas[b]] for a, b in empates],
            "d_par": float(dij), "ramas": {etiquetas[i]: float(l_i), etiquetas[j]: float(l_j)},
            "nuevo_nodo": nuevo,
            "distancias_nuevo_nodo": {etiquetas[k]: float(d) for k, d in zip(restantes, d_nuevo)},
            "D_siguiente": D_nueva.tolist(),
        })
        subarboles[i].longitud, subarboles[j].longitud = float(l_i), float(l_j)
        union = Nodo(None, 0.0, [subarboles[i], subarboles[j]])
        subarboles = [subarboles[k] for k in restantes] + [union]
        etiquetas = [etiquetas[k] for k in restantes] + [nuevo]
        D = D_nueva

    # Unión final: tres nodos a, b, c unidos por un nodo central.
    d_ab, d_ac, d_bc = D[0, 1], D[0, 2], D[1, 2]
    largos = [(d_ab + d_ac - d_bc) / 2, (d_ab + d_bc - d_ac) / 2, (d_ac + d_bc - d_ab) / 2]
    for sub, largo in zip(subarboles, largos):
        sub.longitud = float(largo)
    registro.append({
        "paso": paso + 1, "n": 3, "nodos": etiquetas, "D": D.tolist(), "union_final": True,
        "ramas": {e: float(l) for e, l in zip(etiquetas, largos)},
    })
    return Nodo(None, 0.0, subarboles), registro


# ------------------------------------------------------------------------------ salidas
def _fila(valores, ancho=10, decimales=6):
    return " ".join("      ·   " if v is None else f"{v:>{ancho}.{decimales}f}" for v in valores)


def formatear_registro(registro):
    """Texto legible con todas las iteraciones (matriz, r, Q, selección, ramas, distancias)."""
    lineas = []
    for it in registro:
        n, nodos = it["n"], it["nodos"]
        lineas.append(f"=== Paso {it['paso']} (n = {n} nodos activos) ===")
        lineas.append("Nodos: " + ", ".join(nodos))
        lineas.append("Matriz de distancias D:")
        lineas += [f"  {nodos[i]:<16}" + _fila(fila) for i, fila in enumerate(it["D"])]
        if it.get("union_final"):
            lineas.append("Unión final (3 nodos): L(x) = (d(x,y) + d(x,z) - d(y,z)) / 2")
            lineas += [f"  rama {e:<16} = {l:.9f}" for e, l in it["ramas"].items()]
            lineas.append("")
            continue
        lineas.append("Sumas r_i: " + ", ".join(f"{x:.6f}" for x in it["r"]))
        lineas.append("Matriz Q = (n-2)·d(i,j) - r_i - r_j:")
        lineas += [f"  {nodos[i]:<16}" + _fila(fila) for i, fila in enumerate(it["Q"])]
        a, b = it["par"]
        lineas.append(f"Par elegido: {a} + {b}   (Q mínimo = {it['Q_minimo']:.9f}, "
                      f"d = {it['d_par']:.9f})")
        if len(it["pares_empatados"]) > 1:
            lineas.append("  Empate numérico entre: " + "; ".join(
                f"{x}+{y}" for x, y in it["pares_empatados"])
                + " (con n = 4 los pares complementarios tienen el mismo Q; "
                  "dan el mismo árbol sin raíz).")
        lineas += [f"  rama {e:<16} = {l:.9f}" for e, l in it["ramas"].items()]
        lineas.append(f"Nuevo nodo {it['nuevo_nodo']}: " + ", ".join(
            f"d({it['nuevo_nodo']},{k}) = {v:.9f}" for k, v in it["distancias_nuevo_nodo"].items()))
        lineas.append("")
    return "\n".join(lineas)


def guardar_resultados(carpeta, raiz, registro):
    """Escribe arbol-nj.nwk, iteraciones-nj.json, iteraciones-nj.txt y matriz-Q-paso-k.csv."""
    carpeta = Path(carpeta)
    carpeta.mkdir(parents=True, exist_ok=True)
    (carpeta / "arbol-nj.nwk").write_text(a_newick(raiz) + "\n", encoding="utf-8")
    (carpeta / "iteraciones-nj.json").write_text(
        json.dumps(registro, indent=2, ensure_ascii=False), encoding="utf-8")
    (carpeta / "iteraciones-nj.txt").write_text(formatear_registro(registro), encoding="utf-8")
    for it in registro:
        if "Q" not in it:
            continue
        with (carpeta / f"matriz-Q-paso-{it['paso']}.csv").open("w", newline="",
                                                                 encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["nodo"] + it["nodos"])
            for nodo, fila in zip(it["nodos"], it["Q"]):
                w.writerow([nodo] + ["" if q is None else f"{q:.9f}" for q in fila])


def dibujar_arbol_nj(raiz, ruta, nombres):
    """Figura del árbol NJ sin raíz (ángulos iguales, longitudes de rama a escala)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from arboles import dibujar_sin_raiz

    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    dibujar_sin_raiz(ax, raiz, orden=[normalizar_nombre(n) for n in nombres])
    ax.set_title("Neighbor-Joining propio · árbol sin raíz (COX1, distancia p)", fontsize=9)
    fig.tight_layout()
    Path(ruta).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(ruta, dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Neighbor-Joining propio para COX1")
    parser.add_argument("--matriz", default=RAIZ_PROYECTO / "material_docente" / "distancias.csv")
    parser.add_argument("--salida", default=RAIZ_PROYECTO / "resultados" / "nj")
    parser.add_argument("--figura", default=RAIZ_PROYECTO / "figuras" / "arbol-nj-sin-raiz.png")
    args = parser.parse_args()

    nombres, D = leer_matriz(args.matriz)
    raiz, registro = neighbor_joining(nombres, D)
    guardar_resultados(args.salida, raiz, registro)
    dibujar_arbol_nj(raiz, args.figura, nombres)
    print(formatear_registro(registro))
    print("Newick:", a_newick(raiz))
    print(f"Resultados en {args.salida}; figura en {args.figura}")


if __name__ == "__main__":
    main()
