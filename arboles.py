"""Utilidades de árboles filogenéticos (código propio, sin lógica de NJ).

Contiene: estructura de árbol, lectura/escritura Newick, distancias entre hojas,
biparticiones (comparación de topologías sin depender del orden de las ramas ni
de la raíz), enraizado en el punto medio y dibujo con Matplotlib.
"""

from __future__ import annotations

import math
import re

import numpy as np


class Nodo:
    """Nodo de un árbol; `longitud` es la longitud de la rama que lo une a su padre."""

    def __init__(self, nombre=None, longitud=0.0, hijos=None):
        self.nombre = nombre
        self.longitud = longitud
        self.hijos = list(hijos) if hijos else []

    def es_hoja(self):
        return not self.hijos


def normalizar_nombre(nombre):
    """'Homo sapiens' -> 'Homo_sapiens' (formato Newick)."""
    return nombre.strip().replace(" ", "_")


def hojas(nodo):
    """Nombres de las hojas en orden de recorrido."""
    if nodo.es_hoja():
        return [nodo.nombre]
    return [h for hijo in nodo.hijos for h in hojas(hijo)]


# --------------------------------------------------------------------------- Newick
def a_newick(raiz, decimales=12):
    """Serializa el árbol; la raíz no lleva longitud y los nodos internos no llevan nombre."""

    def rec(nodo):
        if nodo.es_hoja():
            texto = nodo.nombre
        else:
            texto = "(" + ",".join(rec(h) for h in nodo.hijos) + ")"
        return f"{texto}:{nodo.longitud:.{decimales}f}"

    if raiz.es_hoja():
        raise ValueError("El árbol no tiene nodos internos")
    return "(" + ",".join(rec(h) for h in raiz.hijos) + ");"


def leer_newick(texto):
    """Lector mínimo de Newick (nombres sin comillas, longitudes numéricas)."""
    s = texto.strip()
    if not s.endswith(";"):
        raise ValueError("El Newick debe terminar en ';'")
    s = s[:-1]
    pos = 0

    def nombre():
        nonlocal pos
        m = re.compile(r"[^(),:;]*").match(s, pos)
        pos = m.end()
        return m.group().strip() or None

    def longitud():
        nonlocal pos
        if pos < len(s) and s[pos] == ":":
            m = re.compile(r"[-+0-9.eE]+").match(s, pos + 1)
            if not m:
                raise ValueError("Longitud de rama no numérica en el Newick")
            pos = m.end()
            return float(m.group())
        return 0.0

    def nodo():
        nonlocal pos
        hijos = []
        if pos < len(s) and s[pos] == "(":
            pos += 1
            hijos.append(nodo())
            while pos < len(s) and s[pos] == ",":
                pos += 1
                hijos.append(nodo())
            if pos >= len(s) or s[pos] != ")":
                raise ValueError("Paréntesis sin cerrar en el Newick")
            pos += 1
        etiqueta = nombre()
        return Nodo(etiqueta if not hijos else None, longitud(), hijos)

    raiz = nodo()
    if pos != len(s):
        raise ValueError("Texto sobrante tras el árbol Newick")
    raiz.longitud = 0.0
    return raiz


# ------------------------------------------------------------------ medidas del árbol
def matriz_entre_hojas(raiz, nombres):
    """Matriz de distancias sobre el árbol (suma de longitudes de rama) entre hojas."""
    indice = {n: i for i, n in enumerate(nombres)}
    if set(indice) != set(hojas(raiz)):
        raise ValueError("Las hojas del árbol no coinciden con los nombres dados")
    D = np.zeros((len(nombres), len(nombres)))

    def rec(nodo):
        if nodo.es_hoja():
            return [(indice[nodo.nombre], 0.0)]
        acumulado = []
        for hijo in nodo.hijos:
            sub = [(i, d + hijo.longitud) for i, d in rec(hijo)]
            for i, d in sub:
                for j, e in acumulado:
                    D[i, j] = D[j, i] = d + e
            acumulado += sub
        return acumulado

    rec(raiz)
    return D


def profundidades_hojas(raiz):
    """Distancia de la raíz a cada hoja (en un árbol ultramétrico son todas iguales)."""
    res = {}

    def rec(nodo, acumulada):
        if nodo.es_hoja():
            res[nodo.nombre] = acumulada
        for hijo in nodo.hijos:
            rec(hijo, acumulada + hijo.longitud)

    rec(raiz, 0.0)
    return res


def canonica(grupo, todas):
    """Representante canónico de una bipartición: el lado que no contiene la hoja menor."""
    grupo, todas = frozenset(grupo), frozenset(todas)
    return grupo if min(todas) not in grupo else todas - grupo


def biparticiones(raiz):
    """Biparticiones (no enraizadas) del árbol con la longitud de la arista que las define.

    Cada arista separa las hojas en dos grupos; se representa con el grupo que no contiene
    la hoja de nombre menor. Si la raíz tiene dos hijos, sus dos aristas definen la misma
    bipartición y se suman (equivale a eliminar la raíz). Incluye las aristas terminales.
    """
    todas = frozenset(hojas(raiz))
    res = {}

    def rec(nodo, es_raiz):
        grupo = (frozenset([nodo.nombre]) if nodo.es_hoja()
                 else frozenset().union(*[rec(h, False) for h in nodo.hijos]))
        if not es_raiz:
            lado = canonica(grupo, todas)
            res[lado] = res.get(lado, 0.0) + nodo.longitud
        return grupo

    rec(raiz, True)
    return res


def topologia(raiz):
    """Conjunto de biparticiones informativas (ambos lados con al menos dos hojas)."""
    todas = set(hojas(raiz))
    return {b for b in biparticiones(raiz) if len(b) >= 2 and len(todas - b) >= 2}


def enraizar_punto_medio(raiz):
    """Enraíza un árbol no enraizado en el punto medio de su camino más largo entre hojas.

    Devuelve (nueva_raiz, camino) donde `camino` lista las dos hojas más distantes.
    """
    vecinos, etiqueta = {}, {}

    def construir(nodo):
        vecinos.setdefault(id(nodo), [])
        etiqueta[id(nodo)] = nodo.nombre
        for h in nodo.hijos:
            construir(h)
            vecinos[id(nodo)].append((id(h), h.longitud))
            vecinos[id(h)].append((id(nodo), h.longitud))

    construir(raiz)
    ids_hoja = [i for i, v in vecinos.items() if len(v) == 1]

    def recorrer(origen):
        dist, padre, pila = {origen: 0.0}, {origen: None}, [origen]
        while pila:
            u = pila.pop()
            for v, l in vecinos[u]:
                if v not in dist:
                    dist[v], padre[v] = dist[u] + l, u
                    pila.append(v)
        return dist, padre

    mejor = (-1.0, None, None)
    for a in ids_hoja:
        dist, _ = recorrer(a)
        for b in ids_hoja:
            if dist[b] > mejor[0] + 1e-15:
                mejor = (dist[b], a, b)
    total, a, b = mejor
    dist, padre = recorrer(a)
    camino = [b]
    while padre[camino[-1]] is not None:
        camino.append(padre[camino[-1]])
    camino.reverse()  # de a a b
    mitad = total / 2
    u, v = None, None
    for x, y in zip(camino, camino[1:]):
        if dist[y] >= mitad:
            u, v = x, y
            break
    t = mitad - dist[u]
    largo = dist[v] - dist[u]
    nuevo = ("raiz",)
    vecinos[nuevo] = []
    etiqueta[nuevo] = None
    vecinos[u] = [(w, l) for w, l in vecinos[u] if w != v] + [(nuevo, t)]
    vecinos[v] = [(w, l) for w, l in vecinos[v] if w != u] + [(nuevo, largo - t)]
    vecinos[nuevo] = [(u, t), (v, largo - t)]

    def desde(id_, venimos_de, longitud):
        hijos = [desde(w, id_, l) for w, l in vecinos[id_] if w != venimos_de]
        return Nodo(etiqueta[id_], longitud, hijos)

    nueva = desde(nuevo, None, 0.0)
    return nueva, (etiqueta[a], etiqueta[b])


# ------------------------------------------------------------------------------ dibujo
def etiqueta_corta(nombre):
    """'Homo_sapiens' -> 'H. sapiens'."""
    partes = nombre.replace("_", " ").split()
    return f"{partes[0][0]}. {' '.join(partes[1:])}" if len(partes) > 1 else nombre


def _n_hojas(nodo):
    return 1 if nodo.es_hoja() else sum(_n_hojas(h) for h in nodo.hijos)


def _ordenar(nodo, orden):
    """Ordena los hijos según la posición de sus hojas en `orden` (dibujo estable)."""
    if orden is None:
        return
    for h in nodo.hijos:
        _ordenar(h, orden)
    nodo.hijos.sort(key=lambda h: min(orden.index(x) for x in hojas(h)))


def _copiar(nodo):
    return Nodo(nodo.nombre, nodo.longitud, [_copiar(h) for h in nodo.hijos])


def dibujar_filograma(ax, raiz, orden=None, barra=0.02, color="#1f3a5f", margen=0.045):
    """Árbol enraizado horizontal; la longitud horizontal es proporcional a la distancia."""
    raiz = _copiar(raiz)
    _ordenar(raiz, orden)
    pos_y, contador = {}, [0]

    def asignar(nodo):
        if nodo.es_hoja():
            pos_y[id(nodo)] = contador[0]
            contador[0] += 1
        else:
            for h in nodo.hijos:
                asignar(h)
            ys = [pos_y[id(h)] for h in nodo.hijos]
            pos_y[id(nodo)] = (min(ys) + max(ys)) / 2

    asignar(raiz)
    xmax = [0.0]

    def trazar(nodo, x):
        for h in nodo.hijos:
            x2 = x + h.longitud
            ax.plot([x, x], [pos_y[id(nodo)], pos_y[id(h)]], color=color, lw=1.4,
                    solid_capstyle="round")
            ax.plot([x, x2], [pos_y[id(h)]] * 2, color=color, lw=1.4, solid_capstyle="round")
            if h.es_hoja():
                ax.text(x2 + 0.002, pos_y[id(h)], etiqueta_corta(h.nombre), va="center",
                        ha="left", fontsize=7.5, style="italic")
                xmax[0] = max(xmax[0], x2)
            trazar(h, x2)

    trazar(raiz, 0.0)
    ax.plot([0, 0], [pos_y[id(raiz)]] * 2, color=color, marker="o", ms=3)
    n = contador[0]
    ax.set_xlim(-0.004, xmax[0] + margen)
    ax.set_ylim(n - 0.2, -1.0)
    ax.plot([0, barra], [-0.55] * 2, color="black", lw=1.2)
    ax.text(barra / 2, -0.75, f"{barra:g}".replace(".", ","), ha="center", va="bottom",
            fontsize=7)
    ax.axis("off")


def dibujar_sin_raiz(ax, raiz, orden=None, barra=0.02, color="#9c3d1a", rotacion=0.0,
                     margen=0.06):
    """Árbol sin raíz con disposición de ángulos iguales (las longitudes están a escala)."""
    raiz = _copiar(raiz)
    _ordenar(raiz, orden)
    puntos = []

    def trazar(nodo, x, y, ini, fin):
        total = _n_hojas(nodo)
        a = ini
        for h in nodo.hijos:
            ancho = (fin - ini) * _n_hojas(h) / total
            ang = a + ancho / 2
            x2, y2 = x + h.longitud * math.cos(ang), y + h.longitud * math.sin(ang)
            ax.plot([x, x2], [y, y2], color=color, lw=1.4, solid_capstyle="round")
            puntos.append((x2, y2))
            if h.es_hoja():
                dx, dy = math.cos(ang), math.sin(ang)
                ax.text(x2 + 0.004 * dx, y2 + 0.004 * dy, etiqueta_corta(h.nombre),
                        ha="left" if dx >= -0.2 else "right", va="center",
                        fontsize=7.5, style="italic")
            else:
                trazar(h, x2, y2, a, a + ancho)
            a += ancho

    trazar(raiz, 0.0, 0.0, rotacion, rotacion + 2 * math.pi)
    xs, ys = [p[0] for p in puntos] + [0], [p[1] for p in puntos] + [0]
    ax.set_xlim(min(xs) - margen * 1.6, max(xs) + margen * 1.6)
    ax.set_ylim(min(ys) - margen, max(ys) + margen)
    ax.set_aspect("equal")
    x0, y0 = min(xs) - margen * 1.2, min(ys) - margen * 0.55
    ax.plot([x0, x0 + barra], [y0, y0], color="black", lw=1.2)
    ax.text(x0 + barra / 2, y0 + 0.004, f"{barra:g}".replace(".", ","), ha="center",
            va="bottom", fontsize=7)
    ax.axis("off")
