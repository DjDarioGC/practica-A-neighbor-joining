# Práctica A — Reconstrucción filogenética: Neighbor-Joining frente a UPGMA (COX1, cinco primates)

**Asignatura:** Bioinformática · **Curso:** 2026–2027 · **Universidad:** ULPGC · **Grado:** Ciencia e Ingeniería de Datos
**Estudiante:** Darío José Iglesias San José
**Repositorio:** <https://github.com/DjDarioGC/bioinformatica-practica-A-neighbor-joining>

Implementación **propia** de Neighbor-Joining (NJ), su verificación (matriz de solución conocida, árboles aditivos
aleatorios y comparación con `DistanceTreeConstructor.nj` de Biopython) y su comparación con el UPGMA del código
docente, usando la misma matriz de distancias *p* del gen mitocondrial COX1 de cinco primates.
Esta práctica es independiente de las actividades guiadas con Phylogeny.fr, IQ-TREE o MAFFT.

El informe (3–5 páginas) está en [`informe/Informe_Practica_A_Final.pdf`](informe/Informe_Practica_A_Final.pdf)
y su fuente editable en [`informe/informe.tex`](informe/informe.tex).

## Código propio y código del profesor

| Archivo / carpeta | Autoría | Contenido |
|---|---|---|
| `neighbor_joining.py` | **propio** | Lectura y validación de la matriz, algoritmo NJ, registro de iteraciones, exportación Newick, figura |
| `arboles.py` | **propio** | Estructura de árbol, lectura/escritura Newick, biparticiones, enraizado por punto medio, dibujo |
| `verificar_y_comparar.py` | **propio** | Pruebas, comparación con Biopython y UPGMA, figuras y tablas del informe |
| `ejecutar_todo.py`, `tests/` | **propio** | Reproducción completa y tests con pytest |
| `informe/` | **propio** | Informe en LaTeX y PDF |
| `material_docente/procesar_datos.py`, `generar_animacion.py` | **profesor, sin modificar** | Extracción de COX1, alineamiento, distancias *p*, UPGMA, animación |
| `material_docente/genbank/` y demás archivos de `material_docente/` | datos / salidas del código docente | Cinco registros GenBank y resultados que genera (`distancias.csv`, `arbol-upgma.nwk`, GIF…) |

SHA-256 de los scripts docentes tal como se recibieron (los comprueba `ejecutar_todo.py`):

```
8ab0951871b8c14abfc6eec01313362879e811567bd3670424d76c50f00dddc8  procesar_datos.py
521440c9c6ca32d0e9bd74fa41f36668512be6ac5abd4469ca4476cbb15055e1  generar_animacion.py
```

Origen del material docente: <https://mltechdrawer.github.io/BIO-BIOTEC/bloque2_analisis_secuencias/teoria/filogenetica/>.

## Instalación

Python 3.10 o superior.

```bash
python -m pip install -r requirements.txt
```

Dependencias: NumPy, Matplotlib, Biopython, Pillow (usada por `generar_animacion.py`) y pytest.
SciPy es opcional (un test lo usa para contrastar el UPGMA propio). Para compilar el informe se necesita una
distribución LaTeX con `pdflatex` (paquetes `babel`, `mathpazo`, `booktabs`, `hyperref`, `microtype`…).
Probado con Python 3.10 y 3.13, NumPy 2.2/2.5, Matplotlib 3.10/3.11 y Biopython 1.88.

## Reproducir los resultados

Todo de una vez:

```bash
python ejecutar_todo.py
```

Por pasos:

```bash
cd material_docente && python procesar_datos.py && python generar_animacion.py && cd ..   # código docente
python neighbor_joining.py            # NJ propio -> resultados/nj/ y figuras/arbol-nj-sin-raiz.png
python verificar_y_comparar.py        # verificación, comparación, figuras y resultados/cifras.tex
python -m pytest -q                   # tests
cd informe && pdflatex informe.tex && pdflatex informe.tex
```

`neighbor_joining.py` acepta otra matriz: `python neighbor_joining.py --matriz mi_matriz.csv --salida carpeta/`
(CSV con nombres en la primera fila y la primera columna).

## Estructura

```
material_docente/   código del profesor (sin modificar), GenBank y sus salidas
resultados/nj/      arbol-nj.nwk, iteraciones-nj.json/.txt, matriz-Q-paso-k.csv
resultados/         verificacion.json, cifras.tex (tablas y cifras del informe), comparacion/*.csv
figuras/            fig1_arboles, fig2_residuos, arbol-nj-sin-raiz.png, arbol-upgma-enraizado.png
informe/            informe.tex, repositorio.tex (URL), Informe_Practica_A_Final.pdf
tests/              pruebas automáticas
```

## Resultados principales

- NJ propio sobre COX1: `((Hs,Pt),Gg,(Pp,Hl))` sin raíz (Hs = *H. sapiens*, Pt = *P. troglodytes*, Gg = *G. gorilla*,
  Pp = *P. pygmaeus*, Hl = *H. lar*); Newick en `resultados/nj/arbol-nj.nwk`.
- Frente a Biopython NJ: misma topología y diferencia máxima de distancias entre hojas ≈ 3·10⁻¹⁷.
- Matriz de prueba A–D: se recupera exactamente el árbol conocido `(C:4,D:4,(A:2,B:3):3)`.
- UPGMA y NJ dan la misma topología sin raíz con estas distancias; difieren en orden de fusión, supuesto de reloj
  molecular y raíz. Un cuarteto de ramas largas (test) muestra un caso en que UPGMA falla y NJ no.
- Todos los números del informe proceden de `resultados/verificacion.json` y `resultados/cifras.tex`.

## Notas

- `procesar_datos.py` y `generar_animacion.py` escriben en `material_docente/`; volver a ejecutarlos regenera
  esas salidas (con saltos de línea del sistema operativo).
- `DistanceTreeConstructor.upgma` de Biopython promedia con pesos iguales (WPGMA), por lo que no se usa para auditar
  el UPGMA docente (que pondera por tamaño de grupo); se emplea un UPGMA propio y, en un test, SciPy.
- Si el repositorio se publica con otro nombre, cambiar la URL en `informe/repositorio.tex` y en este README, y
  recompilar el informe.

## Referencias

Saitou & Nei (1987) *Mol. Biol. Evol.* 4:406–425 · Studier & Keppler (1988) *Mol. Biol. Evol.* 5:729–731 ·
Sokal & Michener (1958) *Univ. Kansas Sci. Bull.* 38:1409–1438 · Cock et al. (2009) *Bioinformatics* 25:1422–1423.
Lista completa en el informe.
