"""Reproduce todo el trabajo de la Práctica A con un solo comando:  python ejecutar_todo.py

Pasos: (0) comprueba que los scripts del profesor no se han modificado, (1) ejecuta
procesar_datos.py, (2) ejecuta generar_animacion.py, (3) NJ propio, (4) verificación y
comparación con UPGMA/Biopython (figuras y tablas), (5) pytest y (6) compila el informe si
hay pdflatex. Cada paso se detiene ante un error.
"""

import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent
DOCENTE = RAIZ / "material_docente"
# SHA-256 de los scripts docentes tal como se recibieron (sin modificar).
HASH_DOCENTE = {
    "procesar_datos.py": "8ab0951871b8c14abfc6eec01313362879e811567bd3670424d76c50f00dddc8",
    "generar_animacion.py": "521440c9c6ca32d0e9bd74fa41f36668512be6ac5abd4469ca4476cbb15055e1",
}


def ejecutar(titulo, comando, carpeta=RAIZ, silencioso=False):
    print(f"\n=== {titulo} ===", flush=True)
    resultado = subprocess.run(comando, cwd=carpeta, capture_output=silencioso, text=True,
                               encoding="utf-8", errors="replace")
    if resultado.returncode != 0:
        if silencioso:
            print(resultado.stdout[-2000:], resultado.stderr[-2000:])
        sys.exit(f"ERROR en el paso: {titulo}")


def main():
    print("=== 0. Integridad de los scripts docentes ===")
    for nombre, esperado in HASH_DOCENTE.items():
        real = hashlib.sha256((DOCENTE / nombre).read_bytes()).hexdigest()
        print(f"  {nombre}: {'idéntico al original recibido' if real == esperado else 'MODIFICADO'}")
        if real != esperado:
            sys.exit("Los scripts docentes no deben modificarse.")
    ejecutar("1. Código docente: procesar_datos.py", [sys.executable, "procesar_datos.py"],
             DOCENTE, silencioso=True)
    ejecutar("2. Código docente: generar_animacion.py", [sys.executable, "generar_animacion.py"],
             DOCENTE, silencioso=True)
    ejecutar("3. Neighbor-Joining propio", [sys.executable, "neighbor_joining.py"],
             silencioso=True)
    ejecutar("4. Verificación y comparación NJ/UPGMA", [sys.executable, "verificar_y_comparar.py"],
             silencioso=True)
    ejecutar("5. Tests (pytest)", [sys.executable, "-m", "pytest", "-q"])
    if shutil.which("pdflatex"):
        for _ in range(2):  # dos pasadas para referencias cruzadas
            ejecutar("6. Informe (pdflatex)", ["pdflatex", "-interaction=nonstopmode", "informe.tex"],
                     RAIZ / "informe", silencioso=True)
        shutil.copy(RAIZ / "informe" / "informe.pdf", RAIZ / "informe" / "Informe_Practica_A_Final.pdf")
    else:
        print("\n(6. pdflatex no está instalado: se omite la compilación del informe.)")
    print("\nHecho. Resultados en resultados/, figuras en figuras/, informe en informe/.")


if __name__ == "__main__":
    main()
