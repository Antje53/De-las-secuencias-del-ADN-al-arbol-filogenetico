"""Verificación de Neighbor-Joining y comparación con Biopython y UPGMA.

Uso:  python propio/comparar.py   (después de procesar_datos.py)

Los árboles se comparan por sus biparticiones: cada rama separa las especies en
dos grupos. Así el resultado no depende de dónde se escriba la raíz en Newick.
"""
import io
from itertools import combinations
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from nj import leer_matriz, neighbor_joining

AQUI = Path(__file__).resolve().parent
DADO = AQUI.parent / "proporcionado"
TOL = 1e-6
lineas = []


def mostrar(texto=""):
    print(texto)
    lineas.append(texto)


def biparticiones(arbol, especies):
    """Diccionario {lado de la división: longitud de la rama}.

    El lado elegido es el que no contiene la primera especie. Si la raíz parte
    una rama en dos trozos, ambos dan la misma división y se suman.
    """
    todas = frozenset(especies)
    referencia = sorted(especies)[0]
    ramas = {}
    for clado in arbol.find_clades():
        if clado is arbol.root:
            continue
        lado = frozenset(h.name.replace("_", " ") for h in clado.get_terminals())
        if referencia in lado:
            lado = todas - lado
        ramas[lado] = ramas.get(lado, 0.0) + (clado.branch_length or 0.0)
    return ramas


def internas(ramas, n):
    """Divisiones no triviales: son las que definen la topología sin raíz."""
    return {s for s in ramas if 1 < len(s) < n - 1}


def nombre(lado, especies):
    otro = frozenset(especies) - lado
    corto = min(lado, otro, key=lambda s: (len(s), sorted(s)))
    return " + ".join(sorted(corto))


def arbol_propio(especies, D):
    newick = neighbor_joining(especies, D)[0]
    return Phylo.read(io.StringIO(newick), "newick")


def arbol_biopython(especies, D):
    triangular = [[float(D[i][j]) for j in range(i + 1)] for i in range(len(especies))]
    return DistanceTreeConstructor().nj(DistanceMatrix(list(especies), triangular))


def comparar(titulo_a, a, titulo_b, b, especies):
    n = len(especies)
    misma = internas(a, n) == internas(b, n)
    mostrar(f"{titulo_a} frente a {titulo_b}")
    mostrar(f"  Misma topología sin raíz: {'SÍ' if misma else 'NO'}")
    mostrar(f"  {'Rama (grupo que separa)':<36}{titulo_a:>13}{titulo_b:>13}{'Diferencia':>13}")
    claves = sorted(set(a) | set(b), key=lambda s: (nombre(s, especies).count("+"),
                                                    nombre(s, especies)))
    for s in claves:
        x, y = a.get(s), b.get(s)
        fx = f"{x:.6f}" if x is not None else "-"
        fy = f"{y:.6f}" if y is not None else "-"
        dif = f"{x - y:+.6f}" if x is not None and y is not None else "-"
        mostrar(f"  {nombre(s, especies):<36}{fx:>13}{fy:>13}{dif:>13}")
    return misma


def ajuste(ramas, especies, D):
    """Error entre las distancias medidas en el árbol y las de la matriz."""
    errores = []
    for i, j in combinations(range(len(especies)), 2):
        camino = sum(l for s, l in ramas.items()
                     if (especies[i] in s) != (especies[j] in s))
        errores.append(abs(camino - D[i][j]))
    return sum(errores) / len(errores), max(errores)


def primer_grupo_upgma(especies, D):
    """UPGMA une primero la pareja con menor distancia."""
    i, j = min(combinations(range(len(especies)), 2), key=lambda p: D[p[0]][p[1]])
    return especies[i], especies[j]


def main():
    # 1. Matriz pequeña con árbol conocido: A=1, B=5, C=1, D=5, interna=1
    mostrar("=== 1. Prueba con matriz pequeña ===")
    esp, D = leer_matriz(AQUI / "prueba.csv")
    propio = biparticiones(arbol_propio(esp, D), esp)
    esperado = {frozenset("BCD"): 1, frozenset("B"): 5, frozenset("C"): 1,
                frozenset("D"): 5, frozenset("CD"): 1}
    correcto = (propio.keys() == esperado.keys()
                and all(abs(propio[s] - esperado[s]) < TOL for s in esperado))
    mostrar(f"NJ propio recupera el árbol conocido: {'SÍ' if correcto else 'NO'}")
    comparar("NJ propio", propio, "Biopython",
             biparticiones(arbol_biopython(esp, D), esp), esp)
    x, y = primer_grupo_upgma(esp, D)
    mostrar(f"UPGMA uniría primero {x} + {y} (el árbol real agrupa A + B)")

    # 2. COX1: NJ propio frente a Biopython
    mostrar("\n=== 2. COX1: NJ propio frente a Biopython ===")
    esp, D = leer_matriz(DADO / "distancias.csv")
    propio = biparticiones(arbol_propio(esp, D), esp)
    referencia = biparticiones(arbol_biopython(esp, D), esp)
    comparar("NJ propio", propio, "Biopython", referencia, esp)
    mayor = max(abs(propio.get(s, 0) - referencia.get(s, 0))
                for s in set(propio) | set(referencia))
    mostrar(f"  Mayor diferencia de longitud: {mayor:.2e}")

    # 3. COX1: NJ frente a UPGMA
    mostrar("\n=== 3. COX1: NJ frente a UPGMA ===")
    upgma = biparticiones(Phylo.read(DADO / "arbol-upgma.nwk", "newick"), esp)
    comparar("NJ propio", propio, "UPGMA", upgma, esp)
    mostrar("\nAjuste a la matriz de distancias (error absoluto)")
    for titulo, ramas in (("NJ", propio), ("UPGMA", upgma)):
        medio, maximo = ajuste(ramas, esp, D)
        mostrar(f"  {titulo:<6} medio = {medio:.6f}   máximo = {maximo:.6f}")

    salida = AQUI / "resultados"
    salida.mkdir(exist_ok=True)
    (salida / "comparacion.txt").write_text("\n".join(lineas) + "\n", encoding="utf-8")
    print("\nGuardado en:", salida / "comparacion.txt")


if __name__ == "__main__":
    main()
