"""Pruebas adicionales de verificación de nj.py (Neighbor-Joining propio).

Uso:  python propio/pruebas.py        (no necesita procesar_datos.py)

A. La validación rechaza matrices incorrectas.
B. Matriz de 5 taxones con solución calculada a mano.
C. 300 matrices aditivas aleatorias: NJ debe reproducirlas exactamente.
D. 50 matrices NO aditivas aleatorias: NJ propio frente a Biopython.
"""
import random
from pathlib import Path

from comparar import ajuste, arbol_biopython, arbol_propio, biparticiones, internas
from nj import neighbor_joining, validar

AQUI = Path(__file__).resolve().parent
lineas = []


def mostrar(texto=""):
    print(texto)
    lineas.append(texto)


def distancias_de_arbol(aristas, hojas):
    """Distancia entre hojas = suma de las ramas del camino (aristas: (a, b, longitud))."""
    ady = {}
    for a, b, l in aristas:
        ady.setdefault(a, []).append((b, l))
        ady.setdefault(b, []).append((a, l))
    D = []
    for h in hojas:
        dist, pila = {h: 0.0}, [h]
        while pila:
            x = pila.pop()
            for y, l in ady[x]:
                if y not in dist:
                    dist[y] = dist[x] + l
                    pila.append(y)
        D.append([dist[g] for g in hojas])
    return D


def arbol_aditivo(n, rng):
    """Árbol aleatorio: se parte de 3 hojas y cada nueva hoja subdivide una rama."""
    ar = [("t0", "x1", rng.uniform(.1, 2)), ("t1", "x1", rng.uniform(.1, 2)),
          ("t2", "x1", rng.uniform(.1, 2))]
    for k in range(3, n):
        a, b, l = ar.pop(rng.randrange(len(ar)))
        f, x = rng.uniform(.1, 1), f"x{k}"
        ar += [(a, x, l * f), (x, b, l * (1 - f)), (f"t{k}", x, rng.uniform(.1, 2))]
    return ar


def main():
    # A. Validación
    mostrar("=== A. Validación de la matriz ===")
    n3 = ["a", "b", "c"]
    casos = {
        "no cuadrada": (n3, [[0, 1, 2], [1, 0, 3]]),
        "asimétrica": (n3, [[0, 1, 2], [1.5, 0, 3], [2, 3, 0]]),
        "diagonal no nula": (n3, [[0.1, 1, 2], [1, 0, 3], [2, 3, 0]]),
        "distancia negativa": (n3, [[0, -1, 2], [-1, 0, 3], [2, 3, 0]]),
        "valor NaN": (n3, [[0, float("nan"), 2], [float("nan"), 0, 3], [2, 3, 0]]),
        "menos de 3 taxones": (["a", "b"], [[0, 1], [1, 0]]),
    }
    rechazadas = 0
    for nombre, (esp, M) in casos.items():
        try:
            validar(esp, M)
            mostrar(f"  {nombre:<22} NO rechazada (ERROR)")
        except ValueError:
            rechazadas += 1
            mostrar(f"  {nombre:<22} rechazada")
    validar(n3, [[0, 1, 2], [1, 0, 3 + 1e-12], [2, 3, 0]])
    mostrar("  asimetría de 1e-12     aceptada (dentro de la tolerancia)")
    mostrar(f"  Casos inválidos rechazados: {rechazadas} de {len(casos)}")

    # B. Matriz de 5 taxones resuelta a mano
    mostrar("\n=== B. Matriz de 5 taxones con solución a mano ===")
    esp = list("abcde")
    D = [[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7],
         [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]]
    obtenido = biparticiones(arbol_propio(esp, D), esp)
    # a mano: terminales a=2, b=3, c=4, d=2, e=1; internas (de,abc)=2 y (cde,ab)=3
    esperado = {frozenset("bcde"): 2, frozenset("b"): 3, frozenset("c"): 4,
                frozenset("d"): 2, frozenset("e"): 1, frozenset("de"): 2,
                frozenset("cde"): 3}
    ok = obtenido.keys() == esperado.keys() and all(
        abs(obtenido[s] - esperado[s]) < 1e-6 for s in esperado)
    mostrar(f"NJ propio recupera las 7 ramas calculadas a mano: {'SÍ' if ok else 'NO'}")

    # C. Árboles aditivos aleatorios
    mostrar("\n=== C. 300 árboles aditivos aleatorios (4 a 14 hojas) ===")
    rng = random.Random(2026)
    peor, fallos = 0.0, 0
    for _ in range(300):
        n = rng.randint(4, 14)
        hojas = [f"t{i}" for i in range(n)]
        D = distancias_de_arbol(arbol_aditivo(n, rng), hojas)
        _, maximo = ajuste(biparticiones(arbol_propio(hojas, D), hojas), hojas, D)
        peor = max(peor, maximo)
        fallos += maximo > 1e-6
    mostrar(f"  Árboles que NJ no reproduce: {fallos} de 300")
    mostrar(f"  Mayor error entre distancias del árbol y de la matriz: {peor:.2e}")
    mostrar("  (el error residual es el redondeo a 9 decimales del Newick)")

    # D. Matrices no aditivas: propio frente a Biopython
    mostrar("\n=== D. 50 matrices no aditivas: NJ propio frente a Biopython ===")
    rng = random.Random(7)
    distintas, mayor = 0, 0.0
    for _ in range(50):
        n = rng.randint(4, 12)
        hojas = [f"t{i}" for i in range(n)]
        base = distancias_de_arbol(arbol_aditivo(n, rng), hojas)
        ruido = [[rng.uniform(-.15, .15) for _ in range(n)] for _ in range(n)]
        M = [[0.0 if i == j else abs(base[i][j] + (ruido[i][j] + ruido[j][i]) / 2)
              for j in range(n)] for i in range(n)]
        a = biparticiones(arbol_propio(hojas, M), hojas)
        b = biparticiones(arbol_biopython(hojas, M), hojas)
        if internas(a, n) != internas(b, n):
            distintas += 1
        else:
            mayor = max(mayor, max(abs(a.get(s, 0) - b.get(s, 0)) for s in set(a) | set(b)))
    mostrar(f"  Topologías distintas: {distintas} de 50")
    mostrar(f"  Mayor diferencia de longitud de rama: {mayor:.2e}")

    salida = AQUI / "resultados"
    salida.mkdir(exist_ok=True)
    (salida / "pruebas.txt").write_text("\n".join(lineas) + "\n", encoding="utf-8")
    print("\nGuardado en:", salida / "pruebas.txt")


if __name__ == "__main__":
    main()
