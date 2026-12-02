"""Figura comparativa UPGMA / NJ y estadísticas adicionales.

Uso:  python propio/figura.py   (después de procesar_datos.py y nj.py)

Lee proporcionado/arbol-upgma.nwk y propio/resultados/arbol-nj.nwk y genera:
  resultados/figura-comparacion.png / .pdf   (a) UPGMA enraizado, (b) NJ sin raíz,
                                             (c) NJ enraizado en el punto medio
  resultados/comparacion-extra.txt           distancias raíz-hoja, Jukes-Cantor
"""
import io
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

from comparar import biparticiones, internas
from nj import leer_matriz, neighbor_joining

AQUI = Path(__file__).resolve().parent
DADO = AQUI.parent / "proporcionado"
SALIDA = AQUI / "resultados"
NAVY, TERRA, SLATE = "black", "#7a7a7a", "#333333"   # escala de grises (informe formal)
ETIQ = {"Homo sapiens": "Humano", "Pan troglodytes": "Chimpancé", "Gorilla gorilla": "Gorila",
        "Pongo pygmaeus": "Orangután", "Hylobates lar": "Gibón"}
ORDEN = ["Homo sapiens", "Pan troglodytes", "Gorilla gorilla", "Pongo pygmaeus", "Hylobates lar"]
lineas = []


def mostrar(texto=""):
    print(texto)
    lineas.append(texto)


# ---------------------------------------------------------------- árboles como aristas
def a_aristas(arbol):
    """Árbol de Biopython -> lista de aristas (padre, hijo, longitud) y nombre de la raíz."""
    ids, aristas = {}, []

    def nombre(c):
        if c.is_terminal():
            return c.name.replace("_", " ")
        ids.setdefault(id(c), f"nodo{len(ids) + 1}")
        return ids[id(c)]

    for c in arbol.find_clades(order="level"):
        for h in c.clades:
            aristas.append((nombre(c), nombre(h), h.branch_length or 0.0))
    return aristas, nombre(arbol.root)


def adyacencia(aristas):
    ady = {}
    for a, b, l in aristas:
        ady.setdefault(a, {})[b] = l
        ady.setdefault(b, {})[a] = l
    return ady


def distancias_desde(ady, origen):
    dist, pila = {origen: 0.0}, [origen]
    while pila:
        x = pila.pop()
        for y, l in ady[x].items():
            if y not in dist:
                dist[y] = dist[x] + l
                pila.append(y)
    return dist


def raiz_punto_medio(aristas, hojas):
    """Enraíza en el punto medio del camino más largo entre dos hojas."""
    ady = adyacencia(aristas)
    h1, h2 = max(((a, b) for a in hojas for b in hojas),
                 key=lambda p: distancias_desde(ady, p[0])[p[1]])
    mitad = distancias_desde(ady, h1)[h2] / 2
    padre, pila = {h1: None}, [h1]
    while pila:
        x = pila.pop()
        for y in ady[x]:
            if y not in padre:
                padre[y] = x
                pila.append(y)
    camino, x = [], h2
    while x is not None:
        camino.append(x)
        x = padre[x]
    camino.reverse()
    acum = 0.0
    for a, b in zip(camino[:-1], camino[1:]):
        l = ady[a][b]
        if acum + l >= mitad - 1e-12:
            resto = [e for e in aristas if {e[0], e[1]} != {a, b}]
            return resto + [(a, "RAIZ", mitad - acum), (b, "RAIZ", l - (mitad - acum))], "RAIZ"
        acum += l


# ---------------------------------------------------------------- dibujo
def dibujar_enraizado(ax, aristas, raiz, titulo):
    ady = adyacencia(aristas)
    x, y = {raiz: 0.0}, {}

    def rec(n, p):
        hijos = [c for c in ady[n] if c != p]
        for c in hijos:
            x[c] = x[n] + ady[n][c]
        if not hijos:
            y[n] = ORDEN.index(n)
            return
        for c in hijos:
            rec(c, n)
        y[n] = sum(y[c] for c in hijos) / len(hijos)

    def hojas_de(n, p):
        hs = [c for c in ady[n] if c != p]
        return {n} if not hs else set().union(*[hojas_de(c, n) for c in hs])

    def dib(n, p):
        hijos = [c for c in ady[n] if c != p]
        if not hijos:
            return
        ax.plot([x[n]] * 2, [min(y[c] for c in hijos), max(y[c] for c in hijos)], color=NAVY, lw=2)
        for c in hijos:
            col = TERRA if hojas_de(c, n) <= {"Homo sapiens", "Pan troglodytes"} else NAVY
            ax.plot([x[n], x[c]], [y[c], y[c]], color=col, lw=2)
            if ady[n][c] > 0.03:
                ax.text((x[n] + x[c]) / 2, y[c] - .08, f"{ady[n][c]:.4f}", fontsize=6.5,
                        color=SLATE, ha="center", va="bottom")
            dib(c, n)

    rec(raiz, None)
    dib(raiz, None)
    for h in ORDEN:
        ax.plot(x[h], y[h], "o", color=NAVY, ms=4)
        ax.text(x[h] + .002, y[h], ETIQ[h], fontsize=8.5, va="center", fontweight="bold", color=NAVY)
    ax.plot([0, 0.02], [4.8, 4.8], color="k", lw=1.5)
    ax.text(0.01, 4.95, "0.02", fontsize=7, ha="center", va="top")
    ax.set_title(titulo, fontsize=9.5, color=NAVY, fontweight="bold")
    ax.set_xlim(-.005, max(x.values()) * 1.55)
    ax.set_ylim(5.1, -.7)
    ax.axis("off")


def dibujar_sin_raiz(ax, aristas, centro, titulo, rot=1.95):
    ady = adyacencia(aristas)
    pos = {centro: (0.0, 0.0)}

    def n_hojas(n, p):
        hs = [c for c in ady[n] if c != p]
        return 1 if not hs else sum(n_hojas(c, n) for c in hs)

    def rec(n, p, a0, a1):
        hijos = [c for c in ady[n] if c != p]
        tot = sum(n_hojas(c, n) for c in hijos)
        a = a0
        for c in hijos:
            w = (a1 - a0) * n_hojas(c, n) / tot
            ang = a + w / 2
            pos[c] = (pos[n][0] + ady[n][c] * math.cos(ang), pos[n][1] + ady[n][c] * math.sin(ang))
            rec(c, n, a, a + w)
            a += w

    rec(centro, None, rot, rot + 2 * math.pi)
    for a, b, l in aristas:
        col = TERRA if {a, b} & {"Homo sapiens", "Pan troglodytes"} else NAVY
        ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], color=col, lw=2, solid_capstyle="round")
        if l > 0.03:
            dx, dy = pos[b][0] - pos[a][0], pos[b][1] - pos[a][1]
            nr = math.hypot(dx, dy)
            ax.text((pos[a][0] + pos[b][0]) / 2 - .016 * dy / nr, (pos[a][1] + pos[b][1]) / 2 + .016 * dx / nr,
                    f"{l:.4f}", fontsize=6.5, color=SLATE, ha="center", va="center",
                    bbox=dict(fc="white", ec="none", pad=.3))
    xs = [p[0] for p in pos.values()]
    ys = [p[1] for p in pos.values()]
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    for h in ORDEN:
        px, py = pos[h]
        ang = math.atan2(py - cy, px - cx)
        ax.plot(px, py, "o", color=TERRA if h in ORDEN[:2] else NAVY, ms=5)
        ax.text(px + .006 * math.cos(ang), py + .006 * math.sin(ang), ETIQ[h], fontsize=8.5,
                ha="left" if math.cos(ang) >= 0 else "right", va="center", fontweight="bold", color=NAVY)
    ax.plot([-.03, -.01], [min(ys) - .012] * 2, color="k", lw=1.5)
    ax.text(-.02, min(ys) - .016, "0.02", fontsize=7, ha="center", va="top")
    ax.set_title(titulo, fontsize=9.5, color=NAVY, fontweight="bold")
    ax.set_aspect("equal")
    ax.margins(.30)
    ax.axis("off")


# ---------------------------------------------------------------- UPGMA mínimo (solo para Jukes-Cantor)
def upgma_newick(names, M):
    """Réplica mínima de UPGMA con la misma fórmula que procesar_datos.py."""
    dist = {frozenset([names[i], names[j]]): M[i][j] for i in range(len(names)) for j in range(i)}
    cl = {n: {"m": 1, "h": 0.0, "nw": n.replace(" ", "_")} for n in names}
    k = 0
    while len(cl) > 1:
        key = min(dist, key=lambda s: (dist[s], tuple(sorted(s))))
        x, y = sorted(key)
        d, k = dist[key], k + 1
        h = d / 2
        nd = {z: (cl[x]["m"] * dist[frozenset([x, z])] + cl[y]["m"] * dist[frozenset([y, z])])
                 / (cl[x]["m"] + cl[y]["m"]) for z in cl if z not in (x, y)}
        nw = f"({cl[x]['nw']}:{h - cl[x]['h']:.9f},{cl[y]['nw']}:{h - cl[y]['h']:.9f})"
        dist = {s: v for s, v in dist.items() if x not in s and y not in s}
        m = cl[x]["m"] + cl[y]["m"]
        del cl[x], cl[y]
        cl[f"G{k}"] = {"m": m, "h": h, "nw": nw}
        for z, v in nd.items():
            dist[frozenset([f"G{k}", z])] = v
    return next(iter(cl.values()))["nw"] + ";"


def main():
    SALIDA.mkdir(exist_ok=True)
    nj_t = Phylo.read(SALIDA / "arbol-nj.nwk", "newick")
    up_t = Phylo.read(DADO / "arbol-upgma.nwk", "newick")
    ar_nj, centro = a_aristas(nj_t)
    ar_up, raiz_up = a_aristas(up_t)
    ar_mp, raiz_mp = raiz_punto_medio(ar_nj, ORDEN)

    fig, axs = plt.subplots(1, 3, figsize=(7.3, 2.75), gridspec_kw={"width_ratios": [1, 1.05, 1]})
    dibujar_enraizado(axs[0], ar_up, raiz_up, "(a) UPGMA (enraizado)")
    dibujar_sin_raiz(axs[1], ar_nj, centro, "(b) NJ (sin raíz)")
    dibujar_enraizado(axs[2], ar_mp, raiz_mp, "(c) NJ enraizado (punto medio)")
    fig.tight_layout(w_pad=.6)
    fig.savefig(SALIDA / "figura-comparacion.png", dpi=300)
    fig.savefig(SALIDA / "figura-comparacion.pdf")
    plt.close(fig)

    # --- distancias raíz-hoja
    mostrar("=== Distancia de la raíz a cada hoja ===")
    for titulo, ar, raiz in (("UPGMA", ar_up, raiz_up), ("NJ (raíz en el punto medio)", ar_mp, raiz_mp)):
        d = distancias_desde(adyacencia(ar), raiz)
        v = [d[h] for h in ORDEN]
        mostrar(f"{titulo}")
        for h in ORDEN:
            mostrar(f"  {h:<18}{d[h]:.6f}")
        mostrar(f"  rango = {max(v) - min(v):.6f}  ({100 * (max(v) - min(v)) / (sum(v) / len(v)):.1f} % de la media)")
    mostrar("Raíz de NJ en el punto medio: ramas " + ", ".join(
        f"{a}-{b} = {l:.6f}" for a, b, l in ar_mp if "RAIZ" in (a, b)))

    # --- topología enraizada igual?
    def clados(ar, raiz):
        ady, out = adyacencia(ar), set()

        def rec(n, p):
            hs = [c for c in ady[n] if c != p]
            s = {n} if not hs else set().union(*[rec(c, n) for c in hs])
            if hs and n != raiz:
                out.add(frozenset(s))
            return s
        rec(raiz, None)
        return out
    mostrar(f"\nMisma topología enraizada (NJ con raíz en el punto medio frente a UPGMA): "
            f"{'SÍ' if clados(ar_mp, 'RAIZ') == clados(ar_up, raiz_up) else 'NO'}")

    # --- robustez: distancias de Jukes-Cantor
    mostrar("\n=== Robustez: corrección de Jukes-Cantor d = -3/4 ln(1 - 4p/3) ===")
    names, M = leer_matriz(DADO / "distancias.csv")
    J = [[0.0 if i == j else -0.75 * math.log(1 - 4 * M[i][j] / 3) for j in range(len(names))]
         for i in range(len(names))]
    n = len(names)
    nj_p = biparticiones(nj_t, names)
    nj_j = biparticiones(Phylo.read(io.StringIO(neighbor_joining(names, J)[0]), "newick"), names)
    up_p = biparticiones(up_t, names)
    up_j = biparticiones(Phylo.read(io.StringIO(upgma_newick(names, J)), "newick"), names)
    # la réplica debe reproducir el UPGMA facilitado con las distancias p
    rep = biparticiones(Phylo.read(io.StringIO(upgma_newick(names, M)), "newick"), names)
    dif = max(abs(rep.get(s, 0) - up_p.get(s, 0)) for s in set(rep) | set(up_p))
    mostrar(f"Réplica de UPGMA frente a arbol-upgma.nwk (distancias p): diferencia máxima {dif:.1e}")
    mostrar(f"NJ con Jukes-Cantor, misma topología que con p: {'SÍ' if internas(nj_j, n) == internas(nj_p, n) else 'NO'}")
    mostrar(f"UPGMA con Jukes-Cantor, misma topología que con p: {'SÍ' if internas(up_j, n) == internas(up_p, n) else 'NO'}")

    (SALIDA / "comparacion-extra.txt").write_text("\n".join(lineas) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
