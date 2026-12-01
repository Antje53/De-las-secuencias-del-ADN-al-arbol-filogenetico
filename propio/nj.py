import sys
from pathlib import Path
from itertools import combinations
import csv, io, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio import Phylo

ROOT = Path(__file__).resolve().parent
DADO = ROOT.parent / 'proporcionado'      # código y datos facilitados
SALIDA = ROOT / 'resultados'              # todo lo que genera este script
TOL = 1e-8
short = {'Homo sapiens': 'Human', 'Pan troglodytes': 'Chimpanzee', 'Gorilla gorilla': 'Gorilla',
         'Pongo pygmaeus': 'Orangutan', 'Hylobates lar': 'Gibbon'}


def leer_matriz(ruta):
    if not Path(ruta).exists():
        raise FileNotFoundError(f'No existe {ruta}. Ejecuta antes proporcionado/procesar_datos.py')
    with open(ruta, newline='', encoding='utf-8') as h:
        filas = list(csv.reader(h))
    names = filas[0][1:]
    if [fila[0] for fila in filas[1:]] != names:
        raise ValueError('Los nombres de filas y columnas no coinciden')
    return names, [[float(v) for v in fila[1:]] for fila in filas[1:]]


def validar(names, M):
    n = len(names)
    if n < 3 or len(set(names)) != n or len(M) != n or any(len(fila) != n for fila in M):
        raise ValueError('La matriz debe ser cuadrada, con al menos 3 especies distintas')
    for i in range(n):
        for j in range(n):
            if not math.isfinite(M[i][j]) or M[i][j] < -TOL:
                raise ValueError('Hay distancias negativas o no válidas')
            if abs(M[i][j] - M[j][i]) > TOL:
                raise ValueError('La matriz no es simétrica')
        if abs(M[i][i]) > TOL:
            raise ValueError('La diagonal no es nula')


def neighbor_joining(names, M):
    validar(names, M)
    dists = {frozenset([names[i], names[j]]): M[i][j] for i in range(len(names)) for j in range(i)}

    def d(a, b):
        return dists[frozenset([a, b])]

    nodos = {x: x.replace(' ', '_') for x in names}    # nodo -> texto Newick
    steps = []
    while len(nodos) > 3:
        n = len(nodos)
        # 1. Suma de distancias de cada nodo y matriz Q
        r = {a: sum(d(a, b) for b in nodos if b != a) for a in nodos}
        Q = {(a, b): (n - 2) * d(a, b) - r[a] - r[b] for a, b in combinations(nodos, 2)}
        # 2. Se elige la pareja con menor Q (si hay empate, la primera)
        empates = [p for p in Q if Q[p] <= min(Q.values()) + TOL]
        x, y = empates[0]
        # 3. Longitudes de las dos ramas nuevas
        lx = d(x, y) / 2 + (r[x] - r[y]) / (2 * (n - 2))
        ly = d(x, y) - lx
        # 4. Distancias del nodo nuevo al resto
        new = f'N{len(steps) + 1}'
        nd = {z: (d(x, z) + d(y, z) - d(x, y)) / 2 for z in nodos if z not in (x, y)}
        steps.append({'unidos': [x, y], 'new': new, 'Q': Q, 'empates': empates,
                      'ramas': {x: lx, y: ly}, 'updated': nd})
        # 5. Los dos nodos se sustituyen por el nuevo
        nw = f'({nodos[x]}:{lx:.9f},{nodos[y]}:{ly:.9f})'
        del nodos[x], nodos[y]
        nodos = {new: nw, **nodos}
        for z, v in nd.items():
            dists[frozenset([new, z])] = v
    # Unión final: los tres nodos restantes se conectan a un nodo central
    a, b, c = nodos
    ramas = {a: (d(a, b) + d(a, c) - d(b, c)) / 2,
             b: (d(a, b) + d(b, c) - d(a, c)) / 2,
             c: (d(a, c) + d(b, c) - d(a, b)) / 2}
    steps.append({'unidos': [a, b, c], 'new': f'N{len(steps) + 1}', 'Q': {}, 'empates': [],
                  'ramas': ramas, 'updated': {}})
    newick = '(' + ','.join(f'{nodos[k]}:{v:.9f}' for k, v in ramas.items()) + ');'
    return newick, steps


if __name__ == '__main__':
    ruta = Path(sys.argv[1]) if len(sys.argv) > 1 else DADO / 'distancias.csv'
    SALIDA.mkdir(exist_ok=True)
    names, M = leer_matriz(ruta)
    newick, steps = neighbor_joining(names, M)
    (SALIDA / 'arbol-nj.nwk').write_text(newick + '\n', encoding='utf-8')

    # Registro de las iteraciones: en pantalla y en CSV
    with (SALIDA / 'iteraciones-nj.csv').open('w', newline='', encoding='utf-8') as h:
        w = csv.writer(h)
        w.writerow(['paso', 'nodos_unidos', 'nuevo_nodo', 'valores_Q', 'ramas', 'nuevas_distancias'])
        for k, s in enumerate(steps, 1):
            Q = {f'{a} + {b}': round(v, 6) for (a, b), v in s['Q'].items()}
            w.writerow([k, ';'.join(s['unidos']), s['new'], Q, s['ramas'], s['updated']])
            print(f"\nPaso {k}: {' + '.join(s['unidos'])} -> {s['new']}")
            for par, v in Q.items():
                print(f'  Q({par}) = {v:.6f}')
            if len(s['empates']) > 1:
                print('  Empate entre:', ' / '.join(f'{a} + {b}' for a, b in s['empates']))
            for nodo, v in s['ramas'].items():
                print(f'  Rama de {nodo}: {v:.6f}')
            for nodo, v in s['updated'].items():
                print(f"  Distancia {s['new']} - {nodo}: {v:.6f}")
    print('\nNewick:', newick)

    # Figura con el mismo estilo que el árbol UPGMA
    fig = plt.figure(figsize=(12, 6.75), facecolor='#f9fbfd')
    fig.text(.06, .93, 'Final Neighbor-Joining tree', fontsize=23, fontweight='bold', color='#18324b')
    fig.text(.06, .875, 'Mitochondrial COX1 · five primates · unrooted tree', fontsize=12, color='#4d6479')
    ax = fig.add_axes([.1, .15, .78, .67])
    tree = Phylo.read(io.StringIO(newick), 'newick')
    Phylo.draw(tree, axes=ax, do_show=False,
               label_func=lambda c: short.get(c.name.replace('_', ' '), c.name) if c.is_terminal() else None)
    ax.set_xlabel('p-distance')
    fig.savefig(SALIDA / 'arbol-nj.png', dpi=170)
    plt.close(fig)