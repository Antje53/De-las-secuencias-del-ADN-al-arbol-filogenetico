# Práctica A: reconstrucción filogenética (UPGMA frente a Neighbor-Joining)

Secuencias del gen mitocondrial COX1 de cinco primates. Se revisa el código facilitado
(UPGMA), se implementa Neighbor-Joining propio y se compara con UPGMA y con Biopython.

## Estructura

| Carpeta | Contenido |
|---|---|
| `proporcionado/` | Código y datos **facilitados** por la asignatura (`procesar_datos.py`, `generar_animacion.py`, `genbank/`) y sus salidas. |
| `propio/` | Código **propio**: `nj.py` (Neighbor-Joining), `comparar.py` (verificación y comparación), `prueba.csv` (matriz de prueba) y `resultados/`. |
| `informe/` | Informe en LaTeX (`informe.tex`) y sus figuras. |

## Requisitos

Python 3.11 (probado) y las bibliotecas de `requirements.txt`: Biopython, matplotlib, numpy y pillow.


```powershell
# Windows (PowerShell)
python -m venv .venv
Set-ExecutionPolicy -Scope Process -ExecutionPolicy RemoteSigned   # solo afecta a esta ventana
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

## Ejecución (siempre desde la raíz del repositorio)

```
python proporcionado/procesar_datos.py       # 1. crea distancias.csv, arbol-upgma.nwk, resultados.json...
python proporcionado/generar_animacion.py    # 2. crea imagenes/construccion-upgma.gif y arbol-upgma.png
python propio/nj.py                          # 3. NJ propio -> propio/resultados/
python propio/comparar.py                    # 4. verificación y comparación -> propio/resultados/comparacion.txt
```

Los pasos 1 y 2 son opcionales: el repositorio ya incluye sus salidas. El paso 3 solo necesita
`proporcionado/distancias.csv` (o cualquier otra matriz: `python propio/nj.py otra_matriz.csv`).
El paso 4 necesita además `proporcionado/arbol-upgma.nwk`.

## Salidas de `propio/`

- `resultados/arbol-nj.nwk`: árbol NJ en formato Newick (sin raíz).
- `resultados/iteraciones-nj.csv`: registro de cada iteración (nodos unidos, valores Q, ramas, distancias actualizadas).
- `resultados/arbol-nj.png`: representación gráfica.
- `resultados/comparacion.txt`: prueba con matriz pequeña, NJ propio frente a Biopython y NJ frente a UPGMA.

## Autoría del código

- Facilitado: `proporcionado/procesar_datos.py`, `proporcionado/generar_animacion.py`.
- Propio: `propio/nj.py`, `propio/comparar.py`, `propio/prueba.csv`.
- Biopython se usa en `nj.py` solo para leer el Newick y dibujar, y en `comparar.py`
  (`DistanceTreeConstructor.nj`) únicamente como implementación de referencia.
