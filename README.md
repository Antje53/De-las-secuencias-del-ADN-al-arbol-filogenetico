# De las secuencias del ADN al árbol filogenético

**Práctica A: reconstrucción filogenética. Análisis de código existente, implementación algorítmica y comparación con UPGMA.**

| | |
|---|---|
| Universidad | Universidad de Las Palmas de Gran Canaria |
| Grado | Grado en Ciencia e Ingeniería de Datos |
| Asignatura | Bioinformática (40397) |
| Autoras | Kimberly Casimiro Torres y Leonoor Antje Barton |
| Fecha | 2 de diciembre de 2026 |
| Informe | [`informe/informe.pdf`](informe/informe.pdf) (fuente LaTeX en [`informe/informe.tex`](informe/informe.tex)) |

## Descripción

Se trabaja con secuencias del gen mitocondrial COX1 de cinco primates (humano, chimpancé, gorila, orangután y gibón). La práctica consta de tres partes:

1. Revisar y ejecutar el código facilitado (`procesar_datos.py` y `generar_animacion.py`), que calcula la matriz de distancias *p* y construye el árbol con UPGMA.
2. Implementar **Neighbor-Joining (NJ) propio**, sin usar ninguna función de biblioteca que lo implemente.
3. Verificarlo (matriz pequeña de resultado conocido y comparación con Biopython) y compararlo con UPGMA: agrupaciones, topología, longitudes de rama, con raíz y sin raíz, reloj molecular y limitaciones.

## Resultados principales

| Aspecto | UPGMA (facilitado) | NJ (propio) |
|---|---|---|
| Primera pareja unida | Humano + chimpancé | Orangután + gibón |
| Topología sin raíz | Humano con chimpancé y orangután con gibón | Idéntica |
| Árbol | Con raíz, ultramétrico | Sin raíz |
| Ramas de humano y chimpancé | Iguales (0.04345) | Distintas (0.04499 y 0.04191) |
| Error medio frente a la matriz | 0.003221 | 0.002886 |

Verificación del NJ propio:

| Prueba | Resultado |
|---|---|
| Matriz de 4 taxones de resultado conocido (`prueba.csv`) | Recupera las 5 ramas |
| Matriz de 5 taxones resuelta a mano | Las 7 ramas coinciden |
| 300 árboles aditivos aleatorios (4 a 14 hojas) | 0 fallos |
| 6 matrices no válidas | 6 de 6 rechazadas |
| COX1: NJ propio frente a `DistanceTreeConstructor.nj` de Biopython | Misma topología, diferencia máxima 3.75e-10 |
| 50 matrices no aditivas frente a Biopython | 0 topologías distintas, diferencia máxima 5.0e-10 |

Los resultados son una hipótesis sobre un único gen y no demuestran la filogenia de las especies.

## Estructura del repositorio

| Carpeta o archivo | Contenido |
|---|---|
| `proporcionado/` | Código y datos **facilitados** por la asignatura (`procesar_datos.py`, `generar_animacion.py`, `genbank/`) y sus salidas (`distancias.csv`, `arbol-upgma.nwk`, etc.). |
| `propio/` | Código **propio**: `nj.py`, `comparar.py`, `pruebas.py`, `figura.py` y `prueba.csv`, más la carpeta `resultados/`. |
| `informe/` | Informe en PDF y en LaTeX (`informe.pdf`, `informe.tex`) y las dos figuras que usa. |
| `requirements.txt` | Bibliotecas necesarias. |

## Autoría del código

| Archivo | Origen | Bibliotecas |
|---|---|---|
| `proporcionado/procesar_datos.py` | Facilitado | Biopython |
| `proporcionado/generar_animacion.py` | Facilitado | Biopython, matplotlib, numpy, pillow |
| `propio/nj.py` | **Propio** | Estándar de Python (`csv`, `math`, `itertools`, `pathlib`); Biopython (`Phylo`) solo para leer Newick y dibujar; matplotlib |
| `propio/comparar.py` | **Propio** | Biopython (`Phylo`; `DistanceTreeConstructor.nj` solo como implementación de referencia) |
| `propio/pruebas.py`, `propio/figura.py`, `propio/prueba.csv` | **Propio** | Las de `nj.py` y `comparar.py`; matplotlib |

## Requisitos

Python 3.11 y las bibliotecas de `requirements.txt`: Biopython, matplotlib, numpy y pillow.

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
python propio/pruebas.py                     # 5. pruebas adicionales -> propio/resultados/pruebas.txt
python propio/figura.py                      # 6. figura comparativa y estadísticas -> propio/resultados/
```

Los pasos 1 y 2 son opcionales: el repositorio ya incluye sus salidas. El paso 3 solo necesita `proporcionado/distancias.csv` (o cualquier otra matriz: `python propio/nj.py otra_matriz.csv`). Los pasos 4 y 6 necesitan además `proporcionado/arbol-upgma.nwk`; el 6 necesita también haber ejecutado el 3. El paso 5 es independiente.

La ejecución es correcta si `comparar.py` imprime «NJ propio recupera el árbol conocido: SÍ», «Misma topología sin raíz: SÍ» y «Mayor diferencia de longitud: 3.75e-10».

## Salidas de `propio/resultados/`

| Archivo | Contenido |
|---|---|
| `arbol-nj.nwk` | Árbol NJ en formato Newick (sin raíz) |
| `iteraciones-nj.csv` | Registro de cada iteración: nodos unidos, todos los valores Q, ramas y distancias actualizadas |
| `arbol-nj.png` | Representación gráfica del árbol NJ |
| `comparacion.txt` | Matriz pequeña de prueba, NJ propio frente a Biopython y NJ frente a UPGMA |
| `pruebas.txt` | Validación de la matriz, matriz de 5 taxones a mano, 300 árboles aditivos y 50 matrices no aditivas |
| `figura-comparacion.png` | (a) UPGMA con raíz, (b) NJ sin raíz, (c) NJ con raíz en el punto medio |
| `comparacion-extra.txt` | Distancias raíz-hoja y comprobación con la corrección de Jukes-Cantor |

## Uso de inteligencia artificial

Se ha utilizado Claude (Anthropic) como apoyo en la revisión del código, la verificación de los resultados y la redacción y maquetación del informe. El análisis y las conclusiones han sido revisados por las autoras.
