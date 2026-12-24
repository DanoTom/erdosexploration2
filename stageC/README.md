# Etapa C — la constante general (exploración, sin resultados probados)

Objetivo: probar que todo grafo sin triángulos tiene una mitad con a lo sumo c·n² aristas, con c menor que 0.023
(la mejor constante registrada en `PROBLEM.md`; buscada de nuevo el 24 dic 2026, sin cambios).

**Todo lo de esta carpeta es [NUMÉRICO] o [CONJETURA]. No hay ninguna cota nueva.**

## Idea
Si β(F,w) ≥ b0, cada k-upla de raíces de F da un punto (m, e): masas de las clases de adyacencia y densidades de aristas entre clases.
Ese punto está en K_{b0}, el conjunto donde toda mitad constante por clases cuesta ≥ b0. Preguntamos si existe una pseudo-distribución y
(positiva en el sentido de las álgebras de banderas) cuyos momentos por tipo de raíz sean mezclas de puntos de K_{b0}.
Si no existe, β < b0. Se resuelve por generación de columnas; el dual da polinomios P_σ ≥ 0 en K_{b0}.

- **"Factible" es confiable** (se exhibe la solución, salvo tolerancia numérica). **"Infactible" no lo es** mientras el mínimo de P_σ sobre K_{b0} salga de una
  búsqueda local. Ya nos engañó varias veces: ver "Falsas alarmas".

## Programas (`src/`)
| Archivo | Qué hace |
|---|---|
| `genu.cpp`, `genc.cpp` | densidades, bloques PSD y momentos; sin color y con dos colores (rojo = mitad óptima S) |
| `ipm.py` | punto interior propio (NT, Mehrotra) con bloques, holguras y término proximal |
| `atoms.py`, `bundleu.py` | método sin color, tipos finos; el segundo usa un método de haces |
| `classes.py` | tipos **gruesos**: patrones agrupados en ≤ 4 clases (pocas dimensiones, apto para certificar) |
| `atomsc.py`, `run6c.py` | versión coloreada |
| `atomsk.py` | versión coloreada + condición KKT de pesos óptimos |
| `ceiling.py`, `ceil2.py`, `types4.py` | techo de cada familia de raíces en grafos concretos |
| `exact_graph.py`, `check_coloured.py`, `check_kkt.py` | validación contra grafos con pesos, exactos |
| `gen.cpp`, `sdp.py`, `csdp.py` | primer prototipo, reemplazado |

## Condición KKT (con demostración corta en el encabezado de `atomsk.py`)
Si w maximiza β(F,·), hay una medida μ sobre mitades óptimas S con umbral θ_S tal que E_μ[θ_S/2 + 1_S(v)(D_v(S) − θ_S)] = 2β para todo v.
Validada en maximizadores locales reales, incluido uno no transitivo (Grötzsch, β = 3/160).

## Falsas alarmas (para no repetirlas)
- "0.0240 infactible con N=7" y "0.0255 infactible con N=5 coloreado": la búsqueda de precios no encontraba el mínimo.
- "f = 0.37 en 0.0232": los momentos gruesos de los tipos con simetría no sumaban las imágenes. Corregido y verificado a 1e-16.
- El objetivo "estancado" era falta de columnas, por podar el conjunto de puntos.
