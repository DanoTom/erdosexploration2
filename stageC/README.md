# Etapa C — la constante general (exploración numérica; no se mejoró la constante)

Objetivo: probar que todo grafo sin triángulos tiene una mitad con a lo sumo c·n² aristas, con c menor que 0.023
(la mejor constante registrada en `PROBLEM.md`; buscada de nuevo el 24 dic 2026, sin cambios).

**Todo lo de esta carpeta es [NUMÉRICO] o [CONJETURA], salvo el lema de `KKT.md`. No hay ninguna cota nueva.**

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
| `gridcheck.py`, `randcheck.py` | segunda búsqueda de los mínimos de P_σ, sin mirar los puntos guardados por la corrida principal |
| `ceiling.py`, `ceil2.py`, `types4.py` | techo de cada familia de raíces en grafos concretos |
| `exact_graph.py`, `check_coloured.py`, `check_kkt.py` | validación contra grafos con pesos, exactos |
| `gen.cpp`, `sdp.py`, `csdp.py` | primer prototipo, reemplazado |

## Lema KKT [DEMOSTRADO; elemental, sin revisión externa]
Enunciado y demostración completos en [`KKT.md`](KKT.md): en un maximizador (aun local) de β(F,·) hay una mezcla de mitades óptimas que cumple una igualdad
en **todos** los vértices. Consecuencia: si la conjetura falla, falla en un grafo con pesos donde todo grado pesado es > 4/50.
Control numérico (12 semillas por grafo, solo los casos con β > 0): residuo ≤ 2·10⁻⁶.
En el programa coloreado con N=5 agregarla casi no cambió nada (0.0230 sigue factible).

## Resultados al 24 dic 2026 [NUMÉRICO]
Pregunta de cada corrida: ¿el método puede excluir b0? "Factible" = hay una pseudo-solución (error ≤ 10⁻⁵), así que **no** puede. Registros en `results/`.

| Tamaño y tipos de raíz | Factible (no excluye) | Sin decidir | Infactible |
|---|---|---|---|
| N=7: v, arista, no-arista, 2K2 (`7`) | 0.0245 (error 8·10⁻⁶) | | 0.0260 |
| N=7: lo anterior + P3 + 3K1 (`7b`) | 0.0240 (4·10⁻⁶) | | **0.0250** |
| N=8: 2K2, P3, 3K1 más los de 1 y 2 raíces (`8c`) | 0.0228 (4·10⁻⁹) | 0.0234 (4·10⁻⁵ al cortar), 0.0240 (3·10⁻³) | |
| N=8: ídem + K1+K2 (`8f`) | 0.0229 (5·10⁻⁶) | 0.0235 (1·10⁻⁴), 0.0240 (4·10⁻³) | |
| N=8: diez tipos, con K1,3, 4K1, 2K1+K2 (`8e`) | 0.0229 (8·10⁻⁶) | | |

- **Lectura: hasta N=8 el método no baja de 0.023.** Pasar de N=7 a N=8 mueve poco el umbral, y agregar tipos de 4 raíces en N=8 no cambió la respuesta en 0.0229.
- 0.0229 con errores de 5 a 8·10⁻⁶ es factible *salvo tolerancia*. Aunque hubiera un margen menor que ese, sería demasiado chico para certificarlo.
- La exclusión de 0.0250 tuvo una segunda búsqueda (`randcheck.py`), que reproduce los mínimos en 5 de los 6 tipos y no halla ninguno menor. Sigue sin ser una prueba, y 0.0250 es peor que 0.023.
- **Separar por densidad de aristas ρ no ayuda** (`7b`, 0.0228): factible con ρ en [0.25,0.26], [0.28,0.29] y [0.31,0.32]; en [0.34,0.35] quedó en 1.5·10⁻⁵ al cortar.
- **Pedir grafos regulares tampoco** (`7b`, `REG=1`): ni siquiera 1/50 se excluye con ρ en [0.25,0.255] y [0.34,0.345]; en [0.20,0.205] y [0.28,0.285] quedó en 2 a 3·10⁻⁵ al cortar.

Faltaría probar N=9 (1897 modelos contra 410). No lo corrí: cada paso del optimizador sería mucho más caro y la mejora esperable es chica.

## Cómo repetirlo
```bash
cd stageC/src && g++ -O3 -march=native -std=c++17 -o genu genu.cpp && mkdir -p a7 b8 && ./genu 7 a7 1 2 3 4 5 && ./genu 8 b8 1 2 3 4
```
La carpeta de salida tiene que existir (si no, `genu` falla sin avisar). Los otros datos: `genu 7 v7 1 2 4:2:1`, `genu 8 v8 1 2 3 4:2:1`, `genu 8 a8 3 4`. Hace falta numpy, scipy, numba y highspy. Después, desde la carpeta donde están los datos:
```bash
CAP=25000 PER=240 OPENBLAS_NUM_THREADS=1 python classes.py 7b 0.0250 900 salida.pkl
```
`RLO` y `RHI` limitan ρ; `REG=1` pide grafos regulares.
## Falsas alarmas (para no repetirlas)
- "0.0240 infactible con N=7" y "0.0255 infactible con N=5 coloreado": la búsqueda de precios no encontraba el mínimo.
- "f = 0.37 en 0.0232": los momentos gruesos de los tipos con simetría no sumaban las imágenes. Corregido y verificado a 1e-16.
- `gridcheck.py` "no encontró nada más bajo", pero tampoco reproducía los mínimos ya conocidos (P3: −0.007 contra −0.055). Un control así no confirma nada. `randcheck.py` avisa en qué tipos reproduce el mínimo.
- El objetivo "estancado" era falta de columnas, por podar el conjunto de puntos.
