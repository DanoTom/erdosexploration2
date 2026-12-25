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

## Mitades más finas: clases partidas por grado (24 y 25 dic 2026) [NUMÉRICO]
**Idea.** Si d_D(v) es el peso de los vecinos de v en la clase D, y todo grado es ≤ 0.4, cada vértice v de la clase C se reparte en una parte "cercana a D" con peso
d_D(v)/0.4 y otra "lejana". Una mitad constante en esas partes es legítima, y su costo solo usa caminos de hasta 4 vértices sin contar las raíces.
Sirve con 1, 2, 3 y 4 raíces. Si m_D < 0.4 se divide por m_D, que es más fuerte.

**Control.** En C5, Petersen y otros cuatro grafos los momentos coinciden (≤ 10⁻¹⁵), se cumplen todas las desigualdades y ninguna mitad fina baja de β.
Con una normalización ilegal aparecen mitades falsas, y el control las detecta (`check_fine.py`).

| Prueba | Resultado |
|---|---|
| N=6 **sin refinar** (los seis tipos) | 0.0245 factible (error 2·10⁻⁹); 0.0247 excluido (f = 4·10⁻⁴). En 0.0246 también da excluido, pero con un margen frágil (2·10⁻⁵) |
| N=6 **refinado** | 0.0243 factible (7·10⁻⁶); **0.0245 excluido**, f = 5.0·10⁻⁴, y 4.5·10⁻⁴ después de atacarlo con cuatro semillas (`recheck_fine.py`) |
| Pseudo-solución de N=7 en 0.0240, tipo por tipo | ningún refinamiento probado la rompe: las violaciones caen a 0 o seguían cayendo al cortar |
| Pseudo-solución de N=8 en 0.0228, tipo por tipo | **dos la rompen**: no-arista (se estabiliza en 4.6·10⁻³) y arista (3.4·10⁻⁴) |
| N=8 conjunto, 0.0228, los seis tipos refinados y grado ≥ 4·b0 (Lema K) | sin decidir: error 2·10⁻⁵ al cortar |
| N=8 conjunto, **0.02295**, ídem | sin decidir: error 7·10⁻⁵ y bajando al cortar; cota dual −4.8·10⁻⁴ |
| N=8 conjunto, 0.0235, solo tres tipos refinados, y Lema K | sin decidir: 1.1·10⁻⁴ al cortar (sin refinar, `8f`: 1.4·10⁻⁴) |

**Lectura.** Las mitades finas ayudan de verdad: en N=6 el umbral baja de entre 0.0245 y 0.0247 a entre 0.0243 y 0.0245, o sea **a lo sumo 0.0004**. En N=8 no alcanzan para excluir 0.0228 ni 0.02295,
así que **no hay evidencia de una constante menor que 0.023**. Tampoco está probado que el método no pueda: esas corridas no llegaron a la tolerancia de 10⁻⁵.
En 0.02295 el margen, si lo hubiera, sería de menos de 10⁻⁴, demasiado chico para un certificado exacto.

**Programas.** `pmom.cpp` (cuenta caminos rotulados), `fine.py` (tipos refinados), `finecore.py` (núcleo compilado: símplex dual que se reanuda al agregar cortes),
`check_fine.py` y `corecheck.py` (controles), `oracle_fine.py` (cuánto viola cada tipo a una pseudo-solución), `fine_run.py` (problema conjunto; `CENTER` retoma una corrida y `FMIN` exige un margen antes de declarar exclusión),
`recheck_fine.py` (ataca una exclusión con más búsqueda).
```bash
g++ -O3 -march=native -std=c++17 -o pmom pmom.cpp && mkdir -p a5 && ./genu 5 a5 1 2 3 && python check_fine.py 5 a5
```
```bash
MIND=1 SEED=500 WARM=2500 PER=100 python fine_run.py all 0.0228 7000 salida.pkl
```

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
- `finecore.py` tomaba la densidad (c,d) en lugar de la masa de d. Lo encontró la comparación con la versión sin compilar, antes de usarlo.
- La primera exclusión refinada de N=6 en 0.0245 daba f = 1.5·10⁻⁴; al buscar más cayó a 1.1·10⁻⁵. Se retomó con esos puntos hasta tener un margen que resiste el mismo ataque.
- 0.02295 con N=8 pareció frenarse en 2.5·10⁻⁴, como si el umbral estuviera ahí. Al buscar puntos también con el dual del problema sin término proximal, volvió a bajar.
- Al retomar una corrida, el programa cambiaba las aristas de los puntos guardados y perdía el avance. Corregido.
- El valor primal que imprimen los programas en la cola es una cota holgada (hasta el doble): un freno ahí no es un piso. Se mide con más precisión antes de creerlo.
- El objetivo "estancado" era falta de columnas, por podar el conjunto de puntos.
