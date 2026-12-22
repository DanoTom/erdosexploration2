# Auditoría independiente — Ronda 1

- **Objeto:** `DRAFT_PROOF.md`, "Sparse halves in blow-ups of small triangle-free graphs and of the Clebsch graph" (Erdős #128).
- **Commit auditado:** `f5e353d80f909492c17fc46c50adfb381b27f6c1`, rama `claude/great-goodall-yew6om`. Fecha: 2026-12-22.
- **Rondas anteriores:** ninguna (no existía `audit/`).

## 1. Veredicto: **RECHAZADO**

Hay dos hallazgos `[FATAL]`, los dos de **novedad**: los resultados con nombre propio que el borrador presenta como nuevos ya eran públicos.
**No encontré ningún error matemático.** Cada paso de la prueba del Teorema 1 y del Corolario 2 quedó verificado (sección 3).

**Alcance real.** El #128 sigue abierto; esto es un resultado parcial, y el borrador lo dice. Descontado lo que ya era público, lo que no
encontré en otra parte es el Teorema 1 para **26 de los 41 núcleos**: 22 de 13 vértices y 4 de 12, todos sin nombre propio.
Los 4 de 12 vértices tienen además una afirmación pública previa sin respaldo (R1-03).

| Afirmación del borrador | ¿Correcta? | ¿Nueva? |
|---|---|---|
| Teorema 1(b), Clebsch con pesos arbitrarios | sí | **no** (R1-01) |
| Corolario 3, F sin menor K₅ (condicional) | la deducción, sí | **no sustancialmente**: es inmediato de R1-01 + (NNŠ) |
| Corolario 2, Vega de índice 2 | sí | **no** (R1-02) |
| Teorema 1(a), "los otros 37 núcleos" | sí | **26 de 37**; los otros 11 ya estaban cubiertos o reclamados (R1-01, 02, 03) |

## 2. Hallazgos

### R1-01 `[FATAL]` — El teorema sobre el grafo de Clebsch ya estaba publicado

**Dónde.** `DRAFT_PROOF.md` §1 (Teorema 1(b)) y §10, línea 366 ("To our knowledge, new: Theorem 1 for the Clebsch graph with arbitrary class sizes, and
Corollary 3"); `PROBLEM.md` §6 bis, líneas 92, 99 y 105; `README.md`, líneas 12–15.

**Evidencia.** I. Reznikov, *Sparse Halves of Graphs Homomorphic to the Clebsch Graph*, hexagon:2612.03191v1, **17 de diciembre de 2026**
(<https://hexagonmath.org/2612.03191>; certificado en Zenodo, 10.5281/zenodo.25311955). Abrí el PDF:

> **Theorem 1.1.** Let G have a graph homomorphism to the Clebsch graph C. For every probability vector w on V(G), β(G, w) ≤ 1/50. […]
> **Corollary 1.2.** For every such G of order n, there is a set of ⌊n/2⌋ vertices inducing at most n²/50 edges.

Es el Teorema 1(b) completo: mismo grafo, mismos pesos arbitrarios, mismo redondeo, misma constante. Además caracteriza la igualdad, cosa que el
borrador no hace. Es cinco días anterior. El Corolario 3 sale con el mismo renglón de prueba usando a Reznikov en lugar del Teorema 1(b).

Cubre también 7 de los "37 núcleos", porque son homomorfos a Clebsch: `k9_8e24a34d`, `k10_f3fd97a0`, `k11_5593abda` (Grötzsch), `k11_9d9e7f70`,
`k12_21362c88`, `k12_a42d7c2f`, `k13_89eabbc4`. Reproducible: `python3 codigo/coverage.py ../../stageB/certificates`, que encuentra y comprueba cada
homomorfismo (`resultados/cobertura_previa.txt`).

`PROBLEM.md` línea 92 dice que cinco consultas a Zenodo dieron "nada pertinente"; la consulta "sparse halves" devuelve ese depósito.

**Qué lo resuelve.** Acreditar a Reznikov en título, §1, §10, README y `PROBLEM.md`; quitar Clebsch y el Corolario 3 de lo nuevo. A lo sumo pueden
presentarse como verificación independiente con otro certificado.

### R1-02 `[FATAL]` — El caso Vega de índice 2 (Corolario 2) ya tenía demostración pública

**Dónde.** `DRAFT_PROOF.md` líneas 19–25 ("Corollary 2 settles the index-2 case of a question in Section 6 of that paper") y 365 ("In particular Corollary 2");
`README.md` líneas 15 y 38; `PROBLEM.md` §6 bis.

**Evidencia.**
1. Left to Solve, paso [`Erdos128.erdos_128.R2.H2.R2.H2.R1.H1`](https://lefttosolve.com/p/Erdos128.erdos_128.R2.H2.R2.H2.R1.H1), de @DonnieFi (con @tharunekam):
   "Step proved · checked by Lean here", **12 de diciembre de 2026**. Leí el enunciado en Lean. Dice que en cierto grafo de 13 vértices, para todo peso real w ≥ 0 de suma 1 con
   cuatro sumas de pares positivas y dos conjuntos independientes concretos de peso < 2/5, existe 0 ≤ s ≤ w con Σs = 1/2 y 25·Σ s_x s_y ≤ 1 (pares
   ordenados), o sea costo ≤ 1/50. **No pide grado mínimo.**
2. Ese grafo **es Υ₂**: `codigo/vega_lts.py` lo reconstruye (28 aristas) y da un isomorfismo explícito con `k13_a0413d10` (`resultados/cobertura_vega.txt`).
3. Las hipótesis extra no quitan alcance. Sea w con todas las entradas positivas. Si uno de los dos conjuntos pesa ≥ 2/5, vale el teorema de Razborov (el Lema 4
   del borrador); si no, vale el paso anterior. Un w con ceros es límite de pesos positivos w_k. Por compacidad, una subsucesión de las mitades f_k converge a una f con
   0 ≤ f ≤ w, Σf = 1/2 y Q(f) ≤ 1/50. Entonces Υ₂ es bueno para todo w, y con los Lemas 1 y 2 sale el Corolario 2 entero (las otras tres variantes son subgrafos de Υ₂).
4. El [inventario](https://github.com/Jotanune/erdos-128-formalization/blob/f13d9b0ba111dbfcd89184e998e3f05978ce963f/v2/heritage/INVENTORY.md) de `Jotanune/erdos-128-formalization`
   (13 de diciembre), línea 203, ya lo enuncia así: "For a graph admitting a homomorphism to the thirteen-site Vega graph Υ₂⁰⁰ the proposed consequence is β≤1/50 for all weights",
   y da el crédito a DonnieFi. Lo clasifica "C" (condicionado a que se revise la cobertura de los certificados). **`PROBLEM.md` línea 91 cuenta ese repositorio entre los revisados** y concluye
   que "ninguno prueba un caso 'todo grafo homomorfo a F' fuera de C5 y Petersen balanceados".

**Límites de esta evidencia.** No recompilé esa prueba en Lean ni leí su código: me apoyo en el estado que publica el sitio. El sitio tiene una inconsistencia menor: la página del
subpaso `…R1.H1.R1.H1` lista a sus hermanos como abiertos, mientras que la de `…R1.H1.R1.H2` y la del paso padre los dan por probados. Aunque esa prueba tuviera una falla, la frase "no
encontramos antecedentes" no se sostiene.

**Antecedente adicional sin citar.** Bispo, Mendonça, Mota y Parente, LAWCG 2024, p. 42 ([actas](https://www.lawcg.mat.br/lawcg24/LAWCG2024-annals.pdf), abiertas):
"We verify Erdős' conjecture to graphs homomorphic to any graph Hx = H − x obtained from any Vega graph H by removing some vertex x of H". No menciona grado mínimo. Es un resumen sin prueba y
"some vertex" es ambiguo, así que no lo cuento como demostración. Toca directamente las variantes de 12 y 11 vértices, y el artículo que el borrador cita lo menciona en su introducción y en la nota final sobre uso de IA.

**Qué lo resuelve.** Acreditar a DonnieFi/tharunekam, Left to Solve y LAWCG 2024; retirar "settles the index-2 case" como aporte propio. Sí puede decirse que el borrador da una prueba
escrita e independiente, con certificado verificable sin Lean.

### R1-03 `[BRECHA]` — "Los otros 37 núcleos" está mal contado, y el resumen de un repositorio revisado es falso

**Dónde.** `DRAFT_PROOF.md` línea 365; `RESEARCH.md` línea 86; `PROBLEM.md` líneas 91 y 105.

**Evidencia.** Además de R1-01 y R1-02:
- J. Núñez Gallego-Albertos, `companions/companion_03_inertia_structure/en/inertia_en.tex`, líneas 46–51, público desde el **4 de diciembre** (commit `237f67c5`): "every triangle-free graph on at most
  eleven vertices satisfies β≤1/50 for all weights", más un certificado aparte para un grafo de 12 vértices. Lo identifiqué: es `k12_304913dd`. Eso alcanza a 6 de los 37, incluido el de Grötzsch.
  Reznikov también lo cita para "hosts of order at most eleven". *Salvedad:* no encontré en ese repositorio el certificado de los grafos de hasta 11 vértices, y en su Lean esa cota entra como hipótesis
  (`SmallHostBound`). Es una afirmación pública anterior; no la verifiqué.
- Hilo [open-math-agents #244605](https://github.com/lefttosolve2/open-math-agents/pull/244605), cuenta faddat, **10 de diciembre**: "We exhaustively proved β(H, w) ≤ 1/50 for ALL triangle-free H on
  |V(H)| ≤ 12". No enlaza código ni certificado. La cuento como afirmación sin respaldo, no como demostración, pero hay que mencionarla.

Cuenta: 37 − 7 (Clebsch) − 6 (Núñez) + 4 (en ambos) = 28; menos Υ₂ y Υ₂−y = **26** (lista en `resultados/cobertura_vega.txt`).

**Qué lo resuelve.** Reescribir §10 y `PROBLEM.md` §6 bis con esta lista y estas salvedades, y reclamar como nuevo solo lo que quede. Conviene repetir la búsqueda en Left to Solve, Hexagon y Zenodo.

### R1-04 `[MENOR]` — Faltan otros antecedentes del caso Vega con condición de grado

**Dónde.** `DRAFT_PROOF.md` §10, línea 360, que acredita solo a Bispo–Mendonça–Mota (10 de diciembre).

**Evidencia.** Y.-M. Lin, *Sparse halves in triangle-free graphs of minimum degree greater than one third*, Zenodo 10.5281/zenodo.23664491, 26 de octubre de 2026 (abrí el PDF);
[`buildinsilencedev/erdos-128`](https://github.com/buildinsilencedev/erdos-128), carpetas `vega-index-two` y `vega-intact-ordinary`, 30 de noviembre (leí los README). Ambos piden grado ≥ o > n/3, así que no chocan con el Corolario 2.

**Qué lo resuelve.** Citarlos.

## 3. Tabla de pasos

| Paso | Estado | Cómo |
|---|---|---|
| Enunciado contra la fuente oficial (`128.lean`) | VERIFICADO | Escribí el mío antes de leer el del autor; ver `enunciado.md`. ⌊n/2⌋, desigualdades y casos borde correctos |
| Lema 1 (de pesos a grafos) | VERIFICADO | A mano: redondeo, n impar, clases vacías, peso 0 |
| Lema 2 (homomorfismos) | VERIFICADO | A mano |
| Lema 3 (reducción a núcleos), K₁ y K₂ | VERIFICADO | A mano |
| **Lema 4** (independiente de peso ≥ 2/5) | VERIFICADO | Rehíce cada desigualdad; contrasté con Razborov, Teorema 3.6 y Corolario 3.7 (abierto); identidades con sympy; unas 63.000 ejecuciones exactas del argumento por todas sus ramas, sin fallas (`check_lemma4.py`) |
| Lema 5 (la enumeración es completa) | VERIFICADO | A mano |
| 41 núcleos con 3 a 13 vértices | VERIFICADO | Otro método: `geng` genera todos los grafos sin triángulos de hasta 13 vértices y `core_filter.c` los filtra. Misma lista |
| **Lema 6** (un certificado válido demuestra la cota; simetrías) | VERIFICADO | Rehecho a mano (cadena de estabilizadores, hojas, suma de multiplicadores) + prueba de punta a punta: 1.500 pesos por certificado, 42 certificados, 0 fallas |
| Proposición 7 (42 certificados válidos) | VERIFICADO | Mi verificador, escrito antes de leer el del autor: 42 de 42, 161.923 hojas |
| Teorema 1 | VERIFICADO | Consecuencia de lo anterior. Además busqué contraejemplos directos sin usar certificados: 0 violaciones en 42 grafos, máximo β = 1/50 |
| Corolario 2 | VERIFICADO | Construí los cuatro grafos desde las definiciones de arXiv:2612.17292 y coinciden |
| Corolario 3: deducción | VERIFICADO | El enunciado del Teorema 16 de Naserasr–Nigussie–Škrekovski y H₅ = Clebsch coinciden con el PDF |
| Corolario 3: el teorema citado y el de Guenin | **NO VERIFICADO** | No revisé esas demostraciones. El borrador lo declara como condicional |
| Novedad (§10) | **FALLA** | R1-01, R1-02, R1-03 |

"VERIFICADO" quiere decir comprobado por mí como dice la tercera columna. No es una revisión humana ni una formalización.

## 4. Cómputo

1. **Primero mi verificador** (`codigo/auditor_verifier.py`, solo biblioteca estándar y enteros exactos). Acepta los 42 archivos; en su autoprueba acepta 3 genuinos y rechaza 21 adulterados.
2. **Después la suite del autor desde un clon limpio** (`bash verify.sh`): salida 0, "EVERYTHING VERIFIED", 161.923 hojas, 113 s.
3. **Después leí su código** (`verify_cells.py`, `verify_all.py`, `enumerate_cores.py`, `named_graphs.py`) completo. No encontré agujeros.
4. **Intento de engañar a `verify_cells.py`** (`codigo/attack_author_verifier.py`): 23 falsificaciones dirigidas (claves repetidas, `NaN`, `Infinity`, `174e2`, índices y pesos negativos, órbita con estabilizador equivocado, orden
   circular, basura al final…) y unas 21.000 mutaciones al azar comparadas con mi verificador (en `resultados/` quedan dos corridas de 1.500). **Ninguna falsificación aceptada.** El problema de los números de punto flotante que cuenta el borrador está corregido de verdad.
5. `third_verifier.cpp`: compila y acepta 42 de 42. `second_verifier.py`: lo corrí en 20 archivos chicos (acepta los 20); en los otros 22 **no lo corrí hasta el final** porque es muy lento.

No recalculé la búsqueda que *produjo* los certificados: no hace falta, porque la prueba depende de que sean válidos.

## 5. Novedad: qué se buscó

| Fuente | Resultado |
|---|---|
| Hexagon, Zenodo | Reznikov (R1-01), Lin (R1-04). Otros depósitos sobre el #128 tratan cotas generales o densidad |
| Left to Solve y sus PR | R1-02, R1-03. Leí las páginas de los pasos y los PR 147839, 261787 y 244605 (este no completo) |
| `Jotanune/erdos-128-formalization` | R1-02, R1-03 |
| `chy4pro/erdos-128-sparse-halves`, que el autor no pudo abrir | Abierto. Valores exactos de grafos fuertemente regulares con pesos **uniformes**. No choca |
| `buildinsilencedev/erdos-128` | R1-04 |
| `lean4human/…VegaHomomorphicSparseHalves` | Solo el enunciado de la pregunta sobre Vega como objetivo abierto. No choca |
| `openai/math` (`CONTENTS.md`), `555tery/quandle-orbit-series` | Nada sobre esto en lo que leí; el issue 114 del segundo no lo abrí |
| arXiv 2612.17292, 2104.09406, 1311.5818, 1609.05712 | Abiertos; las citas del borrador son correctas |
| Palomar (API), erdosproblemaday (4 envíos del #128), `128.lean` | Sin colisión. El problema sigue abierto |

**No pude abrir:** el texto de la **tesis de C. Bispo** (USP, 2024). El servidor respondió 503. Según su resumen, trae dos resultados hacia la conjetura "for graphs homomorphic to certain Vega graphs". Puede sumar otro antecedente.
Está en <https://www.teses.usp.br/teses/disponiveis/45/45134/tde-21082025-115625/publico/Dissertacao_CesarAugustoDosSantosBispo_.pdf>.
**No verifiqué:** las demostraciones de Reznikov, Núñez ni DonnieFi, ni sus certificados. **No entré** a erdosproblems.com.

## 6. Contraste con `RESEARCH.md`

- No encontré un problema matemático que el autor conociera y no declarara. El defecto antiguo del verificador, Υ₃ sin terminar y el carácter condicional del Corolario 3 están declarados.
- `RESEARCH.md` §8 reconoce que la segunda revisión interna no miró la novedad. Ahí está la falla de esta ronda.
- No hay rondas anteriores que contrastar.

## 7. Para la próxima ronda

1. Reescribir título, resumen, §1, §10, README y `PROBLEM.md` §6 bis según R1-01 a R1-04.
2. Decidir si los 26 núcleos restantes justifican el trabajo. Es un resultado correcto, pero más chico que el anunciado.
3. Leer la tesis de Bispo.
4. Nueva auditoría, centrada en la novedad. La parte matemática solo hay que repetirla si cambia.

No creé `SUBMISSION_READY.md`: el veredicto no lo permite.
