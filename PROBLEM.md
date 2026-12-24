# PROBLEM.md — Problema de Erdős #128 (mitades ralas en grafos sin triángulos)

Fecha de esta ficha: 2026-12-22. Etapa A (selección) terminada. Etapa B terminada con resultado PARCIAL. **La auditoría, ronda 1, encontró antecedentes que mi búsqueda no vio**: las filas equivocadas de §6 bis están marcadas y corregidas, y §6 ter tiene lo que faltaba.

## 1. Identificación y enlaces

- Número: **#128**. Premio: **US$250** (Erdős). Estado en la base comunitaria: `falsifiable`, `formal_status: unformalized`.
- Página oficial: https://www.erdosproblems.com/128 (**no la abrí**: el sitio excluye a los agentes de IA; ver §9).
- Ficha del rastreador: https://erdosproblemaday.com/problem/128
- Base de datos: `teorth/erdosproblems`, `data/problems.yaml`, commit `427829fb9ad195ea7f6bbb583f2010bf7f3d7023` (21 dic 2026). SHA-256 del archivo bajado: `cec86c5bb63984a2ad22b5a50a82addcd9b22ad64f0a0af13f70810d137d1a74`. Entrada: `forum: posts 6, proof_claims 1`.
- Enunciado Lean: `google-deepmind/formal-conjectures`, archivo `FormalConjectures/ErdosProblems/128.lean`, commit `e67fd72ee1f47cc0f1056536be90f642ba124d55` (22 dic 2026).

## 2. Enunciado literal

Docstring de Formal Conjectures, que coincide con la ficha del rastreador:

> Let G be a graph with n vertices such that every induced subgraph on ≥ n/2 vertices has more than n²/50 edges. Must G contain a triangle?

Con todos los cuantificadores: para todo n ≥ 0 y todo grafo simple finito G con n vértices, si para todo conjunto S ⊆ V(G) con |S| ≥ n/2 vale e(G[S]) > n²/50, entonces G contiene un triángulo.

Forma contrapositiva, que es la que usa la literatura: **todo grafo sin triángulos con n vértices tiene ⌊n/2⌋ vértices que inducen a lo sumo n²/50 aristas** (una "mitad rala").

## 3. Enunciado Lean exacto (commit `e67fd72`)

```lean
theorem erdos_128 :
    ∀ (V : Type) [Fintype V] (G : SimpleGraph V),
      (∀ V' : Set V, 2 * V'.ncard + 1 ≥ Fintype.card V →
        50 * (G.induce V').edgeSet.ncard > Fintype.card V ^ 2) → ¬ G.CliqueFree 3 := by
  sorry
```

Variante resuelta en el mismo archivo: `erdos_128.variants.constant_39`, la misma afirmación con 39 en lugar de 50 (prueba formal en Palomar, `PALOMAR-2026-12-04-000057`).

## 4. Diferencias entre el texto y Lean, y lecturas peligrosas

1. **Qué significa "≥ n/2".** Lean pide `2|V'| + 1 ≥ n`, o sea |V'| ≥ ⌊n/2⌋. Con n par coincide con el texto. Con n impar, Lean cuantifica también sobre los conjuntos de tamaño ⌊n/2⌋, que son más que los que pide el texto literal (|V'| ≥ ⌈n/2⌉). Por eso la hipótesis de Lean es más fuerte, y el teorema de Lean es más débil que esa lectura literal. La versión de Lean es exactamente la contrapositiva estándar con ⌊n/2⌋. Como borrar vértices no agrega aristas, basta mirar los conjuntos de tamaño exactamente ⌊n/2⌋.
2. **La lectura con ⌈n/2⌉ es falsa de manera trivial.** En C5 (n = 5), cualquier conjunto de 3 vértices tiene al menos 1 arista, y 1 > 25/50. Esa lectura convertiría a C5 en contraejemplo. Trabajamos siempre con ⌊n/2⌋, como Lean.
3. **Desigualdad estricta.** Si en la hipótesis pusiéramos "≥ n²/50" en lugar de "> n²/50", la contrapositiva pediría una mitad con *menos* de n²/50 aristas. Eso es falso para el blow-up balanceado de C5, cuya mejor mitad tiene exactamente n²/50. Lean usa la versión estricta, que es la correcta.
4. **Versiones asintóticas.** "≤ (1/50 + o(1))n²" es más débil que lo que pide Lean, que es exacto para todo n. No cambiaremos el enunciado sin avisar.
5. **Casos triviales.** Con n = 0 la hipótesis es falsa (V' = ∅) y el enunciado es vacío. Para n ≤ 13 lo verificamos por fuerza bruta en el piloto (§10).

## 5. Estado del arte (fuentes que abrí)

| Resultado | Fuente | Cómo lo verifiqué |
|---|---|---|
| Mitad con ≤ n²/30 aristas | Erdős–Faudree–Rousseau–Schelp 1994 | citado en arXiv:2612.17292, §1 (no abrí el original) |
| ≤ n²/36 | Krivelevich 1995 | citado en 2612.17292 y en 1311.5818 |
| Vale si e(G) ≤ n²/12 o e(G) ≥ n²/5 | Keevash–Sudakov 2006 | citado en 2612.17292 §1 (no abrí el original) |
| Vale si δ ≥ 5n/14, o si e ≥ (1/5 − γ)n², o si G está cerca del Petersen | Norin–Yepremyan, arXiv:1311.5818 | abrí el PDF (resumen e introducción) |
| ≤ (27/1024)n² en general; vale para cintura ≥ 5, para α ≥ 2n/5 y para fuertemente regulares | Razborov, arXiv:2104.09406 (Sbornik 2022) | abrí el PDF (resumen) |
| Vale para todo grafo homomorfo a un grafo de Andrásfai (incluye δ > 10n/29) | Bedenknecht–Mota–Reiher–Schacht 2019 | citado en 2612.17292 §1 |
| **Vale si δ > n/3** (blow-ups de grafos de Vega) | Bispo–Mendonça–Mota, arXiv:2612.17292, **10 dic 2026** | abrí el PDF: §1, §2 (definiciones) y §6 |
| ≤ (31/1250)n² = 0.0248n², certificado exacto y Lean | Eriksson, repo `lluiseriksson/erdos128-matching-intersection`, 4 dic 2026 | leí el README; el rastreador re-corrió su verificador (Balsa, 21 dic) |
| ≤ (23/1000)n², en Lean | Núñez Gallego-Albertos, repo `Jotanune/erdos-128-formalization`, 13 dic 2026 | leí el README y `v2/documents/third/en/third_en.tex` |
| Verificación exhaustiva: todo grafo sin triángulos con 26 vértices tiene 13 vértices con ≤ 13 aristas | Tušar, rastreador, PARTIAL 1–2 dic 2026 | leí el veredicto; no lo re-corrí |
| Cotas 1/39 y 261/10000 | Palomar `PALOMAR-2026-12-04-000057` y `-2026-11-26-000048` | listado de la API de Palomar |

Ejemplos extremales conjeturados: los blow-ups balanceados de C5 y del grafo de Petersen. Ambos dan exactamente 1/50; lo reproduje en el piloto (§10).

**Pregunta abierta concreta que tomamos como objetivo parcial.** Bispo–Mendonça–Mota cierran su paper (§6) así: *"does every graph homomorphic to a Vega graph contain a sparse half?"* (¿todo grafo homomorfo a un grafo de Vega tiene una mitad rala?). Su teorema necesita δ > n/3. El repositorio de la cota 23/1000 dice el 13 de diciembre, en `third_en.tex`, líneas 124–126, que **no** resuelve esa pregunta.

## 6. Tabla de colisiones (búsqueda del 2026-12-22)

| # | Fuente | Búsqueda | Resultado |
|---|---|---|---|
| 1 | FC `128.lean` @ `e67fd72` | lectura completa | principal `research open`; variante `constant_39` resuelta; ninguna "claimed proof" del principal |
| 2 | `openai/math` `CONTENTS.md` @ `25d68c0` (19 dic) | grep: `sparse half`, `halves`, `n^2/50`, `n²/50`, `triangle-free` | 0 coincidencias pertinentes |
| 3a | erdosproblemaday `/problem/128` | lectura | 4 envíos: Tušar (PARTIAL, n=26), Italiano (PARTIAL 21 dic, clases especiales y circulantes), Balsa (PARTIAL 21 dic, auditoría de Eriksson), Balsa (EXPOSITION 22 dic) |
| 3b | erdosproblemaday `/report/128` | GET | HTTP 404: el sitio no tiene informe propio |
| 3c | erdosproblemaday `/submissions` | revisada a través de los enlaces de la ficha | sin otras entradas del #128 |
| 4a | arXiv API | `all:"sparse halves"`, `abs:"sparse half"` | 2612.17292 (10 dic 2026), 2104.09406, 1311.5818, y 2007.14623 y 2108.07297 (variante K4) |
| 4b | Web | "sparse halves triangle-free n^2/50 2026"; "blow-up homomorphic Vega sparse half" | repos de Eriksson (251/10000 y 31/1250) y de Jotanune (23/1000). **Ninguna fuente resuelve la pregunta de Vega** |
| 4c | GitHub `555tery/quandle-orbit-series` issue #114 ("finite-dimensional reduction") | GET | **HTTP 403: NO REVISADA** |
| 5a | Palomar API | `q=Erdos 128`, `q=triangle free 50` | las 2 entradas de la tabla de §5 |
| 5b | Rastreador LLM-hunter (`data/erdos_data.js`) | id 128 | 3 intentos, todos `unresolved` (17 ene y 23 sep 2026) |
| 6 | Foro de erdosproblems.com | capturas que mandó el usuario (22 dic) | un solo reclamo: Amir Sarid, 7 ago 2026, cota 131/5000 = 0.0262 condicionada a un teorema de Balogh–Clemen–Lidický. Es una mejora de cota, no una solución. El usuario no encontró "Vega" ni "homomorphic"; sí "blow-up" |

"No encontré nada" no significa "no existe". En particular no pude ver el issue de `555tery`.

## 6 bis. Segunda búsqueda de colisiones, para el resultado exacto (2026-12-22, tarde)

**Esta búsqueda fue insuficiente.** Las filas marcadas CORREGIDO decían lo contrario antes de la auditoría.

Resultado buscado: *todo grafo homomorfo a un grafo sin triángulos con a lo sumo 13 vértices tiene una mitad rala*, y sus casos (Vega de índice 2, blow-ups arbitrarios de Petersen y de Grötzsch).

| Fuente | Qué miré | Resultado |
|---|---|---|
| FC `128.lean`, `openai/math` `CONTENTS.md`, base `teorth` | descarga de hoy | sin cambios; nada sobre este enunciado |
| erdosproblemaday, los 4 envíos del #128 | lectura completa de las 4 fichas | **Italiano (21 dic, PARTIAL)** prueba el caso ponderado α ≥ 2/5 y de ahí **todo blow-up del grafo de Petersen** (su número cromático fraccionario es 5/2). También un caso cercano a C5, cubelike y circulantes. No trata grafos de Vega, Grötzsch ni listas de grafos chicos. Tušar: n = 26 fijo |
| arXiv | "sparse halves", "sparse half", "Vega graph(s)" | 2612.17292 sigue siendo el único que trata Vega, y lo deja como pregunta |
| Norin–Yepremyan 1311.5818 | texto completo, búsqueda de homomorfismos y pesos | usan pesos y homomorfismos a grafos de Andrásfai con grado mínimo ≥ 5/14; no hay lista de grafos chicos |
| GitHub, 10 repositorios sobre el #128 | README completo de `cxh1145147` (22 dic, 1/42), `matthewvandiest89-web` (22 dic, densidad ≤ 0.1956), `patators-commits`, `cormundus`, `AltSlate-Labs`, `Jotanune`, `Komeiji-Shiki`, `lluiseriksson` (2), `aimir` | **CORREGIDO.** `Jotanune` sí enuncia casos "todo grafo homomorfo a F": en su inventario (línea 203) y en sus artículos, no en el README, que fue lo único que leí. Cubre todos los grafos de hasta 11 vértices y registra Vega de índice 2 como probado. `cormundus` tiene una exploración **numérica** (no prueba) de pesos en los 88 grafos conexos sin triángulos de hasta 7 vértices |
| Zenodo | 5 consultas, sin comillas (54.606 resultados; miré 25) | **CORREGIDO.** Con comillas aparecen el depósito de Reznikov sobre Clebsch (25311955), el artículo de Lin (23664492) y el de van Diest (25523606) |
| Palomar | su buscador no respondió (404) en esta ronda | **no revisado** hoy; en la Etapa A solo tenía cotas |

**Tercera ronda, por el agregado de Clebsch y del corolario sobre grafos sin menor K₅** (misma fecha):

| Fuente | Qué miré | Resultado |
|---|---|---|
| Búsqueda web | "sparse half" con Clebsch, homomorfismos y blow-ups; con grafos planos | Clebsch aparece solo con pesos **uniformes** (valor 1/64 en `cormundus` y `lluiseriksson`; Razborov prueba la conjetura para los fuertemente regulares, sin pesos). **CORREGIDO:** con pesos arbitrarios lo probó Reznikov el 17 de diciembre. Sobre blow-ups de grafos planos no encontré nada, pero sale en un renglón de su teorema |
| Descargas anteriores (12 repositorios y fichas) | búsqueda de "Clebsch" | en esas descargas, solo pesos uniformes o algunos pesos sueltos |
| GitHub `chy4pro/erdos-128-sparse-halves` | apareció recién en esta búsqueda | **NO REVISADO**: el entorno no me permitió abrirlo |
| Tesis de C. Bispo (USP, 2024), "Metades esparsas em grafos livres de triângulos" | búsqueda web | **NO REVISADA**: no la encontré. Sus autores dejan abierta la pregunta de Vega en el artículo de diciembre de 2026, que es posterior |
| Guenin, "Packing T-joins and edge colouring in planar graphs" | página del autor | **NO REVISADO**: no se pudo descargar. Por eso el Corolario 3 va como [CONDICIONAL] |

## 6 ter. Lo que faltaba (después de la auditoría, 2026-12-22)

| Fuente | Qué prueba | Efecto |
|---|---|---|
| I. Reznikov, <https://hexagonmath.org/2612.03191>, 17 dic 2026 | β ≤ 1/50 en el grafo de Clebsch con pesos arbitrarios, con caracterización de la igualdad | nuestro Teorema 1(b) y el Corolario 3 no son nuevos |
| Left to Solve, paso `Erdos128.erdos_128.R2.H2.R2.H2.R1.H1`, 12 dic 2026 | Vega de índice 2 con pesos arbitrarios, en Lean | nuestro Corolario 2 no es nuevo |
| Y.-M. Lin, Zenodo 23664492, 26 oct 2026 | la conjetura con grado mínimo > n/3 | anterior a Bispo–Mendonça–Mota |
| M. van Diest, Zenodo 25523606, 22 dic 2026 | la conjetura si α ≥ (2/5 − ε)n, con un ε > 0 no explícito | no cubre nuestros casos |
| Left to Solve, paso `Erdos128.erdos_128.R2.H2.R2.H2.R1.H2` | Vega de índice i ≥ 3: **sigue abierto** al 22 de diciembre | es el objetivo actual |

**Consecuencias para lo que reclamamos.** De los 41 núcleos de hasta 13 vértices quedan **26** sin antecedente encontrado (`stageB/prior_coverage.py`). El resto, incluidos Vega de índice 2 y Clebsch, ya se conocía.

## 6 quater. Tercera búsqueda, para el Teorema A (Vega de todo índice, 2026-12-22, noche)

Resultado buscado: *todo grafo homomorfo a un grafo de Vega, de cualquier índice y sin condición de grado, tiene una mitad rala*. "No encontré nada" no es lo mismo que "no existe".

| Fuente | Cómo se buscó | Qué hay |
|---|---|---|
| Left to Solve, paso `Erdos128.erdos_128.R2.H2.R2.H2.R1.H2` (todo índice i ≥ 3) | página del paso | figura como "open step"; el último intento, de hace 8 días, lo devolvió por demasiado difícil. Vuelto a mirar el 22 de diciembre cerca de las 23:05 UTC y el 23 cerca de las 02:28 UTC: sigue sin solución verificada ("No verified solution yet") |
| Left to Solve, paso `Erdos128.erdos_128.R2.H2`, que figura como probado (28 nov 2026) | página del paso, leída por un subagente el 23 de diciembre | **no** cubre el Teorema A: tiene como hipótesis grado mínimo mayor que n/3 (y otras condiciones). Su variante sin condición de grado para todo índice (`R2.H2.R2.H2`) figura abierta |
| Web, búsqueda extendida, 2 consultas el 23 de diciembre | "Vega graph" + "sparse half" + todo índice; #128 resuelto | ninguna prueba para todo índice sin condición de grado |
| GitHub `555tery/quandle-orbit-series`, issue 114 | solo el título, en el buscador: "sparse halves, multiplicativity, adaptive flag certificates and finite-dimensional reduction" | **NO REVISADO**: está fuera del acceso de esta sesión; el título no menciona Vega |
| GitHub `lluiseriksson/erdos-128-sparse-halves`, `cormundus/erdos-128-census`, `BeaconLight-Research/erdos-170-19-610-certified-proofs`, `Eno654/erdos-128-sparse-halves-lean4` | solo la descripción del buscador | **NO REVISADOS**; las descripciones hablan de cotas generales y de grafos concretos, no de Vega |
| arXiv | "sparse halves" (5), "sparse half" (3), "Vega graphs" (3) | solo Bispo–Mendonça–Mota, que lo deja como pregunta abierta |
| Zenodo | "sparse halves" (11), "sparse half" (3), "Vega graph(s)" (3) | Lin y otros con grado mínimo; van Diest (25429636) clasifica los grafos con grado mínimo ≥ n/3, no trata mitades ralas; van Diest (25523606) trata densidad ≤ 0,1956 o ≥ 0,391 y α ≥ (2/5 − ε)n |
| Hexagon | "sparse halves", "Vega" | solo Clebsch |
| Web, búsqueda extendida (3 consultas) | enunciado, lema circular, tesis en portugués | nada para todo índice sin condición de grado; nada con la forma del lema circular |
| GitHub `buildinsilencedev/erdos-128` | leído por el auditor (ronda 2, R2-02); esta sesión no pudo abrirlo | carpeta `vega-intact-ordinary`, 29–30 nov 2026: prueba escrita con verificador exacto para el grafo completo Υ_i, todo i ≥ 2, **con grado ponderado ≥ n/3 en todas las filas**. Es anterior a Bispo–Mendonça–Mota. Pide grado, así que no cubre el Teorema A. El auditor no verificó esa prueba |
| GitHub `lean4human/L4H-20261212-210252-2F70-VegaHomomorphicSparseHalves` | leído por el auditor (ronda 2, R2-02); esta sesión no pudo abrirlo | enuncia la pregunta de BMM §6. En su README no hay prueba |
| Bispo, Mendonça, Mota y Parente, [LAWCG 2024, p. 42](https://www.lawcg.mat.br/lawcg24/LAWCG2024-annals.pdf) | leído el 23 de diciembre (R2-01) | **el antecedente más cercano**: anuncio sin prueba y **sin condición de grado** para los grafos homomorfos a "any graph H_x = H − x obtained from any Vega graph H by removing some vertex x of H". Si x es cualquier vértice, implica todo el Teorema A, porque Υ_i está dentro de Υ_{i+1} − r_i. Si x es el vértice llamado x, cubre Υ_i − y y Υ_i − {y, r_0}, porque Υ_i − x y Υ_i − y son isomorfos; no enuncia Υ_i ni Υ_i − r_0. Creo que vale la segunda lectura, porque tres de sus cuatro autores preguntan el caso general en diciembre de 2026. Es una inferencia |
| C. Bispo, charla en el Coloquinho del IME-USP, 4 nov 2025, [diapositivas](https://drive.google.com/uc?id=17MvsHTWmZ91tSuk_6UZ4wqpYeUrgizfg&export=download) 52 y 56 | leídas el 23 de diciembre (R2-03) | teorema de Bispo, Mendonça y Mota para todo índice d ≥ 2 **si α(H) ≤ (k−1)n/(3k−4)**, con k = 9d − (6 + µ + ν). No pide grado. Son diapositivas, sin prueba completa. Como próximos pasos pone α más grande y δ ≤ n/3. No cubre el Teorema A |
| Nota final de Bispo–Mendonça–Mota, arXiv:2612.17292 | leída el 23 de diciembre (R2-01) | la tesis de Bispo (cap. 3) desarrolló una reducción por transferencia de clases al caso de Andrásfai y un enfoque de índice grande; LAWCG anunció un enfoque de quitar vértices. Dicen que esas ideas evolucionaron hacia su prueba, que tiene condición de grado |
| Tesis de C. Bispo (USP, 2024) | ni esta sesión ni el auditor pudieron abrirla | **NO REVISADA** (nuevo intento el 24 de diciembre: el servidor respondió 503). De segunda mano, según [J. Rusakiewicz](https://erdosproblemaday.com/submission/chhe6p): la Proposición 3.1.3 trata los grafos de Vega sin los dos centros, y el Teorema 3.1.6 se enuncia para índice ≥ 29, con una prueba que, según su lectura, solo cubre α cercano a n/3. No conozco las hipótesis exactas. Si vale para los grafos completos Υ_i y no tiene otras, su enunciado implica el Teorema A, porque Υ_i está dentro de Υ_{i+1} |
| J. Rusakiewicz, repositorio `jrusakie/erdos-128`, commit `c36bdea` | leída la [ficha pública](https://erdosproblemaday.com/submission/chhe6p) el 24 de diciembre; el repositorio, no | **mismo enunciado que el Teorema A, probado en Lean**. Es posterior: según la reseña, unas 21 horas después de que este repositorio tuviera el certificado completo. Usa otro certificado (20 incógnitas, 14.015 hojas) |

## 7. Comparación con los otros candidatos (A2)

Para todos los criterios uso la base del 21 de diciembre y los envíos del rastreador al 22 de diciembre. La tabla completa de los 533 problemas está en `selection/activity_snapshot_2026-12-22.tsv`.

| Candidato | ¿Qué lo cierra? | ¿Hasta dónde llegaron otros? | Parcial posible | Veredicto |
|---|---|---|---|---|
| **#128** (US$250, falsifiable) | El cómputo lo cierra solo si es falso (contraejemplo). Los indicios dicen que es verdadero: C5 y Petersen son ajustados, y las cotas generales bajan 0.0264 → 0.0248 → 0.023. Cerrarlo exige una prueba | exhaustivo n ≤ 26 (Tušar); general 0.023 (Jotanune); δ > n/3 (BMM). Nuestra fuerza bruta: n=13 en 32 s; n=14 ≈ 25 min; n=15 ≈ 20 h | pregunta de Vega (BMM §6); blow-ups de todos los grafos chicos; mejor constante | **ELEGIDO** |
| #552 (US$100) | parte (i) "determinar R(C4,K1,n)" es de clasificación; parte (ii) pide entender grafos libres de C4 casi extremales para órdenes que no son potencia de primo | valores exactos sueltos: n=39 (agosto), 46 (21 dic), 51; familias espectrales (Kawane, Alcántara) | valores exactos nuevos por SAT con certificado DRAT | **SUPLENTE** |
| #711 (₹1000) | probar max_m f(n,m) ≤ n^{1+o(1)} | n^{4/3+o(1)} (Chen–Korsky); envíos del 21 dic; un "manuscrito del 8 dic" lo mejora (no lo ubiqué) | mejorar el exponente 4/3: muy difícil | descartado (carrera) |
| #710 (₹2000) | asintótica de f(n) | **RESUELTO**: f(n) ~ (√2/e)·n·√log n, prueba completa en Lean (`Ghuffy1/erdos710-lean`, commit de prueba `7844854…`, nov 2026), anunciado por D. Turturean el 23 sep 2026 | — | **colisión** |
| #114 (US$250) | conjetura de la lemniscata en todo grado | **RESUELTO**: arXiv:2611.12830 (Teng Zhang, nov 2026) | — | **colisión** |
| #19 (US$500, decidable) | los casos finitos que deja Kang–Kelly–Kühn–Methuku–Osthus | Kapre reclama n=13; hay parciales para 15 puntos | n=14 pide enumerar estructuras en cantidad inabordable | descartado |
| #470 (US$10) | infinitud de números raros primitivos, o existencia de un raro impar | no hay raro impar debajo de 10^21 (Fang); la infinitud está probada solo bajo hipótesis sobre primos (Melfi) | extender la búsqueda de raros impares (cada década cuesta ×10) | descartado (pide información sobre primos) |
| #647 (£25, verifiable) | el cómputo lo cierra solo si existe un n > 24 | búsqueda sin éxito hasta 2·10^23 (varios autores) | — | descartado (la heurística sugiere que no existe: lado equivocado) |

También descarté, con evidencia: #7 (el lcm de una cobertura impar supera 10000, verificado en kernel; inabordable), #64 (43 envíos), #551 (resuelto por OpenAI, oct 2026), y los famosos sin reducción visible (20, 28, 30, 39–41, 52, 66, 77, 78, 86, 89, 120, 142, 159, 161, 165, 500, 564, 687, 712, 713, 1029, 1052, 1135, 1191).

## 8. Metas definidas de antemano

- **Cierre completo:** probar la conjetura (todo grafo sin triángulos tiene una mitad rala) o dar un contraejemplo verificado con aritmética exacta. Probabilidad honesta: alrededor de 1%.
- **Parcial publicable (meta real):** responder, al menos en parte, la pregunta de BMM §6:
  - P-a: *todo grafo homomorfo al grafo de Vega Υ₂, y por lo tanto a cualquier grafo de Vega de índice 2, tiene una mitad rala*. Prueba con certificado exacto.
  - P-b (ambiciosa): lo mismo para todo índice i, es decir, la pregunta de BMM completa.
  - P-c (alternativa): *todo blow-up de todo grafo sin triángulos con a lo sumo k vértices tiene una mitad rala*, para el mayor k que logremos.

  Todas estas son más débiles que la conjetura. Si salen, las llamaremos parciales.
- **Muro (qué aprenderíamos):** el mapa de los máximos de β sobre blow-ups de grafos de Vega (¿los únicos casos ajustados son los de C5?), dónde falla la certificación y por qué, y los datos numéricos para quien siga.

## 9. Qué tenés que mirar vos en erdosproblems.com/128

1. El foro: la base registra **1 reclamo de prueba** (`proof_claims: 1`) en 6 mensajes. ¿Quién reclama qué? ¿Una prueba completa o una cota?
2. Si la página o los comentarios mencionan grafos de Vega, "homomorphic", "blow-up", o a Bispo–Mendonça–Mota.
3. Si la página marca el problema como resuelto, o lista a alguien trabajando en él.
4. De paso, en erdosproblems.com/710: confirmá que figura el anuncio de Turturean sobre f(n) ~ (√2/e) n √log n. Lo anotamos como colisión.

## 10. Piloto (A4): reproducción de resultados conocidos

`bash pilot/run_pilot.sh` corre en unos 27 segundos (más 32 s con `--with-n13`). Salidas en `pilot/results/`.

- **[CERTIFICADO]** Para todo n ≤ 13, todo grafo sin triángulos con n vértices tiene ⌊n/2⌋ vértices con ≤ n²/50 aristas. Método: enumeración completa con `geng -t` (nauty 2.8.9) y todos los subconjuntos. Los conteos coinciden con OEIS A006785, incluido n=13: 20.797.002. Resultado conocido (Tušar llegó a n=26); sirvió para probar el código. Un verificador independiente en Python (otro decodificador y otra enumeración) reproduce los máximos para n ≤ 10. Ambos rechazan K10 y aceptan el blow-up de C5.
- **[DEMOSTRADO + CERTIFICADO]** Valores exactos con β ponderado: C5 uniforme = 1/50, Petersen uniforme = 1/50 y Clebsch uniforme = 1/64. Coinciden con la literatura. La fórmula de reducción ("pipage") coincide con fuerza bruta en 8 blow-ups enteros.
- **[NUMÉRICO] Lección.** Una búsqueda local al azar **subestima** el máximo: en C5 llegó a 0.019875 y no a 0.02, y en Υ₂ dio 0.0168 cuando el máximo es ≥ 1/50 (Υ₂ contiene un C5 inducido). En la Etapa B la búsqueda debe partir de las subestructuras, y las conclusiones tienen que salir de cálculo exacto.
- **Costo.** La fuerza bruta escala ×45 por vértice (n=14 ≈ 25 min y n=15 ≈ 20 h en 4 núcleos), así que no es la vía. La Etapa B certifica en dimensión fija: para Υ₂, un símplex de 12 dimensiones. Estimación honesta: entre algunas horas y un par de días de CPU en esta máquina, y la parte difícil es matemática (los puntos ajustados), no de cómputo.
