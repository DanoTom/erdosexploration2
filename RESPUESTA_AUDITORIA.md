# Respuesta a las auditorías

## Ronda 2

- **Informe:** `audit/ronda-2/INFORME.md`, rama `claude/cool-knuth-5bzd8l`, commit `2294ae93a909d015d082e3eec6ecb488fbf6fbbf`. Todavía no está en esta rama.
- **Commit auditado:** `401dabf135dc80ef5aef05ae8e3f240a74e2f2ff`.
- **Veredicto:** APROBADO PARA REVISIÓN HUMANA. Ningún hallazgo `[FATAL]` ni `[BRECHA]`; tres `[MENOR]`, todos de créditos. El auditor aclara que eso no quiere decir "correcto con certeza" ni "nuevo con certeza", y que ningún matemático revisó la prueba.
- **Fecha de esta respuesta:** 2026-12-23.

| Hallazgo | Respuesta | Qué cambió |
|---|---|---|
| R2-01 `[MENOR]` el anuncio de LAWCG 2024 no estaba descripto | **ACEPTADO** | `DRAFT_PROOF.md` §11, `README.md`, `PROBLEM.md` §6 quater |
| R2-02 `[MENOR]` dos repositorios descriptos solo por lo que dice un buscador | **ACEPTADO** | los mismos tres archivos |
| R2-03 `[MENOR]` faltaba el teorema con condición sobre α(H) | **ACEPTADO** | los mismos tres archivos |

Las correcciones están en el commit `31929286e8a11e4714f58c72251b01ecd4ba94a9`. El enunciado, la demostración, los certificados y los verificadores no cambiaron: `git diff 401dabf HEAD -- stageB verify.sh` no muestra nada, y en `DRAFT_PROOF.md` solo cambió la §11.

### R2-01 — El anuncio de LAWCG 2024. ACEPTADO

**El auditor tiene razón, y el error fue mío.** Yo tenía la cita textual desde la ronda 1 y marqué R1-02 como aceptado, pero en el borrador puse el resumen solo como fuente que no pude abrir. Quien leyera el borrador no se enteraba de que existe un anuncio sin condición de grado.

**Cómo lo comprobé.** Esta vez las actas abrieron. Leí la página 42 y la cita del auditor es textual. El resumen cuenta el método en tres frases y no trae prueba. También leí la nota final de arXiv:2612.17292, donde los autores cuentan qué hicieron en la tesis de Bispo y en ese resumen.

**Algo que el informe no dice.** El resumen habla de "H − x, quitando algún vértice x". Si x es el vértice llamado x, el informe dice que el anuncio no alcanza a Υ_i. Es cierto, pero alcanza a más de lo que parece: intercambiar x_c con y_c para cada color y x con y es una simetría de Υ_i, así que Υ_i − x y Υ_i − y son el mismo grafo.
Entonces, con esa lectura, el anuncio cubre **dos de los cuatro** grafos de Vega de cada índice (Υ_i − y y Υ_i − {y, r_0}). No enuncia Υ_i ni Υ_i − r_0. Si x es cualquier vértice, implica todo el Teorema A. Las dos lecturas están explicadas en la §11.

**Qué queda en duda.** Cuál de las dos lecturas quisieron dar los autores. Creo que la segunda, porque tres de los cuatro preguntan el caso general como abierto en diciembre de 2026, pero es una inferencia. Conviene preguntarles antes de presentar el resultado como nuevo.

### R2-02 — Dos repositorios. ACEPTADO

`buildinsilencedev/erdos-128` pasó a la lista de lo conocido, con fecha (29–30 de noviembre de 2026) y alcance: Υ_i para todo i ≥ 2, con grado ponderado ≥ n/3. `lean4human/…VegaHomomorphicSparseHalves` ya no figura como fuente sin abrir.
**Límite:** yo no pude abrir ninguno de los dos. Los textos dicen que los leyó el auditor y que no verificó la prueba del primero.

### R2-03 — El teorema con condición sobre α(H). ACEPTADO

Bajé las diapositivas de la charla de C. Bispo (4 de noviembre de 2025) y leí las número 51, 52 y 56. El enunciado y la definición k = 9d − (6 + µ + ν) son los que cita el auditor. Está citado en la §11 con su condición exacta y la aclaración de que son diapositivas, sin prueba completa. Yo no había encontrado esa charla.

### Lo que sigue sin verificar

- El texto de la tesis de C. Bispo (USP, 2024). Ni el auditor ni yo pudimos abrirla. Por lo que su autor publicó después, los dos inferimos que no contiene el Teorema A.
- La demostración del teorema de Łuczak, Polcyn y Reiher. Solo afecta al Corolario B, que está marcado `[CONDICIONAL]`.
- No hay formalización en Lean, y ningún matemático revisó la prueba.

### Verificación

`bash verify.sh`, corrido otra vez desde un clon limpio del commit `68c4170` (el que tiene los créditos corregidos): salida 0, `EVERYTHING VERIFIED`, 277 partes y 9012 hojas del Teorema A aceptadas. Después de ese commit solo cambiaron este archivo y `RESEARCH.md`.

## Cambio posterior a la ronda 1: resultado nuevo

Después de aceptar los hallazgos, el usuario eligió atacar los grafos de Vega de todo índice. El resultado cambió, así que lo aviso acá:

| Qué | Antes | Ahora |
|---|---|---|
| Resultado principal | Teorema 1 (≤ 13 vértices y Clebsch), en gran parte conocido | **Teorema A**: todo grafo homomorfo a un grafo de Vega de cualquier índice tiene una mitad rala. El Teorema 1 sigue, sin cambios |
| Título y §1 de `DRAFT_PROOF.md` | solo Teorema 1 | Teorema A, Corolario B y Teorema 1 |
| Demostración nueva | — | `DRAFT_PROOF.md` §10, Lemas 8 a 16 y Proposición 17 |
| Certificado nuevo | — | `stageB/vega/certificate/`, 9012 hojas; lo verifica `stageB/vega/verify_vega.py` |
| Numeración | §10 novedad, §11 limitaciones | §11 novedad, §12 limitaciones |
| Búsqueda de colisiones | `PROBLEM.md` §6 ter | repetida para el Teorema A en `PROBLEM.md` §6 quater |
| `verify.sh` | bloques A, B, C | agrega D (certificado de Vega y autotest) y E (prueba de las fórmulas) |

**Verificación completa, corrida otra vez desde un clon limpio** (23 de diciembre de 2026, commit `d177d20`): `bash verify.sh` terminó en `EVERYTHING VERIFIED`. El segundo verificador (`stageB/vega/second_verifier_vega.py`), que no forma parte de `verify.sh`, también acepta las 277 partes.

Cuando escribí esta sección, el Teorema A todavía no había sido auditado; lo revisó la ronda 2 (arriba). El estado sigue siendo `PARCIAL` respecto del Problema #128.

La ronda 1 citaba "§10" de `DRAFT_PROOF.md` para la novedad: hoy es la §11.

## Ronda 1

- **Informe:** `audit/ronda-1/INFORME.md`, commit `1a495147c5d92cc969d8072585cd4cf77c92efc4`. Veredicto: RECHAZADO, por novedad.
- **Fecha de esta respuesta:** 2026-12-22.
- **Etapa:** diagnóstico entregado, y textos corregidos después de que el usuario eligió cómo seguir ("Atacar Vega general"). Dónde se comprueba:

| Archivo | Qué cambió |
|---|---|
| `DRAFT_PROOF.md` | §1: el Corolario 2 dice que ya se conocía y por quién. §10 reescrita: lo conocido con sus autores, y 26 núcleos sin antecedente en lugar de 37 |
| `README.md` | estado, y párrafo debajo del teorema |
| `PROBLEM.md` | §6 bis: filas de GitHub, Zenodo y Clebsch marcadas CORREGIDO. §6 ter nueva, con lo que faltaba |
| `RESEARCH.md` | estado, §6 y §7 |

  El enunciado matemático y los certificados no cambiaron.

### Resumen

| Hallazgo | Respuesta | Qué afecta |
|---|---|---|
| R1-01 `[FATAL]` Clebsch ya estaba publicado | **ACEPTADO** | novedad del Teorema 1(b), del Corolario 3 y de 7 núcleos |
| R1-02 `[FATAL]` Vega de índice 2 ya estaba probado | **ACEPTADO** | novedad del Corolario 2 y de 6 núcleos (3 de ellos ya contados en R1-01) |
| R1-03 `[BRECHA]` "los otros 37 núcleos" está mal contado | **ACEPTADO** | quedan 26 sin antecedente encontrado, no 37 |
| R1-04 `[MENOR]` faltan citas del caso con grado mínimo | **ACEPTADO** | atribución |
| Paso `NO VERIFICADO`: teoremas citados en el Corolario 3 | **ACEPTADO** como límite | el corolario sigue `[CONDICIONAL]` |

Ningún hallazgo señala un error matemático. Ningún lema dependía de lo que cayó: lo falso son frases sobre novedad, no pasos de la demostración.

### R1-01 — Clebsch. ACEPTADO

**Cómo lo comprobé.** Bajé el PDF de I. Reznikov, *Sparse Halves of Graphs Homomorphic to the Clebsch Graph* (<https://hexagonmath.org/2612.03191>), fechado el 17 de diciembre de 2026.
El Teorema 1.1 dice: para todo G con un homomorfismo al grafo de Clebsch y todo vector de probabilidad w, β(G, w) ≤ 1/50. El Corolario 1.2 da el conjunto de ⌊n/2⌋ vértices con a lo sumo n²/50 aristas.
La definición de β es la nuestra. Es exactamente nuestro Teorema 1(b), y además caracteriza la igualdad.
El depósito con su certificado (Zenodo 25311955) está fechado el mismo día.

**Qué arrastra.**
- El Corolario 3 sale de ese teorema con el mismo renglón de prueba.
- Siete de los "37 núcleos" son homomorfos a Clebsch: `k9_8e24a34d`, `k10_f3fd97a0`, `k11_5593abda`, `k11_9d9e7f70`, `k12_21362c88`, `k12_a42d7c2f`, `k13_89eabbc4`.
  Lo recalculé con un programa propio, sin usar el del auditor: `stageB/prior_coverage.py`.

**No verifiqué** la demostración de Reznikov ni corrí su certificado. Nuestro certificado prueba el mismo teorema por separado.

### R1-02 — Vega de índice 2. ACEPTADO

**Cómo lo comprobé.**
1. Abrí el paso [`Erdos128.erdos_128.R2.H2.R2.H2.R1.H1`](https://lefttosolve.com/p/Erdos128.erdos_128.R2.H2.R2.H2.R1.H1) de Left to Solve. Figura "Step proved · checked by Lean here", 12 de diciembre de 2026, @DonnieFi con @tharunekam.
   No pide grado mínimo.
2. Transcribí el grafo desde el enunciado en Lean. Tiene 13 vértices, 28 aristas y ningún triángulo, y `stageB/prior_coverage.py` encuentra un isomorfismo con nuestro Υ₂.
3. Rehíce el paso de ese enunciado a "todo w". La suma del enunciado recorre pares ordenados, así que 25·Σ ≤ 1 equivale a costo ≤ 1/50. Si todas las entradas de w son positivas, valen las cuatro condiciones de positividad.
   Entonces, o uno de los dos conjuntos independientes pesa ≥ 2/5 y se aplica el teorema de Razborov (nuestro Lema 4), o se aplica ese paso. Los w con ceros salen por límite, porque el conjunto de pares (w, f) es compacto y el costo es continuo.
   Con los Lemas 1 y 2 sale el Corolario 2 completo; las otras tres variantes son subgrafos de Υ₂.
4. La línea 203 del inventario de `Jotanune/erdos-128-formalization` ya lo enunciaba para todos los pesos.
   **Yo tenía una copia local de ese archivo.** Leí el README y no el inventario.

**Qué arrastra.** Seis de los 37 núcleos son homomorfos a Υ₂: `k9_8e24a34d`, `k10_f3fd97a0`, `k11_5593abda`, `k11_c5f05a50`, `k12_c7d8e57d`, `k13_a0413d10`. Los tres primeros ya estaban en R1-01.

**Límites.** No recompilé esa prueba en Lean: confío en el estado que publica el sitio. 
El auditor vio una inconsistencia menor en la página del subpaso `…R1.H1.R1.H1`, que muestra cuatro pasos abiertos. Yo leo otra cosa: ese subpaso figura probado directamente por @DonnieFi (12 de diciembre),
y los cuatro abiertos son hipótesis de una reducción alternativa de @tharunekam que ya no hizo falta. No cambia la conclusión.

No pude abrir las actas de LAWCG 2024 (el servidor cortó la conexión), así que sobre ese resumen solo tengo la cita del auditor.

### R1-03 — El recuento. ACEPTADO

**Cómo lo comprobé.** `python3 stageB/prior_coverage.py` (4 segundos) busca los homomorfismos y los comprueba arista por arista.

| De los 37 núcleos que declaré nuevos | Cantidad |
|---|---|
| Homomorfos a Clebsch o a Υ₂ (con demostración pública previa) | 10 |
| Además, el de 12 vértices para el que Núñez Gallego-Albertos describe un certificado (`k12_304913dd`) | 1 |
| **Sin antecedente encontrado** | **26** (4 de 12 vértices y 22 de 13) |

- Confirmé en mi copia local la frase de Núñez: "every triangle-free graph on at most eleven vertices satisfies β≤1/50 for all weights". Los núcleos chicos a los que alcanza ya están entre los 10 de la primera fila, así que el 26 no depende de ella.
- La cuenta `faddat` afirmó el 10 de diciembre tener todos los grafos de hasta 12 vértices, sin enlazar código ni certificado. Es una cita del auditor: no pude abrir ese hilo. Si se la da por buena, quedan **22**.

**Comprobación adicional que no hizo el auditor.** ¿Alguno de los 26 salía directo del corolario de Razborov, como Petersen? No.
Para cada uno hay pesos enteros concretos en los que ningún conjunto independiente llega a 2/5 del total. Están en `stageB/prior_coverage.py` y se comprueban con aritmética exacta.

### R1-04 — Citas del caso con grado mínimo. ACEPTADO

Abrí el PDF de Y.-M. Lin (Zenodo 23664492, 26 de octubre de 2026). Prueba la conjetura con grado mínimo > n/3, para todos los índices de Vega. Es anterior al artículo de Bispo, Mendonça y Mota que nosotros citamos.
Pide el grado, así que no cubre los pesos arbitrarios. Hay que citarlo. No abrí `buildinsilencedev/erdos-128`.

### Paso `NO VERIFICADO` — Teoremas citados en el Corolario 3. ACEPTADO como límite

El Teorema 16 de Naserasr, Nigussie y Škrekovski se apoya en resultados de Guenin que ese artículo cita como "to appear" y "manuscript". No pude leerlos.
El corolario ya estaba marcado `[CONDICIONAL]` y así queda. Después de R1-01 tampoco es un aporte propio.

### El mismo error en el resto del repositorio

Busqué todas las afirmaciones de novedad. Eran falsas o estaban incompletas. **Ya están corregidas**:

- `DRAFT_PROOF.md`: título; §1, Corolario 2 ("settles the index-2 case"); §10 completo.
- `README.md`: el enunciado y la mención a los grafos de Vega.
- `PROBLEM.md` §6 bis: la fila de GitHub ("ninguno prueba un caso 'todo grafo homomorfo a F'…"), la de Zenodo ("nada pertinente"), la fila de Clebsch y el párrafo final de consecuencias.
- `RESEARCH.md` §6 y §7.

**Por qué pasó.**
- En Zenodo busqué `sparse halves` sin comillas. Devolvió 54.606 resultados y miré los 25 más recientes. Con comillas son 11, y el depósito de Reznikov está entre ellos. Haber escrito "nada pertinente" fue engañoso.
- No busqué en Hexagon ni en Left to Solve.
- De los repositorios ajenos leí los README y no sus inventarios ni sus artículos.

### Fuentes que siguen sin revisar

- Tesis de C. Bispo (USP) y actas de LAWCG 2024: los dos servidores cortaron la conexión. (Las actas abrieron después; ver R2-01.)
- Repositorios `lefttosolve2/open-math-agents` (hilo de `faddat`), `lean4human/…VegaSparseHalvesAtIndexTwo` y `chy4pro/erdos-128-sparse-halves`: el entorno no me autorizó a abrirlos.
  El segundo toca directamente a Vega de índice 2.

### Verificación

La parte matemática no cambió. Volví a correr `bash verify.sh` desde un clon limpio del commit `1a49514`: salida 0, 42 certificados aceptados, 161.923 hojas, `EVERYTHING VERIFIED`, 87 segundos.
