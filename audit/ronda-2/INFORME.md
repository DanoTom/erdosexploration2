# Auditoría independiente — Ronda 2

- **Objeto:** `DRAFT_PROOF.md`, "Sparse halves in graphs homomorphic to Vega graphs of every index, and to small triangle-free graphs" (Erdős #128).
- **Commit auditado:** `401dabf135dc80ef5aef05ae8e3f240a74e2f2ff`, rama `claude/great-goodall-yew6om`. Fecha: 2026-12-23.
- **Quién audita:** el mismo auditor de la ronda 1, en la misma sesión. No es una mirada nueva sobre el Teorema 1; sí lo es sobre el Teorema A, que no existía.

## 1. Veredicto: **APROBADO PARA REVISIÓN HUMANA**

**No encontré ninguna falla.** Todos los pasos de los que depende el Teorema A quedaron `VERIFICADO` (sección 3). No hay hallazgos `[FATAL]` ni `[BRECHA]`; hay tres `[MENOR]`, de atribución.
"Aprobado para revisión humana" no quiere decir "correcto con certeza" ni "nuevo con certeza": quiere decir que esta auditoría no encontró motivos para frenarlo. **Ningún matemático lo revisó.**

**Condición antes de publicar:** corregir en el borrador los tres `[MENOR]`. Son textos de créditos; no tocan la matemática.

**Historia del veredicto.** La primera versión de este informe (commit `953a93e`) decía NO CONCLUYENTE, porque no pude abrir la tesis de C. Bispo y no sabía si su Teorema 3.1.6 pedía alguna condición. Sigo sin poder abrirla.
Lo que cambió es que encontré una fuente posterior del mismo autor que contesta esa pregunta (sección 5.1). El commit auditado es el mismo.

**Alcance real.** Resultado **parcial** del #128: una familia infinita de casos. El #128 sigue abierto y la constante general no mejora. El borrador lo dice con claridad.

| Afirmación | ¿Correcta? | ¿Nueva? |
|---|---|---|
| Teorema A, índice i ≥ 3, sin condición de grado | **sí** (verificado) | **no encontré antecedente**; hay resultados anteriores con condiciones extra (R2-01, R2-03) |
| Teorema A, índice 2 | sí | no; el borrador lo acredita bien |
| Corolario B (propiedad D₄) | la deducción, sí; es condicional | no encontré antecedente |
| Teorema 1 | sí (ronda 1; archivos sin cambios) | 26 de 41 núcleos; el borrador ya lo dice así |

## 2. Hallazgos

### R2-01 `[MENOR]` — El antecedente más cercano no está descripto, aunque el autor ya lo conocía

**Dónde.** `DRAFT_PROOF.md` §11, "For Theorem A", líneas 577–588; `PROBLEM.md` línea 136.

**Qué pasa.** El borrador nombra el resumen de LAWCG 2024 solo como fuente "que no pudimos abrir". Pero la ronda 1 lo había abierto y citado textualmente (R1-02), y pidió acreditarlo.
`RESPUESTA_AUDITORIA.md` marca R1-02 como ACEPTADO y reconoce tener esa cita (línea 82), pero el contenido no llegó al borrador. Un lector no se entera de que existe un anuncio de 2024, **sin condición de grado**, sobre casi los mismos grafos:

> "We verify Erdős' conjecture to graphs homomorphic to any graph Hx = H − x obtained from any Vega graph H by removing some vertex x of H."
> — Bispo, Mendonça, Mota, Parente, [LAWCG 2024, p. 42](https://www.lawcg.mat.br/lawcg24/LAWCG2024-annals.pdf)

**Por qué importa.** Leído al pie de la letra ("algún vértice", cualquiera), implicaría el Teorema A completo: Υ_i está contenido en Υ_{i+1} menos un vértice interior. Lo comprobé para i = 2..30 (`codigo/corolario_b.py`); lo observó antes `buildinsilencedev/erdos-128`.
Un revisor humano que encuentre ese resumen va a preguntar esto primero.

**Por qué no es más grave.** Todo indica que x es *la* punta llamada x, no un vértice cualquiera:
- los fragmentos de la tesis que devuelve el buscador hablan de H := Υ^{10}_d − {x} y dicen que el caso con la clase X no vacía no se resolvió;
- en noviembre de 2025 Bispo da como resultado principal un teorema con una condición sobre α(H) (R2-03), que sobraría si el resumen valiera para un vértice cualquiera;
- los mismos autores preguntan por el caso general como abierto en diciembre de 2026 ([arXiv:2612.17292](https://arxiv.org/abs/2612.17292), §6);
- quitar x sí pierde alcance: no hay homomorfismo de Υ₂ en Υ_j − x para j = 2, 3, 4 (búsqueda exhaustiva, mismo programa).

La frase "no encontramos antecedente para i ≥ 3" sigue siendo cierta. Por eso es `[MENOR]`, pero **conviene resolverlo antes de publicar**.

**Qué lo resuelve.** Citar el resumen con su texto, decir que es un anuncio sin prueba, explicar las dos lecturas y qué relación tiene cada una con el Teorema A. Contar también lo que BMM dicen de la tesis en su nota final (reducción por transferencia de clases y enfoque de índice grande).

### R2-02 `[MENOR]` — Dos fuentes descriptas "según un buscador" que la auditoría sí pudo leer

**Dónde.** `DRAFT_PROOF.md` líneas 587–588; `README.md` línea 16; `PROBLEM.md` líneas 134–135. Es el resto pendiente de R1-04.

**Evidencia.** Leí los dos repositorios públicos:
- [`buildinsilencedev/erdos-128`](https://github.com/buildinsilencedev/erdos-128), carpeta `vega-intact-ordinary`, 29–30 de noviembre de 2026: demostración escrita con verificador exacto para el grafo completo Υ_i^{00}, todo i ≥ 2, con **grado ponderado ≥ n/3 en todas las filas**.
  Es anterior a Bispo–Mendonça–Mota (10 de diciembre). Pide grado, así que no cubre el Teorema A. No verifiqué su prueba.
- [`lean4human/…VegaHomomorphicSparseHalves`](https://github.com/lean4human/L4H-20261212-210252-2F70-VegaHomomorphicSparseHalves): enuncia la pregunta de BMM §6. En su README no hay prueba.

**Qué lo resuelve.** Poner el primero en "Known before" con fecha y alcance, y sacar los dos de la lista de fuentes sin abrir (puede decirse que las leyó el auditor).

### R2-03 `[MENOR]` — Falta un antecedente con otra condición, que no es de grado

**Dónde.** `DRAFT_PROOF.md` §11, "For Theorem A"; `README.md` líneas 15–16, que solo mencionan resultados anteriores "under the condition that the minimum degree is greater than n/3".

**Evidencia.** C. Bispo, charla "Um passo em direção à Conjectura das Metades Esparsas para grafos com grau mínimo grande", Coloquinho del IME-USP, 4 de noviembre de 2025
([lista de charlas](https://sites.google.com/ime.usp.br/coloquinho/semin%C3%A1rios-passados), [diapositivas](https://drive.google.com/uc?id=17MvsHTWmZ91tSuk_6UZ4wqpYeUrgizfg&export=download)). Diapositiva 52:

> "Teorema (B., Mendonça e Mota): Sejam d ≥ 2 e 0 ≤ µ, ν ≤ 1 inteiros. Se H é um blow-up do grafo Vega Υ_d^{µν} e α(H) ≤ (k−1)n/(3k−4), então H contém uma metade esparsa." (con k = 9d − (6 + µ + ν))

No pide grado mínimo: pide que el mayor conjunto independiente sea casi tan chico como puede ser. Para índice 2, a lo sumo 0,344·n o 0,346·n según la variante; para índices grandes, casi n/3.
El Teorema A no tiene esa condición. Por Razborov, lo difícil llega hasta α < 0,4·n, así que el teorema de la charla cubre solo una franja fina. La novedad del Teorema A no cambia, pero hay que citarlo.

**Qué lo resuelve.** Una línea en "Known before", con la condición exacta y la aclaración de que son diapositivas, sin prueba completa.

## 3. Verificación matemática

Rehíce cada paso a mano mientras leía. "Prueba de punta a punta" es `codigo/e2e_vega.py`: palabras al azar con pesos enteros, los 26 números calculados desde la definición, la hoja del certificado que les toca y la mitad que esa hoja propone, medida en el grafo real con racionales exactos.

| Paso | Estado | Cómo |
|---|---|---|
| Lemas 1, 2 y 4 (pesos, homomorfismos, Razborov) | VERIFICADO | ronda 1; el texto no cambió en lo matemático |
| Lema 8 (a) F(W) no tiene triángulos | VERIFICADO | a mano: con p<q<r interiores, t_r = t_p+2, que no es t_p+1; los casos con vértices exteriores, uno por uno |
| Lema 8 (b) Υ_i ≅ F(012…01), 3i−1 letras | VERIFICADO | a mano, y por programa contra la definición de BMM |
| Lema 9 (arcos de un orden circular) | VERIFICADO | rehíce la prueba: G monótona, promedio sobre N pasos, Cauchy–Schwarz y límite por compacidad |
| Lema 10 (forma normal: corte en la mitad, letras de peso 0) | VERIFICADO | a mano; cubre partes vacías |
| Relaciones entre los 14 bloques | VERIFICADO | mi verificador las **deduce** por fuerza bruta de la definición y coinciden |
| Lema 11 (L1–L6) | VERIFICADO | a mano, incluidos bloques de masa 0 (media aritmética), y de punta a punta |
| Lema 12 (Q1–Q3) | VERIFICADO | a mano y de punta a punta |
| Lema 13 (mitades por bloques) | VERIFICADO | a mano; costo del modelo = costo real en todas las pruebas |
| Lema 14 (mitades por arcos) | VERIFICADO | a mano; costo real ≤ s²/50 en todas las pruebas |
| Lema 15 (12 simetrías; las impares invierten la palabra) | VERIFICADO | a mano, y por programa que es un grupo de 12 automorfismos |
| Lema 16 (un certificado aceptado prueba el teorema) | VERIFICADO | a mano: cadena de estabilizadores, celdas cerradas que comparten bordes, combinación convexa |
| Proposición 17 (el certificado es válido) | VERIFICADO | tres verificadores: el mío (escrito antes de leer el del autor) y los dos del repositorio |
| §10.8, Teorema A | VERIFICADO | sale de lo anterior; vale para todo i porque el problema finito no depende de i |
| Corolario B, deducción | VERIFICADO | a mano; el isomorfismo con los grafos de Łuczak–Polcyn–Reiher, por programa, i = 2..30 |
| Corolario B, teorema citado (ŁPR) | cita VERIFICADA, **prueba NO VERIFICADA** | abrí [arXiv:2406.10745](https://arxiv.org/abs/2406.10745): el Teorema 1.2 y la definición de D₄ dicen lo que el borrador les atribuye. No rehíce esa demostración. El corolario está bien marcado `[CONDICIONAL]` y el Teorema A no lo usa |
| Teorema 1, Corolarios 2 y 3 | VERIFICADO en la ronda 1 | certificados y programas idénticos a los de `f5e353d` (`git diff` vacío) |

La lista de "dónde puede fallar" que escribí antes de leer (`enunciado.md`) no encontró nada: índice no acotado, clases vacías, simetrías, sentido de la relajación, redondeo, cobertura del árbol.

## 4. Verificación del cómputo

| Prueba | Resultado |
|---|---|
| Mi verificador sobre las 277 partes (`codigo/auditor_vega.py`) | VÁLIDO: 9011 cortes, 9012 hojas, 123 formas raíz |
| Suite del autor desde un clon limpio (`bash verify.sh`) | salida 0, `EVERYTHING VERIFIED`, 93 s. Coincide con el borrador: 277 partes, 9012 hojas, 123 formas; 42 certificados y 161.923 hojas del Teorema 1 |
| Segundo verificador del repositorio | acepta 277 partes, 9012 hojas |
| Tablas internas de `verify_vega.py` contra las mías (`codigo/comparar_tablas.py`) | iguales: 14 bloques, 66 formas, 20 relaciones, 12 simetrías; 16.384 costos por bloques y 25.000 arcos (5.915 válidos) sin diferencias |
| Intento de engañar a `verify_vega.py` (`codigo/ataque_vega.py`) | 2.100 alteraciones al azar: los dos verificadores deciden igual siempre. Unas 30 falsificaciones dirigidas y 6 archivos mal formados: todos rechazados, salvo el control que es válido |
| Lectura de `verify_vega.py` | sin `assert` que se desactiven, sin flotantes, sin excepciones silenciadas, comprueba que no falten ni sobren partes |
| Punta a punta, dos corridas de 35 s | 0 fallas; hojas distintas usadas: 1064 y 808; peor costo 0,0176·s² |
| Búsqueda directa de un contraejemplo, sin usar el certificado (`codigo/attack_vega.cpp`) | índices 2, 3 y 4: 0 violaciones; máximos 0,019995 / 0,019748 / 0,019406 contra 0,02 |
| Pesos testigo de `prior_coverage.py` | los 26 comprobados con programa propio: ninguno tiene un conjunto independiente de 2/5 |

Las últimas filas numéricas son pruebas de consistencia, no demostraciones. Resultados en `resultados/`.

## 5. Novedad del Teorema A (i ≥ 3, sin condición de grado)

### 5.1 La tesis de Bispo: no la pude abrir, pero su autor contesta la pregunta en otro lado

**C. Bispo, *Metades esparsas em grafos livres de triângulos*, USP, octubre de 2024** ([ficha](https://doi.org/10.11606/D.45.2024.tde-21082025-115625)). El servidor de la USP devolvió 503 o cortó la conexión en todos los intentos, y a la persona que encargó la auditoría tampoco le abre.
Un buscador que la indexó atribuye a la tesis una *Proposición 3.1.3* (blow-ups de H := Υ^{10}_d − {x}, d ≥ 2) y un *Teorema 3.1.6* ("la Conjetura 3.1.1 para blow-ups del grafo de Vega con d ≥ 29"). No pude leer las hipótesis de este último.

**La duda.** Si el Teorema 3.1.6 no pidiera ninguna condición, el Teorema A ya se conocería para i ≥ 29.

**Por qué la doy por resuelta.** Dos fuentes públicas y posteriores del mismo autor, que sí leí:
1. **Charla de noviembre de 2025** (R2-03), un año después de la tesis. Su "resultado principal" es para todo d ≥ 2 y **exige** α(H) ≤ (k−1)n/(3k−4). En "Próximos passos" (diapositiva 56) pone "avançar a conjectura para grafos com número de independência maior" y "com grau mínimo δ(G) ≤ n/3".
   Con un teorema sin condiciones para d ≥ 29, eso no estaría pendiente para esos índices.
2. **Artículo de diciembre de 2026** ([arXiv:2612.17292](https://arxiv.org/abs/2612.17292), §6): el paso siguiente es "to remove the minimum-degree assumption", y el caso general se pregunta como abierto. Su nota final describe la tesis como una reducción y un enfoque de índice grande que *evolucionaron* hacia esa prueba con condición de grado.

Además, un teorema sin condiciones para d = 29 implicaría todos los índices menores, porque Υ_d ⊂ Υ_{d+1} (comprobado hasta 30); el buscador dice que la tesis deja 2 ≤ d ≤ 28 como trabajo futuro.

**Lo que queda.** Es una inferencia sólida, no una lectura. Si alguien consigue el PDF, conviene mirar la Conjetura 3.1.1 y el Teorema 3.1.6.

### 5.2 Lo demás

| Fuente (consultada el 2026-12-23) | Resultado |
|---|---|
| arXiv: "sparse halves", "sparse half", "Vega graph(s)" | 11 artículos; el único pertinente es BMM, que deja la pregunta abierta |
| Left to Solve, [`…R2.H2.R2.H2.R1.H2`](https://lefttosolve.com/p/Erdos128.erdos_128.R2.H2.R2.H2.R1.H2) (todo i ≥ 3) | **paso abierto**, "No verified solution yet"; sus tres subpasos, también abiertos. La ficha para agentes dice que el resultado "is TRUE and already proved in the literature (see REFERENCES)", pero no tiene sección de referencias y la misma frase aparece en la del paso padre, también abierto. Lo tomo como texto de plantilla |
| Left to Solve, [`…R2.H2`](https://lefttosolve.com/p/Erdos128.erdos_128.R2.H2) (probado) | leí el enunciado: pide grado > n/3 en todos los vértices. No cubre el Teorema A |
| Zenodo: diez consultas, con y sin comillas | Lin ([23664492](https://zenodo.org/records/23664492)): todos los índices, **con** grado > n/3; lo leí. Nada sin esa condición |
| Hexagon: "sparse halves", "sparse half", "Vega", "Erdos 128" | solo Reznikov (Clebsch) |
| `Jotanune/erdos-128-formalization` (sin cambios desde el 13 dic) | índice 2 para todo peso; los demás índices, con grado |
| `buildinsilencedev/erdos-128` y `lean4human/…` | ver R2-02 |
| Web: tres búsquedas sobre el resultado y nueve sobre la tesis y su autor | nada para i ≥ 3 sin condición de grado |
| erdosproblemaday.com, ficha del #128 y sus cuatro envíos (hasta el 22 dic) | ninguno trata grafos de Vega ni homomorfismos |
| Registro Palomar: "Erdos 128", "sparse halves", "Vega" | solo cotas generales (1/39, 1/40, 261/10000); "Vega" es un apellido |
| `CONTENTS.md` de `openai/math`, por contenido | nada con Vega, mitades ralas ni "triangle-free" |

**No revisado:** el texto de la tesis de Bispo; el issue 114 de `555tery/quandle-orbit-series`; `lefttosolve2/open-math-agents` (acceso no autorizado); `erdosproblems.com`, por instrucción.
Si el hilo del #128 en ese sitio menciona grafos de Vega, conviene que lo mire una persona. Tampoco busqué a fondo antecedentes del Lema 9 (arcos circulares).

## 6. Contraste con `RESEARCH.md` y la ronda 1

- **¿El autor sabía de un problema que no declaró?** En lo matemático, no. Cuenta que su primera formulación finita era falsa cerca del pentágono y por qué la cambió; eso no afecta a la versión final. En la novedad, lo de R2-01. La charla de R2-03 no figura en sus búsquedas; tampoco la vi yo en la primera versión de este informe.
- **Hallazgos de la ronda 1:**

| Hallazgo | ¿Resuelto de verdad? |
|---|---|
| R1-01 Clebsch | **sí**: acreditado en título, §1, §11, README y `PROBLEM.md` |
| R1-02 Vega de índice 2 | **sí** en lo principal (DonnieFi y tharunekam); falta LAWCG → R2-01 |
| R1-03 recuento de 37 | **sí**: 26, con programa propio que coincide con el mío, y corregido el resumen de Jotanune |
| R1-04 citas con grado mínimo | **parcial**: Lin sí; `buildinsilencedev` solo de oídas → R2-02 |

## 7. Qué quedó sin verificar

1. **El texto de la tesis de Bispo.** Lo que importaba de ella se deduce de fuentes posteriores del autor (5.1).
2. La demostración del teorema de Łuczak–Polcyn–Reiher (solo afecta al Corolario B).
3. Las demostraciones ajenas citadas como antecedentes (Lin, BMM, Reznikov, DonnieFi): leí enunciados, no verifiqué pruebas.
4. No hay formalización en Lean. La Proposición 17 depende de Python; tres programas distintos coinciden.
5. Que no haya encontrado antecedentes no prueba que no existan. El tema tiene resultados nuevos casi todas las semanas.

Los campos para el formulario están en `SUBMISSION_READY.md`.

## 8. Cómo reproducir

Desde `audit/ronda-2/codigo` (Python 3, sin paquetes; g++ solo para el último):

```bash
python3 -I auditor_vega.py ../../../stageB/vega/certificate 4
python3 comparar_tablas.py ../../../stageB/vega
python3 ataque_vega.py ../../../stageB/vega 1 700
python3 -I corolario_b.py
python3 -I e2e_vega.py ../../../stageB/vega/certificate 101 35 0
g++ -O2 -std=c++17 -o /tmp/attack_vega attack_vega.cpp && /tmp/attack_vega 01201201 40 11
```
