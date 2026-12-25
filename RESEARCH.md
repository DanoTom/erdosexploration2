# RESEARCH.md — bitácora de investigación del Problema #128

## ESTADO (actualizar siempre arriba de todo)

- **Próximo paso acordado (25 dic 2026; el usuario retoma el martes): llegar a un checkpoint publicable antes de cualquier envío.** No enviar nada sin que el usuario lo decida.
  1. *Puente del círculo a ℤ_p para varios intervalos.* Meta: el problema 128 vale para todo Cay(ℤ_p, D) sin triángulos con D, salvo dilatación, unión de hasta cuatro intervalos simétricos (hoy solo vale para un intervalo, Corolario K1 en ℤ_p).
     - Usar el margen 2/25 − v* ≈ 0.021: para las redes alcanza 2/25, y el Cómputo K6 da v* para hasta cuatro arcos.
     - Hace falta una versión de `kpair` para conjuntos casi sin sumas (solapamiento con su suma ≤ δ, del orden de k²/p) y el error de discretizar, como en el Corolario K1 en ℤ_p.
     - Cubrir aparte los primos entre 180 y unos miles, probablemente con computadora.
  2. *Búsqueda de novedad:* el Lema W y el caso de un intervalo.
  3. *Conjetura K:* estudiar los competidores A y B de la novena parte (¿aislados o una familia?, ¿cuánto se acercan a v*?).
  4. *Opcional:* cinco arcos en la PC del usuario (`stageD/local/LEEME.md`).
- **Etapa D (2026-12-25): una idea estructural nueva para grafos de Cayley abelianos.** **[DEMOSTRADO]**, elemental y sin revisión externa: en Cay(Γ, D), una mitad angular dada por un carácter χ cuesta a lo sumo T(χ)/4 (`stageD/ANGULAR.md`). **[CONJETURA]** Conjetura C: siempre hay un χ con T(χ) ≤ 2/25. Implicaría #128 para todo grafo de Cayley sin triángulos sobre un grupo abeliano. **[NUMÉRICO, exacto]** Vale en los 72 grupos abelianos de orden ≤ 44, con igualdad solo en el pentágono inflado; el siguiente valor es 0.07495. No la pudimos probar. **Segunda parte:** **[DEMOSTRADO]** C vale si d ≤ 0.1698, en todo grupo abeliano (un coseno por encima de la carpa, más la identidad cúbica). **[CERTIFICADO]** En ℤ_p vale para todo p ≤ 151 (búsqueda exhaustiva, dos versiones por primo). **[CONDICIONAL]** En ℤ_p con p ≥ 14000 y d ≥ 0.313, a un teorema de Candela, González-Sánchez y Grynkiewicz leído solo en resumen. Abierto: 0.1698 < d < 0.313 en ℤ_p con p > 151. **[CONJETURA]** Para p ≥ 43 alcanzaría el coeficiente de Fourier más negativo (Conjetura S). **Tercera parte:** fuimos por S y no salió. **[DEMOSTRADO]** dos lemas parciales (coeficientes positivos acotados; S si |D + D| es chico) y uno de Weil sobre conjuntos ciclotómicos. **[CERTIFICADO]** C en ℤ_p hasta p = 181. **[NUMÉRICO]** Los extremales para p chico son ciclotómicos (incluidas las cuatro fallas de S); para p intermedio son conjuntos completos, D ∪ (D + D) = ℤ_p. S pide una cota de concentración de Fourier de hasta 1.64 veces la cúbica, que no está en la literatura que leímos. Detalle en §11. **Cuarta parte:** los conjuntos completos. **[DEMOSTRADO]** el Lema Q es exactamente lo que dan los cuatro momentos (Bhatia–Davis), y con la energía y el λ_max verdaderos deja afuera 1469 completos (ningún incompleto). **[DEMOSTRADO]** en el círculo, R* = ±(1/√60, 2/√60) tiene min T = 5/6 − √15/5 ≈ 0.0587 > 1/18. **[CERTIFICADO]** su versión ±[u, 2u − 1] en ℤ_p supera 1/18 en todo primo 100 < p ≤ 2000: el máximo de min_χ T no tiende a 1/18. **[CONJETURA]** Conjetura K: en el círculo nada pasa 5/6 − √15/5. **Quinta parte:** **[DEMOSTRADO]** K para un par de arcos (igualdad solo en R*), y de ahí C en ℤ_p para todo D = ±P con P progresión aritmética, en todo primo. **[DEMOSTRADO]** el extremal no es único: toda preimagen S_q(R*) da v*, y su carácter testigo es ≥ q. **[CERTIFICADO]** K hasta 10⁻⁵ para dos pares de arcos y hasta 2·10⁻³ para tres. **Sexta parte:** **[DEMOSTRADO]** versión estable: R* es un máximo local estricto (si R conserva todo R* salvo 0.004, min T ≤ v*, agregue lo que agregue), y K vale en un entorno de medida 1.9·10⁻⁴ de todo par de arcos sin sumas. **Séptima parte:** **[DEMOSTRADO]** lo mismo en todos los extremales S_q(R*) (empujando R por x ↦ qx), y K vale a distancia 1.9·10⁻⁴ de toda la familia S_q(par de arcos); K se deduce ahora de un enunciado de estructura. **Octava parte:** **[DEMOSTRADO]** K vale si y solo si vale para uniones finitas de arcos (Lema A); **[CERTIFICADO]** K exacto, con igualdad solo en R*, S₂(R*), S₃(R*) y S₄(R*), para conjuntos con a lo sumo cuatro componentes. **Novena parte:** **[DEMOSTRADO]** Lema F (rellenar un hueco); **[NUMÉRICO]** ningún contraejemplo con 4 a 12 arcos, pero hay competidores lejos de la familia a solo 4.8·10⁻⁴ de v*; cinco arcos preparado para una PC (unas 5·10¹² cajas).
- **Etapa C (2026-12-24): se atacó la constante general y no se mejoró.** Meta: menos que 0.023 (mejor constante registrada; vuelta a buscar el 24 dic, sin cambios). **[NUMÉRICO]** El método de banderas con "átomos" no puede excluir 0.0229 con grafos de hasta 8 vértices, así que no llega a 0.023. Refinar las mitades por grado ayuda en N=6 y no alcanza en N=8. **No hay ninguna cota nueva.** Queda un lema elemental **[DEMOSTRADO]**, sin revisión externa ni búsqueda de novedad: condición de primer orden en pesos óptimos (`stageC/KKT.md`). Detalle en §10.
- **Dónde estamos (2026-12-23):** probado el **Teorema A**: todo grafo homomorfo a un grafo de Vega, de cualquier índice y sin condición de grado, tiene una mitad rala. Responde que sí a la pregunta de BMM §6. **La auditoría, ronda 2, lo aprobó para revisión humana** (commit `401dabf`) sin encontrar errores; pidió corregir tres créditos y ya están corregidos (`RESPUESTA_AUDITORIA.md`). Ningún matemático lo revisó. Es un parcial del #128: el problema sigue abierto.
- **Demostración:** `DRAFT_PROOF.md`. Teorema A en §10, con un certificado de 9012 hojas en `stageB/vega/certificate/`. Teorema 1 (≤ 13 vértices y Clebsch) en §§5 a 9, con 42 certificados y 161.923 hojas en `stageB/certificates/`. `bash verify.sh` verifica todo, en unos 2 minutos en 4 núcleos.
- **Historia:** la auditoría, ronda 1, rechazó la entrega anterior por novedad y tenía razón (`RESPUESTA_AUDITORIA.md`). Del Teorema 1 ya se conocían Clebsch (Reznikov, 17 dic 2026) y Vega de índice 2 (Left to Solve, 12 dic 2026); sin antecedente encontrado quedan 26 de los 41 núcleos (`python3 stageB/prior_coverage.py`). Después el usuario eligió atacar Vega para todo índice.
- **Enviado (2026-12-23):** el usuario mandó el Teorema A a erdosproblemaday.com como resultado parcial, por correo, porque el formulario había llegado a su límite diario. La versión enviada es el commit `52341ddc98dfe5853fe609e8bbc9b862a7ff3b8e`. No volver a enviarlo, y no borrar esta rama ni la de la auditoría: los enlaces del envío dependen de ellas.
- **Respuesta (2026-12-24): VERIFIED**, como resultado parcial (https://erdosproblemaday.com/submission/0e5xnb). Corrieron `verify.sh` y los autotests; **no** revisaron los Lemas 8 a 16. Juan Rusakiewicz probó después el mismo enunciado en Lean (https://erdosproblemaday.com/submission/chhe6p), y eso confirma que el teorema es cierto. La reseña dice que el certificado de este repositorio es unas 21 horas anterior. Revisa una IA, no un matemático.
- **Novedad, dato nuevo de segunda mano:** según Rusakiewicz, la tesis de C. Bispo (2024) enuncia un teorema para índice ≥ 29 (Teorema 3.1.6) con una prueba que parece cubrir solo una parte. No pudimos abrir la tesis; el usuario tampoco pudo (24 dic 2026) y decidió dejarlo así. Queda como duda abierta, sin trabajo pendiente. Detalle en `DRAFT_PROOF.md` §11.
- **Lo que más puede afectar la novedad:** el anuncio de Bispo, Mendonça, Mota y Parente en LAWCG 2024 (p. 42), sin prueba y sin condición de grado. Según cómo se lea, cubre dos de los cuatro grafos de Vega de cada índice o todo el Teorema A. Detalle en `DRAFT_PROOF.md` §11 y `PROBLEM.md` §6 quater.
- **Sin terminar, no es parte del resultado y ya no hace falta:** el ataque directo a Υ₃ (Vega de índice 3), 137 de 400 subárboles. El Teorema A lo cubre.
- **Reglas:** no escribir en `audit/`; no enviar nada a erdosproblemaday.com/submit; no entrar a erdosproblems.com; etiquetar cada afirmación ([DEMOSTRADO], [CERTIFICADO], [CONDICIONAL], [NUMÉRICO], [CONJETURA]).

## 1. Marco común (definiciones y lemas base)

Sea F un grafo finito y w un vector de pesos (w_v ≥ 0, Σ w_v = 1). Para 0 ≤ h ≤ 1:

  β(F, w; h) = min { Q(f) := Σ_{uv ∈ E(F)} f_u f_v : 0 ≤ f_v ≤ w_v, Σ_v f_v = h },   β(F, w) := β(F, w; 1/2).

**Lema P1 (pipage) [DEMOSTRADO].** El mínimo se alcanza en un f con a lo sumo una coordenada estrictamente entre 0 y w_v. En consecuencia, β(F,w;h) = min sobre pares (T, p) de e_w(T) + (h − w(T))·d_w(p, T). Ahí T recorre los conjuntos con w(T) ≤ h, y p los vértices fuera de T con w(T) + w_p ≥ h (si w(T) = h, no hace falta p). Además e_w(T) = Σ_{uv ∈ E, u,v ∈ T} w_u w_v y d_w(p,T) = Σ_{u ∈ T, up ∈ E} w_u.
*Prueba.* El conjunto factible es un politopo compacto no vacío (0 ≤ h ≤ 1) y Q es continua, así que hay un minimizador f. Supongamos que u ≠ v son fraccionarias (0 < f_u < w_u y 0 < f_v < w_v). Para t en un intervalo [t₋, t₊] que contiene al 0 en su interior, g(t) := Q(f + t(e_u − e_v)) es factible y vale g(t) = Q(f) + t(∂_uQ − ∂_vQ) − t²·[uv ∈ E]. Hay dos casos, porque Q tiene diagonal nula. Si uv ∉ E, g es lineal; como 0 es un mínimo interior, g es constante. Si uv ∈ E, g es cóncava, y su mínimo en el intervalo se alcanza en un extremo, así que g(extremo) ≤ g(0). En ambos casos movemos f a un extremo sin aumentar Q. Así una de las dos coordenadas pasa a valer 0 o su cota, y el número de coordenadas fraccionarias baja. Repitiendo se llega a lo sumo a una fraccionaria p. Con T = {v : f_v = w_v} queda f_p = h − w(T) ∈ [0, w_p] y Q(f) = e_w(T) + f_p·d_w(p,T). Eso da la desigualdad "≥". La desigualdad "≤" vale porque cada par (T,p) factible define un f factible con ese valor. ∎

**Lema P2 (de pesos a grafos) [DEMOSTRADO].** Sea H un blow-up de F con clases V_v de tamaños s_v (n = Σ s_v), sin aristas dentro de cada clase y todas las aristas entre clases adyacentes. Sea w = s/n. Entonces H tiene ⌊n/2⌋ vértices que inducen a lo sumo n²·β(F, w) aristas.
*Prueba.* Tomemos h = ⌊n/2⌋/n ≤ 1/2. Primero, β(F,w;h) ≤ β(F,w;1/2): si f es óptimo para 1/2, bajar coordenadas hasta masa h no aumenta Q, porque Q tiene coeficientes ≥ 0. Por P1 hay un óptimo para h dado por (T, p) con f_p = h − w(T) = (⌊n/2⌋ − Σ_{v∈T} s_v)/n. El numerador es un entero entre 0 y s_p. Sea S la unión de las clases de T y de ⌊n/2⌋ − Σ_T s_v vértices de V_p. Entonces |S| = ⌊n/2⌋ y e(H[S]) = Σ_{uv∈E(F)} (n f_u)(n f_v) = n² Q(f) ≤ n² β(F,w). ∎

**Lema P3 (homomorfismos) [DEMOSTRADO].** Si G admite un homomorfismo φ: G → F, entonces G es subgrafo (con el mismo conjunto de vértices) del blow-up de F con clases φ⁻¹(v). Una mitad rala de ese blow-up es una mitad rala de G. Por lo tanto: **si β(F, w) ≤ 1/50 para todo w, entonces todo grafo homomorfo a F tiene una mitad rala.**
*Prueba.* Cada arista xy de G va a una arista φ(x)φ(y) de F, es decir, a una arista del blow-up. Quitar aristas no aumenta e(G[S]). Se aplica P2 con s_v = |φ⁻¹(v)|; si alguna clase es vacía, tiene peso 0. ∎

**Consecuencia [DEMOSTRADO].** Si β(F, w) ≤ 1/50 para todo grafo sin triángulos F y todo w, entonces vale la conjetura: basta aplicar P2 con F = G y w uniforme. Al revés, la conjetura implica β(F, w) ≤ 1/50 para todo w **racional**. Para verlo, se escribe w = s/N con N par y se aplica la conjetura al blow-up: una mitad S de N/2 vértices define f_v = |S ∩ V_v|/N, que es factible, con Q(f) = e(H[S])/N². Para w real haría falta la continuidad de β, que no usamos. **La pregunta de BMM §6 para el índice i equivale a max_w β(Υ_i, w) ≤ 1/50**, un problema de dimensión finita para cada i fijo.

## 2. Estrategias (realmente distintas)

### S1. Certificación exacta en dimensión fija: grafos de Vega (meta P-a, luego P-b)
Para Υ₂ (13 vértices; definición de BMM §2, implementada en `pilot/weighted_beta.py`) hay que probar max_w β(Υ₂, w) ≤ 1/50 en el símplex de 12 dimensiones. Plan:
1. Encontrar todos los maximizadores (numérico, sembrado en subestructuras: C5 inducidos, conjuntos independientes grandes, clases de color).
2. Lejos de los puntos ajustados: subdividir el símplex en celdas. En cada celda elegir un par (T,p) de P1 y probar Q_{T,p} ≤ 1/50 en toda la celda, con aritmética racional exacta (cotas de Bernstein en símplices, o máximos de cuadráticas por vértices y aristas), más la factibilidad de (T,p) en la celda.
3. Cerca de los puntos donde β = 1/50 (por ejemplo, peso uniforme sobre un C5 inducido), el branch-and-bound no termina, porque la cota es ajustada. Hace falta un argumento local exacto: combinar varios pares (T,p) con multiplicadores, de modo que Σλ_j Q_j − 1/50 sea ≤ 0 en un entorno, con certificado algebraico verificable.
4. Generalizar a Υ_i para i = 3, 4, …; después buscar un argumento uniforme en i (meta P-b).
Riesgo principal: el paso 3. Ventaja: todo queda como certificado que otro programa puede verificar.

### S2. Todos los grafos chicos a la vez (meta P-c) y caza de contraejemplos
El mismo motor de S1, aplicado a todos los grafos sin triángulos **maximales y sin gemelos** con k ≤ 10–12 vértices. Alcanza con esos: agregar aristas solo aumenta β, y dos vértices gemelos se funden en una clase. La misma infraestructura sirve para buscar contraejemplos: buscar numéricamente pesos con β > 1/50 en blow-ups de grafos maximales de hasta 16–18 vértices, y verificar exactamente cada candidato. Si la conjetura fuera falsa, un contraejemplo así cerraría el problema (es `falsifiable`). Lo creemos improbable [CONJETURA].

### S3. Extender la verificación exhaustiva de grafos concretos (n ≥ 27)
Tušar cubrió n ≤ 26 con poda. Extenderlo da solo una tabla finita, no un teorema general, y el costo crece muy rápido. Queda como última opción y no es prioridad.

## 3. Experimentos previstos (con semillas fijas y resultados guardados)

- **E1.** Mapa de β(Υ₂, ·): búsqueda sembrada (semilla 128), con todos los candidatos re-evaluados en racionales exactos. Salida: lista de maximizadores, cada uno con su valor exacto.
- **E2.** Verificador independiente de β(F,w), escrito aparte del buscador (por ejemplo, programación entera mixta exacta en pequeño, o fuerza bruta sobre blow-ups enteros). Se prueba con un caso que debe aceptar y uno que debe rechazar.
- **E3.** Prototipo de certificación por celdas en C5 y en Γ₃ (Andrásfai, 8 vértices). Ahí ya se sabe que β ≤ 1/50 (BMRS 2019), así que sirve para calibrar el método, incluido el argumento local ajustado.
- **E4.** Certificación completa de Υ₂ y sus tres variantes. Basta con Υ₂, porque las variantes son subgrafos suyos y P3 las cubre.
- **E5.** Υ₃, Υ₄: costo y patrón, buscando un argumento uniforme en i.
- **E6 (S2).** Todos los grafos maximales sin gemelos con k ≤ 10, y la caza de contraejemplos hasta 16–18 vértices.

## 4. Cementerio de intentos fallidos

- *(Etapa B)* **Prototipo en Python (`stageB/src/bb_proto.py`).** Resolver cada celda con un solucionador cónico de punto interior y pasarlo a exacto no sirve: las soluciones quedan en el interior de la cara óptima y no se pueden redondear en las celdas ajustadas. Se reemplazó por un símplex propio en C++, cuyas soluciones son básicas y se reconstruyen exactas.
- *(Etapa B)* **Dual símplex para quitar la perturbación.** En celdas muy degeneradas cicla, y la búsqueda dividía la misma celda para siempre (profundidad ~600). Solución: volver a resolver con otra perturbación (`tighten` en `cellsearch.cpp`) y, si falla el paso a exacto, resolver el LP con HiGHS y reconstruir desde el soporte (`fallback` en `exactify.py`).
- *(Etapa B)* **Elegir el corte por "strong branching" sin control.** Baja mucho la cantidad de hojas (de 601 a 183 en un caso), pero tres veces la búsqueda entró en un descenso infinito: repetía el mismo corte geométrico en la misma celda (profundidad > 5000), incluida Υ₂. Causas: aceptaba cortes que ya estaban en la celda, y la base numérica heredada se degradaba (la misma celda, desde una base limpia, cerraba en 0,2 s). Solución: rechazar cortes ya presentes, exigir que el corte geométrico parta de verdad la celda y reiniciar desde una base limpia antes de cortar.
- *(Etapa B)* **Límite de 2 horas por tarea del entorno.** La corrida principal se cortó a mitad de camino. `stageB/src/resume.py` reconstruye las celdas abiertas desde la salida parcial y `split_run.sh` sigue desde ahí.
- *(Etapa B)* **Reducir el índice i de un grafo de Vega "colapsando" clases consecutivas del borde.** La idea era fundir r_j con r_{j+1} sin bajar β. [NUMÉRICO] En grafos de Andrásfai con α ≤ 2/5, falla en el 84 % de los pesos al azar con índice 3, en el 9 % con índice 4 y en 0 de 60 con índice 5. Con índice 3 y 4 es falso; para índice grande no hay prueba. Aunque valiera desde i = 5, el caso base sería Υ₄ (19 vértices), fuera de alcance.
- *(Etapa B)* **Acotar el índice con las condiciones de primer orden (KKT) en un maximizador.** El argumento pide una masa media ā > 0.2533, y en C5 ā = 0.2. No alcanza.
- *(Etapa B)* **Extender el promedio de intervalos de BMRS (arXiv:1609.05712, §3) a Vega.** Para un borde de masa ρ y grado medio d̄ el promedio da mitades de intervalo de costo ≤ ½(h − (ρ−d̄)/2)², ajustado solo si las 8 clases externas pesan 0. Con masa externa ε la cota pasa a ser del orden de 1/50 + ε/10, y hay que recuperar esa pérdida metiendo clases externas en la mitad. No encontré una combinación que lo haga para todos los pesos. Queda abierto.

- *(Etapa B, Vega general)* **El problema finito con pesos de aristas e y cocientes fijos (primera formulación de la §9).** Guardaba, por cada par de bloques con adyacencia parcial, el peso total e de sus aristas. El costo de tomar un bloque a medias se acotaba con cuatro cuentas posibles, y la desigualdad de ternas llevaba cocientes elegidos de una grilla. Cerró 257 de 263 subproblemas y se trabó en los otros 6, todos pegados al pentágono parejo. Por qué: ahí el margen real es de segundo orden en la distancia, y esas cotas pierden justo términos de segundo orden. El problema finito así planteado es **falso** por unos 10⁻⁶ cerca de ese punto. Grillas más finas y cortes por el vértice lo achican, pero no lo arreglan. Qué lo arregló: usar como variables los **grados promedio** z (en las dos direcciones). Los costos pasan a ser exactos, las 54 desigualdades pasan a ser lineales y la de ternas ya no lleva cocientes. Una zona que quedaba partida en 261 pedazos sin cerrar se cerró con 2 hojas.
- *(Etapa B, Vega general)* **Volver a resolver desde cero cada celda sin corte directo.** Con 352 filas tarda minutos por celda y casi nunca cambia el resultado. Ahora solo se hace si tampoco hay corte geométrico.

- *(2026-12-22, piloto)* **La búsqueda local al azar no sirve para estimar el máximo de β.** En C5 llegó a 0.019875 (el máximo es 1/50), y en Υ₂ dio 0.0168, cuando sabemos que el máximo es ≥ 1/50 porque Υ₂ contiene un C5 inducido. Por qué falla: el máximo está en una cara del símplex (peso 0 en 8 de los 13 vértices), y una búsqueda que arranca adentro no llega. Qué cambiar: sembrar en las caras, a partir de subestructuras.
- *(Etapa C)* **Álgebras de banderas con átomos hasta N=8.** [NUMÉRICO] No excluye 0.0229, ni con diez tipos de raíz. Separar por densidad o pedir regularidad tampoco alcanza. Tabla en `stageC/README.md`.
- *(Etapa C)* **Colorear una mitad óptima, y sumarle la condición KKT.** [NUMÉRICO] Con N=5 la condición casi no aporta: 0.0230 sigue factible.
- *(Etapa C)* **Mitades más finas (clases partidas por grado).** [NUMÉRICO] Bajan el umbral en N=6 (excluyen 0.0245), pero en N=8 no excluyen ni 0.0228 ni 0.02295.
- *(Etapa D)* **Probar la Conjetura C solo con el autovalor mínimo.** En general no puede funcionar: en los cubos de ℤ₁₃ la cota que da el autovalor es 0.083, y T = 0.071; lo mismo pasa en ℤ₅, ℤ₂₉, ℤ₄₁ y Clebsch. Pero prueba el caso d ≤ 0.1698, y en ℤ_p con 43 ≤ p ≤ 131 alcanza siempre [NUMÉRICO] (§11).
- *(Etapa D, segunda parte)* **Cota inferior del coeficiente más negativo solo con identidades de Fourier.** Parseval, Σλ³ = 0 y Σλ(χ)λ(2χ) = 0 las cumple un pseudo-espectro con ρ = 0.27 en d = 0.2 (hace falta 0.37). Hay que usar la aritmética de ℤ_p.
- *(Etapa D, cuarta parte)* **Probar S con la energía (o cualquier combinación de Parseval, la cúbica, la energía y λ_max).** [DEMOSTRADO + CERTIFICADO] Eso es exactamente el Lema Q (Bhatia–Davis, óptimo con medidas de dos átomos), y con los valores verdaderos deja afuera 1469 conjuntos completos en 43 ≤ p ≤ 113. Para los completos hace falta información de posiciones (bordes de D + D), no de momentos.
- *(Etapa D, novena parte)* **Estimar el tamaño del árbol con el método de Knuth** (bajadas al azar, peso 2^profundidad). Con tres arcos, aun con dos millones de bajadas por tajada, dio 4.5·10⁶ contra los 1.03·10⁷ reales, con un error estándar declarado que no lo cubre. Casi todo el costo está en subárboles profundos y raros: la cola es demasiado pesada.
- *(Etapa D, novena parte)* **Partir un trabajo vencido y tirar lo recorrido.** Con varios niveles de partición, el trabajo tirado puede ser varias veces el útil. Lo reemplazó `budget=`: kpair devuelve las cajas que le faltan y no se pierde nada.
- *(Etapa D, octava parte)* **Cortar primero las coordenadas que bajan la pérdida local.** En la ramificación y poda de pares de arcos, elegir el corte según la pérdida respecto de S_q(R*), en lugar de la coordenada más ancha, llevó dos arcos de 0.3 segundos a más de diez minutos sin terminar. Las cajas del borde de la región local solo se cierran con la cota, y la cota necesita todas las coordenadas angostas.
- *(Etapa D, octava parte)* **Cajas no canónicas con tres pares.** Si un par puede estar dentro de otro, R* aparece en una familia de dimensión 4 de vectores de extremos, y la búsqueda exacta no terminó en 9 minutos. Con arcos disjuntos y ordenados termina en 11 segundos.
- *(Etapa D, séptima parte)* **Relajar "sin sumas" a funciones con la propiedad P1 en todo el círculo.** Falla: h ≡ 1/2 cumple P1 y tiene T = 1/4 en todos los caracteres. La relajación sirve solo localmente (Teorema K1⁺ fraccionario).
- *(Etapa D, quinta parte)* **Sumar T sobre intervalos que se superponen.** El refinamiento continuo dio valores falsos de 0.17 y la primera ramificación y poda no cerraba nunca las cajas con pares superpuestos. Hay que exigir intervalos disjuntos u operar sobre la unión fusionada.
- *(Etapa D, cuarta parte)* **Búsqueda local en el toro 𝕋² con celdas.** [NUMÉRICO] En el círculo la misma búsqueda erraba el óptimo exacto por 0.01; no sirve como evidencia.
- *(Etapa D, tercera parte)* **Corolario E1 más el hecho de ventana (D no puede ser denso cerca de 0 en ningún dilatado).** [NUMÉRICO] Como programa lineal sube el umbral solo de 0.1698 a ≈ 0.176, y en p = 157 y 307 no agrega ningún tamaño de D. El cuello de botella es el coeficiente más negativo, no la forma de la carpa.
- *(Etapa D)* **Leyes de D sobre redes de raíces (A4, D4, A5, D5) y tres armónicos con una variable auxiliar.** [NUMÉRICO] Fuerzan poco: sobreviven pseudo-leyes con T entre 0.089 y 0.113. Tabla en `stageD/README.md`.
- *(Etapa D)* **Búsqueda local en punto flotante.** Sobreestimaba T (0.105 contra 0.057 exacto). Se rehízo con enteros y un control independiente con fracciones.
- *(Etapa C)* **Creer un "infactible" sin buscar bien el mínimo de P_σ.** Dio dos anuncios falsos (0.0240 con N=7 y 0.0255 coloreado), retirados. También engañan podar los puntos guardados y usar como control una búsqueda más débil que la original.

## 5. Datos y reproducibilidad

- Selección: `selection/filter.py` (A1: 533 problemas) y `selection/activity_snapshot_2026-12-22.tsv` (actividad de los 533).
- Piloto: `bash pilot/run_pilot.sh [--with-n13]`. Resultados en `pilot/results/`.
- **Etapa B, verificación completa:** `bash verify.sh` (solo `python3`, sin paquetes).
- **Etapa B, regenerar un certificado:** compilar `g++ -O3 -march=native -o cellsearch stageB/src/cellsearch.cpp`; después `cellsearch '<graph6>' 100000000 7200 salida.txt 25 0.004 1`, `python3 stageB/src/exactify.py salida.txt cert.jsonl.gz` (necesita `python-flint`, `numpy`, `scipy`) y `python3 stageB/verify_cells.py cert.jsonl.gz`. Los listados de núcleos salen de `python3 stageB/enumerate_cores.py 13`.
- **Dividir una búsqueda grande:** argumento 9 de `cellsearch`: `bfs:N:archivo` expande hasta N celdas abiertas y las vuelca; `sub:camino:h;h;…` arranca en una de ellas.

## 6. Resultados de la Etapa B

| Afirmación | Etiqueta | Dónde |
|---|---|---|
| Basta con "núcleos": grafos maximales sin triángulos y sin vértices gemelos (Lema 3 del borrador) | [DEMOSTRADO] | `DRAFT_PROOF.md` §5 |
| Si un conjunto independiente pesa ≥ 2/5, hay mitad rala (Lema 4; argumento de Razborov, reescrito completo) | [DEMOSTRADO] | `DRAFT_PROOF.md` §6 |
| Hay exactamente 41 núcleos con 3 a 13 vértices (1, 0, 0, 1, 1, 2, 4, 8, 24 para k = 5..13) | [CERTIFICADO] | `stageB/enumerate_cores.py`; dos generadores independientes (geng y el nuestro) dan el mismo conjunto |
| β ≤ 1/50 en todos los núcleos con ≤ 12 vértices (17) | [CERTIFICADO] | `stageB/verify_all.py 12` |
| β ≤ 1/50 en los 24 núcleos con 13 vértices, incluido Υ₂ | [CERTIFICADO] | `stageB/verify_all.py 13` |
| β ≤ 1/50 en el grafo de Clebsch, con pesos arbitrarios | [CERTIFICADO] | `stageB/verify_all.py 13`, archivo `k16_clebsch.jsonl.xz` |
| Teorema 1 y Corolario 2 (Vega de índice 2) | [DEMOSTRADO], dadas las filas certificadas | `DRAFT_PROOF.md` §§1, 9 |
| **Teorema A**: todo grafo homomorfo a un grafo de Vega de cualquier índice tiene una mitad rala | [DEMOSTRADO], dada la fila siguiente | `DRAFT_PROOF.md` §10 |
| Proposición 17: el certificado de 9012 hojas es válido | [CERTIFICADO] | `stageB/vega/verify_vega.py` |
| Corolario B: todo grafo sin triángulos con la propiedad D₄, y todo homomorfo a él, tiene una mitad rala | [CONDICIONAL] a Łuczak–Polcyn–Reiher, arXiv:2406.10745, Teorema 1.2 | `DRAFT_PROOF.md` §1 |
| Corolario 3 (homomorfos a grafos sin triángulos y sin menor K₅) | [CONDICIONAL] a Naserasr–Nigussie–Škrekovski 2009, Teorema 16 | `DRAFT_PROOF.md` §1 |
| En los 36 núcleos de 11 a 13 vértices el máximo hallado es 0.0200000, en C5, en Petersen o en combinaciones de C5 | [NUMÉRICO] | `stageB/results/explore_n*.txt` |

**Qué es conocido y qué no:** C5, Γ₃, Γ₄ (Bedenknecht–Mota–Reiher–Schacht) y Petersen (Razborov, corolario 3.7; Italiano, 21 dic 2026) ya se conocían. También Clebsch (Reznikov), Υ₂ (Left to Solve) y todo lo homomorfo a ellos. Quedan 26 núcleos sin antecedente encontrado (`stageB/prior_coverage.py`, `PROBLEM.md` §6 ter).

## 7. Qué sigue

1. **Revisión humana del Teorema A.** La auditoría de la ronda 2 ya está hecha. Falta que lo mire un matemático. Lo más delicado: Lemas 9 a 14 y 16 del borrador, y `stageB/vega/verify_vega.py`.
   Conviene además preguntar a los autores del anuncio de LAWCG 2024 qué vértice quitan, y conseguir la tesis de C. Bispo (USP, 2024; https://doi.org/10.11606/D.45.2024.tde-21082025-115625), sobre todo el Teorema 3.1.6 y la Afirmación 3.1.5. Lo decide y lo hace el usuario: no escribir a nadie ni enviar el formulario sin su confirmación.
2. Formalizar en Lean ya no es urgente: Rusakiewicz probó en Lean el mismo enunciado. En este repositorio no hay nada en Lean.
3. Usar el Teorema A para la conjetura general: hace falta una razón para que un contraejemplo tenga estructura de Vega. No tengo esa razón; no hay nada probado ahí.
4. Los 91 núcleos de 14 vértices: mismo método que los de 13; costo sin medir.
5. El ataque directo a Υ₃ (`stageB/checkpoints/vega3/`) quedó superado: el Teorema A cubre el índice 3.

## 9. Vega para todo índice (Teorema A)

**Meta.** Todo grafo homomorfo a un grafo de Vega Υ_i, para cualquier i, tiene una mitad rala. Es la pregunta de BMM §6, sin condición de grado. Al 22 de diciembre Left to Solve la tiene abierta para i ≥ 3.

**Estado.** Cerrado. La reducción a un problema finito está probada abajo y en el borrador, y `stageB/vega/verify_vega.py` acepta el certificado completo: 9012 hojas en 277 partes.

### 9.1 Los grafos de Vega como palabras
Los vértices interiores de Υ_i forman una palabra r t u r t u … Con los tipos r, t, u numerados 0, 1, 2 (módulo 3), dos letras x antes que y son adyacentes si y solo si tipo(y) = tipo(x) + 1. Hay ocho vértices exteriores: a, b, c, u, v, w, x, y. Los tipos 0, 1, 2 se unen a {a,u}, {b,v}, {c,w}. Entre exteriores: x–y; x con a, b, c; y con u, v, w; y a–v, a–w, b–u, b–w, c–u, c–v. Trabajamos con **cualquier palabra finita** con pesos: así el índice desaparece.

### 9.2 Lema del orden circular [DEMOSTRADO]
Sea S un conjunto de vértices de masa total m > 0, puesto en un orden circular: cada vértice v ocupa un arco de longitud w_v en un círculo de longitud m. Para un punto p, sea g(p) ≤ m la mayor longitud tal que los vértices tocados por [p, p+g(p)) son dos a dos no adyacentes. Sea ḡ el promedio de g. Entonces, para 0 ≤ h ≤ m, hay un arco de longitud h cuyo costo es a lo sumo ½·max(0, h − ḡ)².

*Prueba.* Sea G(p) = p + g(p); es no decreciente, porque un tramo final de un arco independiente es independiente. Un arco [x, x+h] define f_v = longitud de su intersección con el arco de v, y f es factible porque h ≤ m. Si y < z están en el arco y sus vértices son adyacentes, entonces z ≥ G(y). Por eso el costo c(x) es a lo sumo ∫ max(0, x+h−G(y)) dy sobre [x, x+h].
Como G es no decreciente, el integrando es positivo solo en un tramo inicial [x, x+V], con 0 ≤ V ≤ h. Queda c(x) ≤ hV − V²/2 − ∫_x^{x+V} g.
Si h ≤ ḡ, algún p tiene g(p) ≥ h y el arco que empieza ahí cuesta 0. Si h > ḡ, definimos x_{j+1} = x_j + V(x_j) y sumamos N pasos. Con L = ΣV_j valen ΣV_j² ≥ L²/N y ∫ g ≥ (L/m − 1)·m·ḡ = (L − m)ḡ sobre el tramo recorrido. Entonces Σ c(x_j) ≤ (h − ḡ)L − L²/(2N) + mḡ ≤ N(h − ḡ)²/2 + mḡ. Algún arco cuesta a lo sumo ½(h − ḡ)² + mḡ/N. Como c es continua en un círculo compacto, su mínimo es a lo sumo ½(h − ḡ)². ∎

*Uso.* Sea O un conjunto independiente sin vecinos en S, y s la masa total del grafo. Se toma O completo más un arco de S de longitud h = s/2 − w(O), y el costo no cambia. Si 0 ≤ h ≤ m y m(3s/10 − w(O)) ≤ ∫g, entonces h − ḡ ≤ s/5 y el costo es a lo sumo s²/50. Esta condición es cuadrática en los pesos. Generaliza el promedio de intervalos de BMRS (arXiv:1609.05712, §3). Busqué antecedentes del lema en esta forma y no encontré (`PROBLEM.md` §6 quater).

### 9.3 Reducción a un problema finito [DEMOSTRADO]
Está completa en `DRAFT_PROOF.md` §10 (Lemas 8 a 16). En pocas líneas:
1. Se corta la palabra donde el interior acumula la mitad de su masa (si hace falta se parte un vértice en dos gemelos, lo que no cambia β). Quedan 14 bloques: 8 exteriores y, para cada tipo, la parte temprana (0) y la tardía (1).
2. Entre bloques de partes distintas la adyacencia es completa o nula. Dentro de cada parte, entre los tipos k y k+1, es parcial: se mide con dos **grados promedio**, uno en cada dirección. Son 12 números. Con las 14 masas, 26.
3. Si algún conjunto independiente pesa al menos 2s/5 ya está (Lema 4 del borrador). Si no, promediando esa cota sobre los puntos de cada bloque salen 54 desigualdades lineales. Se suman z ≤ masa, Mantel en cada parte, la igualdad masa × grado promedio en las dos direcciones y la relación de ternas 2AB − e(A,B) − A·z(D→B) − B·z(D→A) ≥ 0.
4. Para todos los valores de los 26 números que cumplen eso, alguna de estas mitades cuesta a lo sumo s²/50: bloques completos más una fracción de otro bloque, o un arco del lema 9.2. Esto es lo que certifica la computadora.

### 9.4 Evidencia y camino recorrido
- [NUMÉRICO] Con los tres tipos sin partir, las estrategias no alcanzan (exceso 0,0052 con pesos reales). Con un corte por nivel el adversario no pasa de 0 en unas 600 corridas (`stageB/vega/src/explore/`).
- [NUMÉRICO] Cortar en la mitad de la masa o en el nivel del arco independiente más pesado funcionan igual; sin regla para el corte, no.
- La primera formulación, con pesos de aristas, no alcanza cerca del pentágono parejo: ver el Cementerio (§4).
- `python3 stageB/vega/semantic_test.py` compara las fórmulas del verificador con palabras reales con pesos, en racionales exactos.

### 9.5 Cómo se encontró el certificado y cómo rehacerlo
`stageB/vega/README.md` tiene el formato y los pasos. Hay dos motores: `src/vegasearch.cpp` (formulación con pesos de aristas, rápido, cerró 257 de las 277 partes) y `src/vegalift.cpp` (grados promedio, más lento, necesario cerca del pentágono parejo; cerró las otras 20). Donde el máximo es exactamente 1/50 el paso final lo resuelve HiGHS (`src/hi3.py`), porque el método propio daba vueltas entre soluciones empatadas. `src/translate.py` pasa los certificados del primero al formato del segundo de manera exacta. Nada de `src/` es confiable ni hace falta que lo sea: decide `verify_vega.py`.

## 8. Revisión adversarial y respuestas

### Primera ronda (subagente independiente, con el enunciado, la demostración y muestras de certificados)

No encontró errores en los Lemas 1 a 6. Objeciones:

| # | Objeción | Gravedad | Respuesta |
|---|---|---|---|
| 1 | `verify_cells.py` comparaba las formas raíz con `==`. En Python 1.0 == 1, así que entraban números de punto flotante, y con multiplicadores enormes el redondeo permitía certificados falsos. El revisor fabricó 17 que se aceptaban | **AGUJERO REAL** | Corregido (commit `431936b`): el programa rechaza todo lo que no sea entero, texto, lista o registro con la forma esperada. Un certificado falso quedó en `stageB/forged/` como prueba permanente. Todos los certificados se verificaron de nuevo con la versión corregida: 42 de 42 aceptados. Ninguno contenía flotantes |
| 2 | Datos con formas raras (booleanos, listas en lugar de texto, relleno de graph6, conjuntos T negativos) podían pasar o hacer caer el programa sin decir REJECT | cosmética | Corregido: control estricto de tipos, y cualquier excepción es REJECT |
| 3 | El texto pedía c_ab con a ≤ b y el programa acepta cualquier orden y repetidos; el texto decía que la concordancia con OEIS "no se usa", pero el programa la exige | cosmética | Texto corregido. Los productos son no negativos en cualquier orden, y la exigencia de OEIS solo puede detener el programa |
| 4 | Rechazar el certificado con 1/51 solo muestra que ese archivo no prueba 1/51 | cosmética | De acuerdo. Es una prueba del verificador, no una afirmación matemática |

El revisor escribió su propio verificador, con otro método. Quedó en el repo como `stageB/second_verifier.py` (opcional, necesita `networkx`).

### Segunda ronda (otro subagente, con el texto final, los programas y los 42 certificados)

Veredicto del revisor: ningún error fatal y ningún hueco; el Corolario 3 está bien deducido del teorema citado. Todas las objeciones son de forma.

| # | Objeción | Respuesta |
|---|---|---|
| 1 | `verify_cells.py` ignoraba campos sobrantes en una estrategia y aceptaba claves JSON repetidas (vale la última). No afecta la validez | Corregido: rechaza ambas cosas. Hay una prueba nueva (`t_extra`) |
| 2 | `verify_all.py` decía "ALL CORES CERTIFIED (N=11)" si se lo corría con un N menor, y una primera línea vacía daba un error de Python en lugar de FAILED | Corregido: el mensaje dice hasta cuántos vértices, y un archivo ilegible es FAILED |
| 3 | Numeración salteada y referencias a archivos no incluidos | Es de la copia recortada que recibió el revisor; en el repo están |
| 4 | "Sparse half" no estaba definido | Definido en §1 |
| 5 | El Corolario 2 decía "sin triángulos" sin indicar dónde se comprueba | Agregada la referencia |
| 6 | "El problema tiene respuesta positiva para G" era impreciso | Reescrito |
| 7 | Etiquetas en español en un texto en inglés | Se mantienen, porque las pide la consigna; se agregó su significado en inglés |

Qué comprobó por su cuenta: un verificador propio en C++ (`stageB/third_verifier.cpp`; otra fórmula de costo, otro lector) aceptó los 42 archivos completos, 161.923 hojas; una enumeración propia sin usar el Lema 5 dio los mismos 41 núcleos; 70 falsificaciones a mano y unas 25.000 mutaciones al azar sin que pasara ninguna falsa; 15 ataques a `verify_all.py`; unos 37 millones de evaluaciones de β sin superar 1/50 [NUMÉRICO]. Qué no comprobó: el texto de las fuentes externas, la prueba del teorema de Naserasr–Nigussie–Škrekovski y toda afirmación de novedad.

### Tercera ronda (Teorema A): dos subagentes independientes

**Revisor 1**, solo con el enunciado y la demostración escrita. Veredicto: ningún error fatal y ningún contraejemplo.

| # | Objeción | Gravedad | Respuesta |
|---|---|---|---|
| 1 | La condición (W2) no decía que los bloques del arco son distintos y no están en 𝒪, ni que P ∉ T. Sin eso hay "pruebas" falsas; dio ejemplos | **BRECHA de redacción** | El programa ya lo controlaba (`half_cost` y `order_cost` en `verify_vega.py`). Se agregó al texto, y sus tres ejemplos falsos quedaron en el autotest (`repeated`, `inside`, `twice`): los tres se rechazan |
| 2 | §10.6 definía el árbol "como en la Sección 8", sin decir qué es la lista de formas de una hoja ni la celda | **BRECHA de redacción** | Definiciones completas en §10.6 |
| 3 a 10 | Referencias, el grafo vacío en el Corolario B, cita como preprint, qué vértice borra el otro artículo, orden de los pares parciales, letras repetidas | cosméticas | Corregidas |

Qué comprobó con programas propios y aritmética exacta, sin encontrar violaciones: Lema 1 (55.558 casos), Lema 4 (unos 114.000), Lema 9 (unos 241.000, incluye que la constante ½ no se puede mejorar), Lema 10 (114.749), Lemas 11 y 12 (36.352 palabras con pesos), Lema 13 (21.128), Lema 14 (69.157), Lema 15 (215.244), el isomorfismo entre las dos definiciones de grafos de Vega para i = 2 a 8, y una búsqueda de contraejemplos al Teorema A que llegó a 1/50 exacto y nunca lo pasó [NUMÉRICO].

**Revisor 2**, con la demostración, el formato, el verificador y 267 de las 277 partes. Escribió su propio verificador **antes** de leer el nuestro (`stageB/vega/second_verifier_vega.py`; otro método: evalúa en 351 puntos en lugar de desarrollar polinomios). Aceptó las 267 partes, 6.518 hojas. No encontró manera de que `verify_vega.py` acepte un certificado falso.

| # | Objeción | Gravedad | Respuesta |
|---|---|---|---|
| 1 | Faltaban 10 partes, y hay palabras reales con pesos que caen en esas zonas | **BRECHA**, esperada en ese momento | Cerrada: el certificado tiene las 277 partes y los dos verificadores lo aceptan completo. El revisor no vio esas 10 |
| 2 | El formato no describía las hojas vacías (W3), y nada las probaba | **BRECHA de documentación** | Se quitó ese caso del texto y del programa: ninguna hoja lo usa. Un archivo que lo use ahora se rechaza |
| 3 | Los cuadrados admitían listas vacías en lugar de ceros. No encontró cómo aprovecharlo | cosmética | Corregido: todo coeficiente debe ser entero. Prueba nueva `square` en el autotest |
| 4 | Si el sistema mata un proceso, el programa quedaba esperando | cosmética | Corregido: responde REJECT |
| 5 a 8 | Mensajes de error, nombres de archivo sin controlar, `--jobs` | cosméticas | Corregidos |
| 9 a 13 | Detalles del formato y de las referencias | cosméticas | Corregidos |

Comparó además las fórmulas del programa con las suyas (4.500 mitades de bloques, 2.500 arcos, las 66 formas, las 20 relaciones, el grupo de 12 y la raíz) sin diferencias, y probó unas 13.000 alteraciones al azar por corrida.

## 10. Etapa C: la constante general

**Meta.** Probar que todo grafo sin triángulos tiene una mitad con a lo sumo c·n² aristas, con c < 0.023. **No se logró.**

**Idea.** Si β(F,w) ≥ b0, cada grupo de k raíces da un punto (masas de las clases de adyacencia, densidades entre ellas) en un conjunto K_{b0}. Se busca una pseudo-distribución de grafos de N vértices compatible con eso. Si no existe, β < b0. Agrupar los patrones en pocas clases baja de 33 a 8 dimensiones el caso de 2K2 y haría posible un certificado exacto.

**Resultado [NUMÉRICO].** Con N=7 el umbral queda entre 0.0240 y 0.0250. Con N=8, 0.0229 es factible salvo un error de 5 a 8·10⁻⁶, y 0.0240 quedó sin decidir. Como 0.023 ya está probado por otros, no vale la pena certificar nada de esto.

**Lema K [DEMOSTRADO].** `stageC/KKT.md`. En un maximizador (aun local) de β(F,·), una mezcla de mitades óptimas cumple una igualdad en todos los vértices. En particular todo grado pesado es ≥ 4β.

**Mitades más finas [NUMÉRICO] (24 y 25 dic 2026).** Se parte cada clase según el grado hacia otra clase, lo que solo pide caminos de hasta 4 vértices. **Ayuda, pero no alcanza.** En N=6 excluye 0.0245, que sin refinar es factible, pero el umbral baja a lo sumo 0.0004. En N=8 rompe la pseudo-solución que sobrevivía en 0.0228, pero el problema conjunto no queda excluido: en 0.0228 hay un error de 2·10⁻⁵ y en 0.02295 de 7·10⁻⁵, los dos sin llegar a la tolerancia de 10⁻⁵. No hay evidencia de una constante menor que 0.023. Tabla en `stageC/README.md`.

**Si alguien sigue.** Quedan dos caminos caros: N=9 (1897 modelos contra 410) con mitades finas, o un refinamiento que use más que el grado. En N=6 el refinamiento por grado movió poco el umbral, así que no esperaría un margen cómodo para certificar.

## 11. Etapa D: cortes angulares en grafos de Cayley abelianos

**Idea.** En G = Cay(Γ, D), cada carácter χ manda los vértices a un círculo, y un semicírculo da una mitad. El costo depende de las fases χ(s), s ∈ D,
a través de la función no lineal 1 − 2‖·‖, no de un autovalor. **Lema W [DEMOSTRADO]:** G tiene ⌊n/2⌋ vértices con a lo sumo n²T(χ)/4 aristas, con
T(χ) = (1/n) Σ_{s∈D} (1 − 2‖χ(s)‖). Prueba completa en `stageD/ANGULAR.md`.

**Conjetura C [CONJETURA].** Todo D simétrico y sin sumas tiene un χ con T(χ) ≤ 2/25. Solo falta la franja 4/25 < d ≤ 1/3: abajo alcanza una mitad al azar
[DEMOSTRADO] y arriba el grafo es regular de grado > n/3, cubierto por arXiv:2612.17292 [CONDICIONAL].

**Evidencia [NUMÉRICO, exacto].** Todos los grupos abelianos de orden ≤ 44: el máximo de min_χ T es 2/25, alcanzado solo en grupos de orden múltiplo de 5 (en ℤ₅, ℤ₁₀, ℤ₁₅, ℤ₅² y ℤ₂×ℤ₁₀ comprobamos que solo por preimágenes del pentágono).
El segundo valor es 126/1681 ≈ 0.07495, en ℤ₄₁. Nada lo supera en búsquedas locales hasta orden 199 ni en clases ciclotómicas con q < 800.

**Qué no alcanzó.** Ver el Cementerio (§4) y `stageD/README.md`.

**Segunda parte (25 dic 2026): atacar la Conjetura C.** Todo en `stageD/ANGULAR.md` (enunciados y pruebas) y `stageD/README.md` (tablas).
- **[DEMOSTRADO] Lema E y Corolario E1.** 1 − 2‖t‖ ≤ c₀ + c₁cos 2πt con c₁ = 0.4392, y algún χ tiene λ(χ) ≤ −d²/(1 − d) porque Σλ³ = 0.
  Queda min_χ T ≤ d(1 − c₁/(1 − d)): la Conjetura C vale si d ≤ 0.1698, en todo grupo abeliano. Elemental, sin revisión externa.
- **[DEMOSTRADO] Lema M.** Si un dilatado de D ⊂ ℤ_p cae en [|D|, p − |D|], T ≤ α − 2.5α² + α/p.
  **[CONDICIONAL]** Con el Teorema 3.5 de arXiv:1909.07967 (p ≥ 14000, α ≥ 0.313; leído solo en resumen) da T ≤ 0.0682.
- **[CERTIFICADO] ℤ_p con p ≤ 151.** Ramificación y poda exacta: máximos exactos hasta p = 131 (entre 0.0605 y 0.0702 para p ≥ 43), y para 137 a 151 ningún D pasa 2/25.
  Las versiones del programa coinciden entre sí y con una enumeración independiente.
- **[NUMÉRICO] Un armónico alcanza en ℤ_p para 43 ≤ p ≤ 131**, y la búsqueda local no encontró excepciones hasta p = 1009. **[CONJETURA] S:** vale para todo p ≥ 43.
- **[CONJETURA] Pregunta:** ¿el máximo de min_χ T en ℤ_p tiende a 1/18? Las búsquedas locales hasta p = 1009 dan 1/18 + c/p con c entre 1.06 y 1.47.
- **Abierto:** ℤ_p con p > 151 y 0.1698 < d < 0.313, justo donde no se conoce la estructura de los conjuntos sin sumas.

**Tercera parte (25 dic 2026): ir por la Conjetura S.** Mismos archivos, sección "Attacking Conjecture S" / "Tercera parte".
- **[DEMOSTRADO] Lema P.** En ℤ_p, Σ_{s∈D} cos(2πrs/p) ≤ sin(2πk/p)/sin(2π/p) para D simétrico sin sumas; óptimo ({±1, ±3, …}).
- **[DEMOSTRADO] Lema Q.** Con Parseval, la cúbica, el Lema P y la energía: S vale si |D + D| ≤ σ*(d)|D| (σ* = 2.91 en d = 0.2). Casi vacío para d ≥ 0.255, y no sirve para conjuntos completos.
- **[CERTIFICADO/NUMÉRICO] Cómputo R.** Todos los maximales en 20 primos hasta 113 (548 683 conjuntos). Los peores para C y para S son completos.
  El ρ real es ≥ 1.57 veces la cota de E1; la holgura en S es ≥ 0.031 (mediana 0.28).
- **Literatura.** Deshouillers–Lev sacan su coeficiente grande de las mismas identidades más un efecto de discretitud (0.148p → 0.152p en α = 0.318). Nada más fuerte para 0.17 < d < 0.313.
- **[NUMÉRICO] La ventana no ayuda:** E1 más el hecho de ventana sube el umbral solo a ≈ 0.176. Descartado.
- **[CERTIFICADO] Observación Y.** El máximo exacto de min_χ T es ciclotómico en p = 13, 29, 41, 71, 73, 97, 101, 113, y también lo son las cuatro fallas de S.
  Para 151 < p ≤ 2000 los récords ciclotómicos bajan (lo más alto: 0.0644 y S = 0.0720 en p = 277, d = 1/6). **[DEMOSTRADO] Lema Y (Weil):** |H| < √p(1 − d)/d.
- **[CERTIFICADO] C en ℤ_p para p ≤ 181** (157 a 173 con dos versiones del programa; 179 y 181 con una; 181 y el cruce de 173 son de la cuarta parte).
- **Abierto:** lo mismo que antes, ahora con p > 181. Hace falta un teorema de concentración de Fourier que use la aritmética de ℤ_p.

**Cuarta parte (25 dic 2026): los conjuntos completos y el círculo.** Mismos archivos, sección "Complete sets and the circle" / "Cuarta parte".
- **[DEMOSTRADO] Lema Q en una línea y óptimo:** Σ_{r≠0} λ²(M − λ)(λ + L) ≥ 0. Ningún argumento con solo d, Σλ², Σλ³, Σλ⁴ y una cota de λ_max da más.
- **[CERTIFICADO] Cómputo Q.** Con energía y λ_max verdaderos, el Lema Q prueba S para los 289 304 maximales incompletos y falla en 1469 de los 250 517 completos (18 a 134 por primo).
  En cada franja de densidad, el de menor energía es completo.
- **[CERTIFICADO para la discretización] Cómputo K.** En el círculo, con N ≤ 181 celdas, el mejor conjunto sin sumas es siempre un solo par de intervalos.
- **[DEMOSTRADO] Proposición K.** R* = ±(1/√60, 2/√60) ⊂ 𝕋 es sin sumas y completo, y min_m T = 5/6 − √15/5 ≈ 0.058737 (en m = 2 y 3).
- **[CERTIFICADO] Corolario K.** ±[u, 2u − 1], u ≈ p/√60, tiene min_χ T > 1/18 en todo primo 100 < p ≤ 2000 (margen ≥ 0.0029 si p > 1000). Responde que no a la Pregunta de la segunda parte.
- **[CONJETURA] Conjetura K:** en el círculo ningún conjunto sin sumas pasa 5/6 − √15/5. Para p grande, rango uno, los márgenes bajo 2/25 serían 0.021 (C) y 0.012 (S).
- **Abierto:** rango ≥ 2 (sin sumas en 𝕋^m); el error en ℤ_p para el par de intervalos en todo p.

**Quinta parte (25 dic 2026): la Conjetura K.** Mismos archivos, sección "Conjecture K: partial results" / "Quinta parte"; salidas en `stageD/results/circle_k_partial.txt`.
- **[DEMOSTRADO] Lema K0.** T es monótona; min_m T ≤ μ/2 (Weyl), así que K vale si μ ≤ 0.1175; las preimágenes S_q(R) = {x : qx ∈ R} conservan sin sumas, medida y min_m T.
- **[DEMOSTRADO] El extremal no es único.** Todo S_q(R*) da v*, con q pares de arcos, y sus caracteres m < q dan T ≥ 0.115: ninguna prueba con una cantidad acotada de caracteres sirve.
- **[DEMOSTRADO] Teorema K1.** Todo par de arcos sin sumas ±(a, b) tiene min_m T ≤ v*, con igualdad solo en R*.
- **[DEMOSTRADO para p > 181, CERTIFICADO para p ≤ 1000] Corolario K1.** En ℤ_p, la Conjetura C vale para todo D = ±P con P progresión aritmética (y min_χ T ≤ v* + (p + 2)/p² si u ≥ p/12).
- **[CERTIFICADO] Cómputo K2.** Con a lo sumo dos intervalos en (0, 1/2), min_m T ≤ v* + 10⁻⁵; con tres, ≤ v* + 2·10⁻³. Control negativo correcto.
- **[NUMÉRICO] Cómputo K3.** El refinamiento continuo de los mejores conjuntos de celdas (N = 121, 151) no pasa v*; encuentra R*, S₂(R*) y S₃(R*).
- **Abierto:** K en general. Falta un teorema de estructura para 0.1175 < μ ≤ 1/3 (Lev 2007 parece serlo cerca de 1/3, pero no lo pudimos leer).

**Sexta parte (25 dic 2026): versión estable del Teorema K1.** Mismos archivos, sección "A stable version of Theorem K1" / "Sexta parte"; salidas en `stageD/results/circle_k_stable.txt`.
- **[DEMOSTRADO] Teorema K1⁺.** Si R ∩ (0, 1/2) tiene ínfimo esencial c ∈ (1/8, 0.14] y supremo ≤ 2c + 0.02, min(T(2), T(3)) ≤ v*, con igualdad solo en R*. Clave: cada pedazo agregado arriba de 2c está pagado por un hueco corrido en c.
- **[DEMOSTRADO] Corolario K1-local.** Si μ(R* ∖ R) ≤ 0.004, min(T(2), T(3)) ≤ v*, sin condición sobre lo agregado (R* es completo, así que lo agregado queda pegado a los bordes).
- **[DEMOSTRADO] Lema K1-near y Corolario K1-neighbourhood.** Un par de arcos con min T ≥ v* − η está a distancia ≤ 20η de R*; K vale a distancia ≤ 1.9·10⁻⁴ (en medida) de todo par de arcos sin sumas.
- **[CERTIFICADO para la discretización] Cómputo K4.** Todos los 2²⁰ conjuntos de celdas de la franja baja, 15 valores de c: nada pasa v*; tampoco fuera de las hipótesis.
- **Abierto:** entornos de S_q(R*), q ≥ 2 (hechos en la séptima parte); conjuntos lejos de todo par de arcos.

**Séptima parte (25 dic 2026): los entornos de S_q(R*).** Mismos archivos, sección "Stability at every extremal set S_q(R*)" / "Séptima parte"; salidas en `stageD/results/circle_k_sq.txt`.
- **[DEMOSTRADO] Lema P.** La imagen h_q(u) = (1/q)#{k : (u + k)/q ∈ R} de un R sin sumas cumple T_R(qm) = T_{h_q}(m) y P1 (h_q(x) > 0 ⇒ h_q(t) + h_q(x + t) ≤ 1); además r_{S_q(S)}(x) = r_S(qx).
- **[DEMOSTRADO] Teorema K1⁺ fraccionario.** La prueba de K1⁺ vale para funciones con valores en [0, 1] con P1.
- **[DEMOSTRADO] Corolario K1-local en S_q(R*).** Si μ(S_q(R*) ∖ R) ≤ 0.004, entonces min(T(2q), T(3q)) ≤ v*, con igualdad solo en S_q(R*).
- **[DEMOSTRADO] Corolario K1-neighbourhood para toda la familia.** K vale a distancia ≤ 1.9·10⁻⁴ de todo S_q(R₀), con R₀ un par de arcos sin sumas. Así K se deduce de: "todo R sin sumas con min T ≥ v* está a distancia 1.9·10⁻⁴ de esa familia".
- **[CERTIFICADO para la discretización] / [NUMÉRICO] Cómputo K5.** La versión fraccionaria discretizada (3 y 5 niveles) no pasa v*; el recocido cerca de S_q(R*) (q = 1, 2, 3) tampoco, mientras que un solo carácter sí (control positivo).
- **Abierto:** el enunciado de estructura (conjuntos lejos de la familia).

**Octava parte (25 dic 2026): uniones finitas de arcos.** Mismos archivos, sección "Finite unions of arcs" / "Octava parte"; salidas en `stageD/results/circle_k_exact.txt`.
- **[DEMOSTRADO] Lema A.** Todo R sin sumas se aproxima en medida por uniones finitas de arcos sin sumas (R_δ = puntos donde R ocupa más de 3/4 del intervalo de radio δ). Así K vale si y solo si vale para uniones de k arcos, para todo k.
- **[CERTIFICADO] Cómputo K6.** `kpair.c` con tres reglas nuevas (cierre local en S_q(R*), recorte del exterior por I + I, cajas canónicas). Con ε = −10⁻¹⁰ no queda ninguna caja abierta para k = 1, 2, 3, 4: min T ≤ v* exactamente, con igualdad solo en R*, S₂(R*), S₃(R*), S₄(R*). Con cuatro arcos son unas 10¹⁰ cajas; la franja a₁ ≈ α (todas las escrituras de R* con cuatro arcos) hubo que partirla también según b₁.
- Controles negativos: sin la regla local quedan abiertas las cajas de R* y S₂(R*); con ella, la peor caja abierta está justo en el borde del radio 0.004.
- **Abierto:** K para cinco arcos o más y, por el Lema A, la conjetura entera.

**Novena parte (25 dic 2026): dónde está el costo, y competidores.** Mismos archivos, sección "Ninth part" / "Novena parte"; salidas en `stageD/results/circle_k_ninth.txt`; paquete para una PC en `stageD/local/`.
- **[DEMOSTRADO] Lema F.** Si J ⊂ (0, 1/2) no toca R + R, R no toca J ± J, y ±J es sin sumas, entonces R ∪ ±J es sin sumas. Rellenar el hueco entre dos arcos reduce k a k − 1 (T es monotónico).
- **[CERTIFICADO para k = 3] Regla (iv)** de `kpair.c` (`fill=1`), válida dado K6 para k − 1. Tres arcos baja de 18.9 a 10.3 millones de cajas; cuatro arcos, 1.2 a 1.4 veces.
- Dos tercios de las cajas caras de cuatro arcos están cerca de algún S_q(R*), con un arco y un hueco cortos. Un radio local mayor (sin demostrar; solo diagnóstico) las baja entre 2.5 y 6 veces.
- **[NUMÉRICO] Cómputo K7** (`karcs.c`). R₁ = R ∖ (R + R) es siempre sin sumas. El recocido sobre 2k extremos, con k de 4 a 12, siempre termina en R*.
  - Lejos de toda la familia (distancia 0.22–0.27) hay competidores de tres arcos a 4.8·10⁻⁴ de v*, balanceados en m = 2, 8, 9 (y 5). No son S_q de un par de arcos.
- Cinco arcos: unas 5·10¹² cajas (factor 3 de incertidumbre), alrededor de una semana en 12 hilos. `budget=` y `box=` permiten cortar y continuar sin perder trabajo, y `local/kpair_runner.py` lo reparte.
- **Abierto:** correr cinco arcos; entender a los competidores; la conjetura entera.

