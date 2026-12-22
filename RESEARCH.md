# RESEARCH.md — bitácora de investigación del Problema #128

## ESTADO (actualizar siempre arriba de todo)

- **Dónde estamos:** terminó la Etapa A (2026-12-22). Problema elegido: **#128** (mitades ralas, US$250). Suplente: **#552** (R(C4, K1,n), US$100). El piloto pasó: exhaustivo n ≤ 13, valores exactos de C5, Petersen y Clebsch, y fórmula de reducción cotejada con fuerza bruta.
- **En pausa:** esperando que el usuario escriba "Dale, arrancá la Etapa B". No empezar nada de la Etapa B antes de eso.
- **Próximo paso (cuando se autorice):** experimento E1 (§3): mapa exacto de los máximos de β(Υ₂, w), con búsqueda que parta de subestructuras y verificación exacta de cada candidato.
- **Reglas:** no escribir en `audit/`; no enviar nada a erdosproblemaday.com/submit; etiquetar cada afirmación ([DEMOSTRADO], [CERTIFICADO], [CONDICIONAL], [NUMÉRICO], [CONJETURA]).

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

- *(2026-12-22, piloto)* **La búsqueda local al azar no sirve para estimar el máximo de β.** En C5 llegó a 0.019875 (el máximo es 1/50), y en Υ₂ dio 0.0168, cuando sabemos que el máximo es ≥ 1/50 porque Υ₂ contiene un C5 inducido. Por qué falla: el máximo está en una cara del símplex (peso 0 en 8 de los 13 vértices), y una búsqueda que arranca adentro no llega. Qué cambiar: sembrar en las caras, a partir de subestructuras.

## 5. Datos y reproducibilidad

- Selección: `selection/filter.py` (A1: 533 problemas) y `selection/activity_snapshot_2026-12-22.tsv` (actividad de los 533).
- Piloto: `bash pilot/run_pilot.sh [--with-n13]`. Resultados en `pilot/results/`.
