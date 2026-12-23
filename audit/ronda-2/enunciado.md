# Enunciado independiente — Ronda 2

Escrito por el auditor antes de leer el `DRAFT_PROOF.md` nuevo. Del trabajo nuevo solo conocía el título del commit `d177d20`:
"Theorem A: every graph homomorphic to a Vega graph of any index has a sparse half".
Fuente: Bispo–Mendonça–Mota, arXiv:2612.17292v1, §2 (definiciones) y §6 (pregunta).

## Definiciones (de la fuente)

- **Andrásfai Γ_i** (i ≥ 1): vértices R = {r_0..r_{i−1}}, B = {b_0..b_{i−1}}, G = {g_0..g_{i−2}}, cada clase independiente.
  r_j b_k ⇔ j ≤ k; b_k g_l ⇔ k ≤ l; g_l r_j ⇔ l < j. Son 3i−1 vértices.
- **Vega Υ_i** (i ≥ 2): Γ_i más x_r,x_b,x_g,y_r,y_b,y_g,x,y. x_j e y_j son vecinos de toda la clase J; x_j y_k ⇔ j ≠ k;
  x ~ y; x ~ x_r,x_b,x_g; y ~ y_r,y_b,y_g. Son 3i+7 vértices. Variantes: Υ_i−y, Υ_i−r_0, Υ_i−{y,r_0}.

## Qué hay que demostrar

> Para TODO i ≥ 2, TODO n ≥ 0 y TODO grafo G de n vértices con un homomorfismo G → Υ_i, existe S ⊆ V(G) con |S| = ⌊n/2⌋ y
> e(G[S]) ≤ n²/50.

- Las otras tres variantes son subgrafos de Υ_i: quedan incluidas gratis.
- "Homomorfo" ⇔ subgrafo de un blow-up con clases de cualquier tamaño, **incluso vacías**. No puede haber condición de grado ni de tamaño de clases.
- Forma con pesos: para todo i ≥ 2 y todo w ≥ 0 en V(Υ_i) de suma 1 existe 0 ≤ f ≤ w con Σf = 1/2 y Σ_{uv∈E} f_u f_v ≤ 1/50.
- La constante es exacta (Υ_i contiene a C₅), así que ninguna aproximación numérica alcanza: hace falta aritmética exacta y manejar la igualdad.

## Dónde puede fallar una prueba así (lista previa, para no olvidarme)

1. i no está acotado: la reducción a un problema finito tiene que valer para todo i y no usar un i concreto.
2. Pesos cero, clases vacías, bordes enteros vacíos (R, B o G de masa 0), y x o y de masa 0.
3. Reducciones "sin pérdida de generalidad": Υ_i tiene pocas simetrías; en especial los tres colores no son intercambiables a simple vista (|G| = i−1).
4. Las simetrías deben valer en el grafo con pesos, no solo en el problema finito relajado.
5. Que el problema finito sea una relajación correcta: toda situación real tiene que producir un punto factible, con costo real ≤ costo del modelo.
6. Mitades que toman una fracción de una clase (redondeo) o un intervalo del orden circular.
7. El certificado: cobertura completa del dominio, bordes de celdas compartidos, multiplicadores no negativos, aritmética exacta.

## Relación con el #128

Sería un caso particular (una familia infinita de grafos base). No resuelve el #128 ni mejora la constante general. Respondería por sí la pregunta de §6 de la fuente:
"does every graph homomorphic to a Vega graph contain a sparse half?".

---

# Comparación con el enunciado del autor (agregada después de leer `DRAFT_PROOF.md`)

| Pregunta | Respuesta |
|---|---|
| ¿Es la misma familia? | Sí: Υ_i, Υ_i−y, Υ_i−r_0, Υ_i−{y,r_0}, **todo** i ≥ 2. La definición de §10.1 coincide con BMM §2 |
| ¿Se coló una condición de grado o de tamaño de clases? | No. Clases de cualquier tamaño, incluso vacías |
| ¿"Mitad" es ⌊n/2⌋? | Sí, exactamente ⌊n/2⌋ vértices y ≤ n²/50 aristas |
| ¿n = 0? | El autor pide n ≥ 1. Con n = 0 es trivial (conjunto vacío) |
| ¿Se presenta un parcial como solución? | No. Dice `PARTIAL` y que el #128 sigue abierto |
| ¿Responde lo que dice responder? | Sí: es la pregunta textual de BMM §6 |
| Corolario B | Marcado `[CONDICIONAL]` a un teorema citado. Correcto |
| Teorema 1 | Mismo enunciado que en la ronda 1 |
