# Enunciado independiente — Problema de Erdős #128

Escrito por el auditor ANTES de leer `PROBLEM.md` (salvo el número) y `DRAFT_PROOF.md`.

Fuente: `FormalConjectures/ErdosProblems/128.lean` en `google-deepmind/formal-conjectures`
(rama `main`, bajado el 2026-12-22). Estado en la fuente: `research open`, con `sorry`.

## Enunciado oficial (transcripción)

    ∀ (V : Type) [Fintype V] (G : SimpleGraph V),
      (∀ V' : Set V, 2 * V'.ncard + 1 ≥ Fintype.card V →
        50 * (G.induce V').edgeSet.ncard > Fintype.card V ^ 2) → ¬ G.CliqueFree 3

## Qué hay que demostrar para cerrarlo

**Forma directa.** Para TODO n ≥ 0 y TODO grafo simple G de n vértices: si todo V' ⊆ V(G) con
|V'| ≥ ⌊n/2⌋ cumple 50·e(G[V']) > n², entonces G contiene un triángulo.

**Forma contrarrecíproca (la que se usa).** Para TODO n y TODO grafo G sin triángulos de n
vértices EXISTE V' con |V'| ≥ ⌊n/2⌋ y e(G[V']) ≤ n²/50. Como quitar vértices no agrega aristas,
equivale a que exista V' con |V'| = ⌊n/2⌋ EXACTO.

**Refutación.** Un único grafo sin triángulos finito en el que todo conjunto de ⌊n/2⌋ vértices
induce estrictamente más de n²/50 aristas.

## Cuantificadores y casos borde

* `2k+1 ≥ n` equivale a k ≥ ⌊n/2⌋ (n par: k ≥ n/2; n impar: k ≥ (n−1)/2). O sea: para n impar se
  redondea hacia ABAJO, lo que hace más fácil la forma contrarrecíproca que con ⌈n/2⌉ (erdosproblems dice
  "≥ n/2 vertices", que para n impar sería ⌈n/2⌉; probar la versión con ⌈n/2⌉ también probaría la
  oficial, pero no al revés). Un trabajo debe decir cuál usa.
* n = 0 y n = 1: V' = ∅ es admisible e induce 0 aristas; 0 > n² es falso; la hipótesis no se cumple y
  no hay nada que probar. Sin lectura trivial.
* La desigualdad de la conjetura es NO estricta del lado contrarrecíproco (≤ n²/50); la constante 1/50 es
  exacta (blow-up balanceado de C5 y de Petersen alcanzan 1/50 asintóticamente o exacto).
* La constante debe valer para todo n, sin término o(n²) y sin "n suficientemente grande". (Si se tuviera
  ≤ n²/50 + o(n²) para todo grafo, un blow-up balanceado daría la versión fraccionaria/ponderada
  exacta; el paso de la ponderada a la entera necesita un argumento de redondeo.)
* No alcanza con: una clase de grafos (homomorfos a un H fijo, con cierta densidad, regulares, con
  grado mínimo grande), una constante peor que 1/50 (la propia fuente trae 1/39 como variante
  RESUELTA), ni verificación hasta un n finito.

## Qué contaría como resultado parcial legítimo

Demostrar la forma contrarrecíproca para una clase infinita y explícita de grafos sin triángulos no cubierta por lo
conocido, con la constante 1/50 exacta, o mejorar la mejor constante general conocida.

Referencia del estado del arte en la misma fuente: variante `constant_39` (n²/39 para todo n), con
prueba formal enlazada en palomar-registry (PALOMAR-2026-12-04-000057).

---

## Agregado posterior (después de leer el borrador)

**Fe de erratas mía.** Arriba escribí que "probar la versión con ⌈n/2⌉ también probaría la oficial". La implicación es
correcta pero vacía: esa versión es FALSA. En C₅ cada 3 vértices inducen al menos 1 arista y 50·1 > 25. `PROBLEM.md` §4.2 lo dice bien.

**Comparación con el enunciado del autor** (`DRAFT_PROOF.md` §1). Usa ⌊n/2⌋, como la fuente en Lean; la desigualdad estricta y la
no estricta están del lado correcto; "al menos" y "exactamente" ⌊n/2⌋ son equivalentes por el motivo que da; n = 1 está cubierto y n = 0
queda excluido en forma explícita (es trivial). El Teorema 1 es un caso particular y el borrador lo dice: estado `PARTIAL`. No encontré un
debilitamiento oculto del enunciado.
