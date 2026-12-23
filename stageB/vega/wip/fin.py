"""fin.py LEAVES EMPTY PARTS OLDENG NEWENG SECONDS : apply the final texts (only after the verifier accepted)"""
import sys
R='/home/user/erdosexploration2/'; L,EM,PA,OE,NE,SEC=sys.argv[1:7]
def ed(f,reps):
    s=open(R+f).read()
    for a,b in reps:
        assert s.count(a)==1,(f,s.count(a),a[:70]); s=s.replace(a,b)
    open(R+f,'w').write(s)
def between(f,a,b,new):
    s=open(R+f).read(); assert s.count(a)==1 and s.count(b)==1,(f,a,b); i=s.index(a); j=s.index(b); assert i<j; open(R+f,'w').write(s[:i]+new+s[j:])
between('README.md','**Status (2026-12-22):**','## Verify everything',f'''**Status (2026-12-22):** partial result. The open problem itself is **not** solved. The first independent audit found no mathematical error and **rejected the novelty claims**; they are
corrected. Theorem A below was proved after that audit and waits for a new one.

> **Theorem A.** Every graph homomorphic to a Vega graph, of any index, has a sparse half: ⌊n/2⌋ vertices spanning at most n²/50 edges.

This answers yes to the question asked at the end of Bispo–Mendonça–Mota, arXiv:2612.17292. The case of index 2 was known (Left to Solve, 12 December 2026), and so was every
index under the condition that the minimum degree is greater than n/3 (Lin; Bispo, Mendonça and Mota). We found no earlier proof for index 3 or more without that condition; two repositories that could matter could not be opened (section 11 of the draft).

> **Theorem 1.** Let F be a triangle-free graph with at most 13 vertices, or the Clebsch graph (16 vertices). Every graph homomorphic to F has a sparse half.

**Much of Theorem 1 was already known.** The Clebsch graph is due to Reznikov (17 December 2026). Of the 41 core graphs with at most 13 vertices, we found no earlier proof for 26. See section 11 of the draft and
`stageB/prior_coverage.py`.

The statements, their relation to the problem, the proofs and the table of claims are in [`DRAFT_PROOF.md`](DRAFT_PROOF.md). Both proofs are computer-assisted.

''')
ed('README.md',[
 ('and verifies one exact certificate for each of them and for the Clebsch graph. The last\nline must be `EVERYTHING VERIFIED`. It takes about 1.5 minutes on 4 idle cores. The clone downloads about 170 MB.',
  f'and verifies one exact certificate for each of them and for the Clebsch graph. Then it tests the verifier for Theorem A on altered copies, verifies the certificate of Theorem A\n({L} leaves), and compares its formulas with random weighted words. The last\nline must be `EVERYTHING VERIFIED`. It takes about {SEC} on 4 idle cores. The clone downloads about 200 MB.'),
 ('question under attack now is the one posed at the end of Bispo–Mendonça–Mota,\narXiv:2612.17292: does every graph homomorphic to a Vega graph contain a sparse half?','question answered by Theorem A is the one posed at the end of Bispo–Mendonça–Mota,\narXiv:2612.17292: does every graph homomorphic to a Vega graph contain a sparse half?'),
 ('| `DRAFT_PROOF.md` | The result, its complete proof','| `DRAFT_PROOF.md` | The results, their complete proofs'),
 ('| `stageB/vega/` | Work in progress on Vega graphs of every index. It proves nothing yet |','| `stageB/vega/` | Theorem A: exact verifier, certificate, format description, search programs |'),
 ('| `stageB/checkpoints/vega3/` | Unfinished work on the Vega graph of index 3. It proves nothing yet and no claim uses it |','| `stageB/checkpoints/vega3/` | Unfinished direct attack on the Vega graph of index 3, superseded by Theorem A. It proves nothing and no claim uses it |')])
between('RESEARCH.md','- **Dónde estamos (2026-12-22):**','- **Sin terminar, no es parte del resultado:**',f'''- **Dónde estamos (2026-12-22):** probado el **Teorema A**: todo grafo homomorfo a un grafo de Vega, de cualquier índice y sin condición de grado, tiene una mitad rala. Responde que sí a la pregunta de BMM §6. Falta la auditoría de una sesión nueva. Es un parcial del #128: el problema sigue abierto.
- **Demostración:** `DRAFT_PROOF.md`. Teorema A en §10, con un certificado de {L} hojas en `stageB/vega/certificate/`. Teorema 1 (≤ 13 vértices y Clebsch) en §§5 a 9, con 42 certificados y 161.923 hojas en `stageB/certificates/`. `bash verify.sh` verifica todo, en unos {SEC.replace('minutes','minutos')} en 4 núcleos.
- **Historia:** la auditoría, ronda 1, rechazó la entrega anterior por novedad y tenía razón (`RESPUESTA_AUDITORIA.md`). Del Teorema 1 ya se conocían Clebsch (Reznikov, 17 dic 2026) y Vega de índice 2 (Left to Solve, 12 dic 2026); sin antecedente encontrado quedan 26 de los 41 núcleos (`python3 stageB/prior_coverage.py`). Después el usuario eligió atacar Vega para todo índice.
''')
ed('RESEARCH.md',[
 ('- **Sin terminar, no es parte del resultado:** Υ₃ (Vega de índice 3, 16 vértices), 137 de 400 subárboles. Ver §7.','- **Sin terminar, no es parte del resultado y ya no hace falta:** el ataque directo a Υ₃ (Vega de índice 3), 137 de 400 subárboles. El Teorema A lo cubre.'),
 ('| Corolario 3 (homomorfos a grafos sin triángulos y sin menor K₅) |',f'| **Teorema A**: todo grafo homomorfo a un grafo de Vega de cualquier índice tiene una mitad rala | [DEMOSTRADO], dada la fila siguiente | `DRAFT_PROOF.md` §10 |\n| Proposición 17: el certificado de {L} hojas es válido | [CERTIFICADO] | `stageB/vega/verify_vega.py` |\n| Corolario B: todo grafo sin triángulos con la propiedad D₄, y todo homomorfo a él, tiene una mitad rala | [CONDICIONAL] a Łuczak–Polcyn–Reiher, arXiv:2406.10745, Teorema 1.2 | `DRAFT_PROOF.md` §1 |\n| Corolario 3 (homomorfos a grafos sin triángulos y sin menor K₅) |')])
between('RESEARCH.md','1. **Υ₃** (Vega de índice 3','## 9. Vega para todo índice (en curso)',f'''1. **Auditoría del Teorema A** por una sesión nueva. Lo más delicado: Lemas 9 a 14 y 16 del borrador, y `stageB/vega/verify_vega.py`.
2. Formalizar en Lean. Hoy no hay nada en Lean. Lo más corto sería el Lema 9 (arcos) y el verificador.
3. Usar el Teorema A para la conjetura general: hace falta una razón para que un contraejemplo tenga estructura de Vega. No tengo esa razón; no hay nada probado ahí.
4. Los 91 núcleos de 14 vértices: mismo método que los de 13; costo sin medir.
5. El ataque directo a Υ₃ (`stageB/checkpoints/vega3/`) quedó superado: el Teorema A cubre el índice 3.

''')
ed('RESEARCH.md',[('## 9. Vega para todo índice (en curso)','## 9. Vega para todo índice (Teorema A)'),
 ('**Estado.** La reducción a un problema finito está probada abajo. El problema finito se está certificando por computadora. **Hasta que `stageB/vega/verify_vega.py` acepte un certificado completo, no hay teorema.**',
  f'**Estado.** Cerrado. La reducción a un problema finito está probada abajo y en el borrador, y `stageB/vega/verify_vega.py` acepta el certificado completo: {L} hojas en {PA} partes.'),
 ('`src/vegasearch.cpp` (formulación con pesos de aristas, rápido, cerró casi todo) y `src/vegalift.cpp` (grados promedio, más lento, necesario cerca del pentágono parejo).',f'`src/vegasearch.cpp` (formulación con pesos de aristas, rápido, cerró {OE} de las {PA} partes) y `src/vegalift.cpp` (grados promedio, más lento, necesario cerca del pentágono parejo; cerró las otras {NE}). Donde el máximo es exactamente 1/50 el paso final lo resuelve HiGHS (`src/hi3.py`), porque el método propio daba vueltas entre soluciones empatadas.')])
ed('RESEARCH.md',[('No busqué todavía antecedentes del lema en esta forma.','Busqué antecedentes del lema en esta forma y no encontré (`PROBLEM.md` §6 quater).'),
 ('| **BRECHA**, esperada en ese momento | Ver el estado en §9 |',f'| **BRECHA**, esperada en ese momento | Cerrada: el certificado tiene las {PA} partes y los dos verificadores lo aceptan completo. El revisor no vio esas 10 |')])
ed('stageB/vega/README.md',[('proof in its Section 10','proof in its Section 10'),
 ('`src/start_cells.txt` has the 263 starting cells.',f'`src/start_cells.txt` has the {PA} starting cells.'),
 ('closed 257 of them.',f'closed {OE} of them.'),
 ('closed the other 6; `src/exactify_lift.py` converts them.',f'closed the other {NE}; `src/exactify_lift.py` converts them. When the optimum of a cell is exactly 1/50, `src/hi3.py` (HiGHS) finds the last basis.')])
s=open(R+'RESPUESTA_AUDITORIA.md').read(); a='## Ronda 1\n'; assert s.count(a)==1
s=s.replace(a,f'''## Cambio posterior a la ronda 1: resultado nuevo

Después de aceptar los hallazgos, el usuario eligió atacar los grafos de Vega de todo índice. El resultado cambió, así que lo aviso acá:

| Qué | Antes | Ahora |
|---|---|---|
| Resultado principal | Teorema 1 (≤ 13 vértices y Clebsch), en gran parte conocido | **Teorema A**: todo grafo homomorfo a un grafo de Vega de cualquier índice tiene una mitad rala. El Teorema 1 sigue, sin cambios |
| Título y §1 de `DRAFT_PROOF.md` | solo Teorema 1 | Teorema A, Corolario B y Teorema 1 |
| Demostración nueva | — | `DRAFT_PROOF.md` §10, Lemas 8 a 16 y Proposición 17 |
| Certificado nuevo | — | `stageB/vega/certificate/`, {L} hojas; lo verifica `stageB/vega/verify_vega.py` |
| Numeración | §10 novedad, §11 limitaciones | §11 novedad, §12 limitaciones |
| Búsqueda de colisiones | `PROBLEM.md` §6 ter | repetida para el Teorema A en `PROBLEM.md` §6 quater |
| `verify.sh` | bloques A, B, C | agrega D (certificado de Vega y autotest) y E (prueba de las fórmulas) |

El Teorema A **no fue auditado todavía**. El estado sigue siendo `PARCIAL` respecto del Problema #128.

La ronda 1 citaba "§10" de `DRAFT_PROOF.md` para la novedad: hoy es la §11.

'''+a)
open(R+'RESPUESTA_AUDITORIA.md','w').write(s); print('ok')
