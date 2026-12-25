# Etapa D: cortes angulares en grafos de Cayley abelianos (25 dic 2026)

**Qué se buscaba.** Una idea estructural nueva, no lineal, después de que las álgebras de banderas no bajaron la constante general (Etapa C).
**Qué salió.** Un lema elemental para una familia natural de grafos, una conjetura limpia de análisis de Fourier que lo completaría, y evidencia exacta a su favor.
**No hay ninguna cota nueva para el problema general.**

## La idea

En un grafo de Cayley G = Cay(Γ, D) sobre un grupo abeliano, cada carácter χ manda los vértices a un círculo. Una mitad "angular" toma
los vértices cuya fase cae en un semicírculo. Dos vértices x y x+s caen juntos con probabilidad 1/2 − ‖χ(s)‖, que depende solo de s.
Así el costo de la mitad es una función **no lineal** (en forma de carpa) de las fases χ(s), y no solo de un autovalor.

**Lema W [DEMOSTRADO]** (`ANGULAR.md`). Para todo carácter no trivial χ, G tiene ⌊n/2⌋ vértices con a lo sumo n²·T(χ)/4 aristas, donde
T(χ) = (1/n) Σ_{s∈D} (1 − 2‖χ(s)‖). La prueba gira ventanas discretas (en orden impar, media clase en el borde), así que no hay error de redondeo.
Es elemental, sin revisión externa. No encontré antecedentes en dos búsquedas, pero la idea es natural y puede estar en otro lado.

**Conjetura C [CONJETURA].** Para todo conjunto simétrico sin sumas D en un grupo abeliano finito, algún χ tiene T(χ) ≤ 2/25.
Con el Lema W, implicaría la conjetura de Erdős para **todo grafo de Cayley sin triángulos sobre un grupo abeliano** (circulantes, Clebsch, Andrásfai, Möbius, …).
Solo hace falta la franja de densidad 4/25 < d ≤ 1/3: abajo alcanza una mitad al azar, y arriba el grafo tiene grado mínimo > n/3,
caso probado por Bispo, Mendonça y Mota (arXiv:2612.17292) [CONDICIONAL a ese preprint].
La igualdad se da en el pentágono inflado (D = preimagen de {2,3} ⊂ ℤ₅), que es el caso extremo conocido.

## Evidencia [NUMÉRICO, aritmética exacta]

| Prueba | Resultado |
|---|---|
| **Todos** los 72 grupos abelianos de orden 2 a 44, todos los D maximales (`enumx.cpp`; basta con los maximales porque T crece con D) | máx de min_χ T = **2/25** exacto, solo en los 12 grupos de orden múltiplo de 5. En ℤ₅, ℤ₁₀, ℤ₁₅, ℤ₅², ℤ₂×ℤ₁₀ esos conjuntos son exactamente preimágenes del pentágono (`c5chk.py`) |
| Segundo valor más alto en esos 72 grupos | 126/1681 ≈ **0.07495** (residuos cuárticos en ℤ₄₁). Margen de 0.005 |
| Búsqueda local exacta en 66 grupos más, hasta orden 199 (`ls2.cpp`, revisada con fracciones por `chk.py` hasta orden 140) | nada pasa de 2/25; los que llegan a 2/25 están en grupos de orden múltiplo de 5, y fuera de ellos lo más alto es 0.07101 |
| Uniones de clases ciclotómicas en 𝔽_q, q < 800, con densidad entre 0.16 y 1/3 (`cyc.py`) | máximo 0.07496 (q = 41), después 0.07101 (q = 13) y 0.07019 (q = 101) |
| El lema contra fuerza bruta (`lemcheck.py`) | en C5, cubos de ℤ₁₃, Clebsch, ℤ₁₉, ℤ₂₁ y ℤ₄²: las ventanas pesan 1/2 exacto y cuestan ≤ T/4 para cada carácter. En Clebsch y ℤ₄² la mejor mitad tiene exactamente el costo del lema |

## Lo que no alcanzó para probar la conjetura C [NUMÉRICO]

| Intento | Resultado |
|---|---|
| Usar solo el autovalor mínimo (un armónico) | **No puede funcionar.** En los cubos de ℤ₁₃, T = 0.071 pero la mejor cota que se deduce del autovalor es 0.083 (`harm.py`). Hacen falta al menos los armónicos 1, 2 y 3 (con ellos: 0.0711) |
| Leyes de D sobre redes de raíces A4, D4, A5, D5, como en las álgebras de banderas (`rs.py`, `flagrs.py`, `flag3.py`) | fuerzan un autovalor negativo, pero poco: con D5 y d = 0.32, ρ = −λ_min/d ≥ 0.60 a 0.65; haría falta 0.707. Los grupos reales pasan todos los controles |
| Tres armónicos con una variable auxiliar (`law.py`, `sdp.py`, `thr.py`) | sobreviven pseudo-leyes con T hasta 0.089 (d = 0.2) y 0.113 (d = 0.32). Los sistemas más ricos llegan a 10⁶ patrones: fuera de alcance |

**Falsas alarmas.** La primera búsqueda local, en punto flotante, sobreestimaba T: decía 0.105 para un conjunto con 0.057 exacto.
Se tiró y se rehízo con enteros, más un control independiente con fracciones. Con las redes de raíces, las curvas salían no monótonas
hasta imponer exactamente las relaciones forzadas, separando por signo de la clase.

**Si alguien sigue.** Probar C primero en ℤ_p. Los casos más ajustados (pentágono, clases ciclotómicas) sugieren combinar el coeficiente
de Fourier más negativo con un control de λ(3χ); la observación final de `ANGULAR.md` ya cubre los D dentro de un tercio medio dilatado.

## Cómo repetirlo

Desde `stageD/src`, con `numpy`, `scipy` (y `clarabel` para los intentos de prueba):
```bash
g++ -O3 -march=native -o enumx enumx.cpp && python3 gen_groups.py 44 | xargs -P4 -I{} sh -c './enumx {}' > enum.txt
```
```bash
python3 lemcheck.py
```
```bash
g++ -O3 -march=native -o ls2 ls2.cpp && ./ls2 0.3334 10 7 41 | python3 chk.py
```
Las salidas guardadas están en `results/`.
