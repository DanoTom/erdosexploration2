# Etapa D: cortes angulares en grafos de Cayley abelianos (25 dic 2026)

**Qué se buscaba.** Una idea estructural nueva, no lineal, después de que las álgebras de banderas no bajaron la constante general (Etapa C).
**Qué salió.** Un lema elemental para una familia natural de grafos, una conjetura limpia de análisis de Fourier que lo completaría, y evidencia exacta a su favor.
Después atacamos la conjetura: casos demostrados, un cómputo exhaustivo en ℤ_p hasta p = 151 y una conjetura espectral más fuerte (segunda parte, abajo).
En la tercera parte fuimos por esa conjetura espectral (S). No la demostramos. Encontramos que los casos extremos para p chico son ciclotómicos,
probamos dos lemas parciales y certificamos C hasta p = 179. Lo que falta es una cota de concentración de Fourier que no está en la literatura que leímos.
En la cuarta parte vimos que el Lema Q es todo lo que dan los momentos, y que en el límite de p grande los extremales son pares de intervalos ±(α, 2α), no el tercio medio. También extendimos C hasta p = 181.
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
| Usar solo el autovalor mínimo (un armónico) | **No puede funcionar.** En los cubos de ℤ₁₃, T = 0.071 pero la mejor cota que se deduce del autovalor es 0.083 (`harm.py`). Hacen falta al menos los armónicos 1, 2 y 3 (con ellos: 0.0711). Igual prueba el caso d ≤ 0.1698, y en ℤ_p con p ≥ 43 parece alcanzar (segunda parte) |
| Leyes de D sobre redes de raíces A4, D4, A5, D5, como en las álgebras de banderas (`rs.py`, `flagrs.py`, `flag3.py`) | fuerzan un autovalor negativo, pero poco: con D5 y d = 0.32, ρ = −λ_min/d ≥ 0.60 a 0.65; haría falta 0.707. Los grupos reales pasan todos los controles |
| Tres armónicos con una variable auxiliar (`law.py`, `sdp.py`, `thr.py`) | sobreviven pseudo-leyes con T hasta 0.089 (d = 0.2) y 0.113 (d = 0.32). Los sistemas más ricos llegan a 10⁶ patrones: fuera de alcance |

**Falsas alarmas.** La primera búsqueda local, en punto flotante, sobreestimaba T: decía 0.105 para un conjunto con 0.057 exacto.
Se tiró y se rehízo con enteros, más un control independiente con fracciones. Con las redes de raíces, las curvas salían no monótonas
hasta imponer exactamente las relaciones forzadas, separando por signo de la clase.

**Si alguien sigue.** Ver el final de la segunda parte.

## Segunda parte: atacar la Conjetura C en ℤ_p (25 dic 2026)

**No la probamos.** Quedó así:

| Caso | Estado |
|---|---|
| d ≤ 0.1698 (o d ≥ 0.4709), en todo grupo abeliano | **[DEMOSTRADO]** Corolario E1 de `ANGULAR.md`, elemental, sin revisión externa |
| ℤ_p con p ≤ 151, cualquier densidad | **[CERTIFICADO]** búsqueda exhaustiva; cada primo lo confirman dos versiones del programa |
| ℤ_p con p ≥ 14000 y d ≥ 0.313 | **[CONDICIONAL]** a un teorema de Candela, González-Sánchez y Grynkiewicz que leímos solo en resumen |
| ℤ_p con p > 151 y 0.1698 < d < 0.313 | abierto |
| ℤ_p con 151 < p < 14000 y d ≥ 0.313 | abierto |

**Lema E y Corolario E1 [DEMOSTRADO].** El coseno c₀ + c₁cos 2πt, con c₁ = 0.4392 y c₀ = 1 − c₁, queda por encima de la carpa 1 − 2‖t‖.
Por eso T(χ) ≤ c₀d + c₁λ(χ), con λ el coeficiente de Fourier. Como D no tiene sumas, Σ_χ λ(χ)³ = 0, y con Parseval algún χ tiene λ(χ) ≤ −d²/(1 − d).
Juntando: min_χ T ≤ d(1 − c₁/(1 − d)), que es ≤ 2/25 si d ≤ 0.1698. Para #128 en grafos de Cayley abelianos, el rango trivial pasa de d ≤ 0.16 (mitad al azar) a d ≤ 0.1698.
`src/lemmaE.py` verifica las constantes y compara la desigualdad con todos los D simétricos sin sumas de 15 grupos chicos.

**Lema M [DEMOSTRADO] y Corolario M1 [CONDICIONAL].** Si un dilatado de D cae en el intervalo medio [|D|, p − |D|], entonces T ≤ α − 2.5α² + α/p, con α = |D|/p.
Candela, González-Sánchez y Grynkiewicz (arXiv:1909.07967, Teorema 3.5) dan ese dilatado si p ≥ 14000 y α ≥ 0.313, y entonces T ≤ 0.0682.
Ese enunciado lo conocemos por un resumen, no por el texto: hay que leerlo antes de usarlo. Deshouillers y Lev (arXiv:0705.4536, Teorema 1) prueban lo mismo con 0.318, para p "suficientemente grande", sin cota explícita.

**Cómputo exhaustivo [CERTIFICADO].** Ramificación y poda en aritmética entera (`src/bb.cpp`, `bb2.cpp`, `bb3.cpp`) sobre los D con 1 ∈ D.
Alcanza con esos, porque T no cambia al dilatar. Máximo exacto de min_χ T en ℤ_p (`results/zp_exact_max.txt`):

| p | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | 37 | 41 | 43 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| máx | 0.0800 | 0.0408 | 0.0661 | 0.0710 | 0.0623 | 0.0609 | 0.0605 | 0.0666 | 0.0583 | 0.0628 | 0.0750 | 0.0606 |

| p | 47 | 53 | 59 | 61 | 67 | 71 | 73 | 79 | 83 | 89 | 97 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| máx | 0.0616 | 0.0641 | 0.0649 | 0.0650 | 0.0619 | 0.0655 | 0.0653 | 0.0615 | 0.0659 | 0.0631 | 0.0621 |

| p | 101 | 103 | 107 | 109 | 113 | 127 | 131 |
|---|---|---|---|---|---|---|---|
| máx | 0.0702 | 0.0635 | 0.0613 | 0.0625 | 0.0633 | 0.0614 | 0.0618 |

Para 137 ≤ p ≤ 151 el programa demuestra que ningún D pasa 2/25 (`results/zp_threshold_137_151.txt`). El 101 es el de los residuos quínticos.
Controles: las tres versiones dan los mismos máximos, y coinciden con la enumeración independiente `enumx` en los 72 grupos de orden ≤ 44 y en ℤ_p con p ≤ 61 (`results/zp_crosschecks.txt`).
Las cotas de la poda usan |D| ≤ (p + 1)/3 (Cauchy–Davenport) y que, en cualquier dilatado, D ∩ [1, w] es un conjunto de enteros sin sumas, con a lo sumo ⌈w/2⌉ elementos.

**Un armónico suele alcanzar [NUMÉRICO].** Para todo primo p ≤ 131 salvo 5, 13, 29 y 41, todo D tiene un χ con c₀d + c₁λ(χ) ≤ 2/25 (el máximo es 0.0773, en p = 101).
O sea, ahí C sale solo del coeficiente de Fourier más negativo (`src/bbk.cpp`, `results/zp_one_harmonic.txt`). Una búsqueda local para 211 ≤ p ≤ 1009 no pasó de 0.0701.

**Conjetura S [CONJETURA].** Para todo primo p ≥ 43 y todo D simétrico sin sumas en ℤ_p, c₀d + c₁λ_min ≤ 2/25.
La misma desigualdad falla en ℤ₅, ℤ₁₃, ℤ₂₉, ℤ₄₁ y en Clebsch (0.0929), así que una prueba tiene que usar la aritmética de ℤ_p: Cauchy–Davenport o algo parecido.
Con ρ = −λ_min/d, S pide ρ ≥ (c₀ − 0.08/d)/c₁: 0.37 en d = 0.2, 0.55 en d = 0.25, 0.67 en d = 0.3. Lo elemental da solo ρ ≥ d/(1 − d), y la energía aditiva da lo mismo.
Sumar la identidad Σ_{χ≠1} λ(χ)λ(2χ) = −d² (vale porque D ∩ 2D = ∅) tampoco alcanza [DEMOSTRADO, cuenta explícita]: hay pseudo-espectros que cumplen las tres identidades con ρ = 0.27 en d = 0.2 y 0.40 en d = 0.25 (`src/lemmaE.py`).

**Forma de los peores conjuntos [NUMÉRICO].** No tienen una sola forma. En su mejor dilatado, tomando como bloque un tramo sin huecos de más de 3 (`results/zp_local_search.txt`, `src/shape.py`):

| p | d | min_χ T | parte positiva del mejor dilatado, en unidades de p |
|---|---|---|---|
| 113 | 0.212 | 0.0633 | un par en 0.035, y bloques entre 0.239 y 0.487 |
| 131 | 0.214 | 0.0618 | un par en 0.107, y bloques entre 0.244 y 0.473 |
| 211 | 0.199 | 0.0606 | cuatro pares entre 0.076 y 0.161, y bloques entre 0.332 y 0.498 |
| 307 | 0.261 | 0.0592 | un solo bloque, de 0.261 a 0.498 |
| 701 | 0.262 | 0.0576 | un solo bloque, de 0.262 a 0.499 |
| 1009 | 0.226 | 0.0567 | tres bloques: [0.194, 0.224], [0.358, 0.388], [0.449, 0.500] |

Para p ≥ 211 son búsquedas locales, así que son cotas inferiores del máximo. Dan 1/18 + c/p con c entre 1.06 y 1.47.
**Pregunta [CONJETURA]:** ¿el máximo en ℤ_p tiende a 1/18, el valor del tercio medio? La heurística: para p grande, el objeto límite vive en toros,
donde no hay torsión de orden 5 y por lo tanto no hay pentágono. Eso explicaría por qué ℤ_p queda tan lejos de 2/25.
**Respuesta (cuarta parte):** no. Los pares ±[u, 2u − 1] con u ≈ p/√60 superan 1/18 + 0.0029 en todo primo 1000 < p ≤ 2000 y se acercan a 5/6 − √15/5 ≈ 0.0587.

**Si alguien sigue.** El hueco 0.1698 < d < 0.313 es justo donde no se conoce la estructura de los conjuntos sin sumas en ℤ_p:
Deshouillers y Lev escriben que achicar bastante el hueco entre 0.2 y 0.318 "seems to be a rather non-trivial and exciting problem". Pero C pide mucho menos que estructura:
solo que algún dilatado deje a D lejos del 0 en promedio. Dos caminos: (1) probar S con una cota inferior para ρ que use Cauchy–Davenport;
(2) mostrar que para p grande alcanza con sumas finitas de armónicos y estudiar el problema límite en toros.
La tercera parte, abajo, siguió el camino (1).

## Tercera parte: ir por la Conjetura S (25 dic 2026)

Notación: ρ = −λ_min/d. La Conjetura S vale para D exactamente cuando ρ ≥ ρ_req(d) = (c₀ − 0.08/d)/c₁.
El Corolario E1 da ρ ≥ d/(1 − d), y S pide hasta 1.64 veces eso (en d ≈ 0.25). Todo se reduce a cuán negativo tiene que ser el coeficiente de Fourier más negativo.

| Resultado | Estado |
|---|---|
| Lema P: los coeficientes positivos de un D sin sumas están acotados, Σ_{s∈D} cos(2πrs/p) ≤ sin(2πk/p)/sin(2π/p) | [DEMOSTRADO], óptimo |
| Lema Q: si \|D + D\| es chico, vale S (por ejemplo \|D + D\| ≤ 2.91\|D\| en d = 0.2) | [DEMOSTRADO], casi vacío para d ≥ 0.255 |
| Cómputo R: todos los D maximales en ℤ_p para 20 primos hasta 113 (548 683 conjuntos) | [CERTIFICADO] los máximos, [NUMÉRICO] los patrones |
| Observación Y: los extremales para p chico son ciclotómicos | [CERTIFICADO] las igualdades |
| Lema Y (Weil): si D no tiene sumas y es unión de coclases de H ≤ ℤ_p^*, entonces \|H\| < √p (1 − d)/d | [DEMOSTRADO] |
| La ventana no ayuda: E1 más el hecho de ventana sube el umbral solo de 0.1698 a ≈ 0.176 | [NUMÉRICO], descartado |
| Conjetura C en ℤ_p para todo p ≤ 181 | [CERTIFICADO]; hasta 173 con dos versiones del programa (181 y el cruce de 173 son de la cuarta parte) |
| Conjetura S para p > 181 y 0.1698 < d < 0.313 | sigue abierta |

**Lema P [DEMOSTRADO].** En cualquier dilatado, D ∩ [1, (p − 1)/2] es un conjunto de enteros sin sumas, así que su i-ésimo elemento es ≥ 2i − 1.
Como el coseno decrece, Σ_{s∈D} cos(2πs/p) es a lo sumo lo que da {±1, ±3, …, ±(k − 1)}, que vale sin(2πk/p)/sin(2π/p).
Ese conjunto no tiene sumas para todo k par ≤ (p + 1)/3, así que la cota es exacta. En d = 0.2 da λ < 0.76d.

**Lema Q [DEMOSTRADO].** Usa Parseval, la identidad cúbica, el Lema P y la energía aditiva (≥ k⁴/|D + D| por Cauchy–Schwarz).
Prueba S cuando el doblaje σ = |D + D|/|D| es chico: σ ≤ 4.87, 3.29, 2.91, 2.43, 2.04 en d = 0.17, 0.19, 0.2, 0.22, 0.25 (redondeado hacia abajo, p ≥ 43).
Para d ≥ 0.255 el umbral baja de 2, y Cauchy–Davenport da σ ≥ 2 − 1/k, así que ahí casi no cubre nada. Y no sirve justo para los conjuntos **completos** (D ∪ (D + D) = ℤ_p), que tienen el σ más grande posible, (1 − d)/d.

**Cómputo R [CERTIFICADO / NUMÉRICO].** `src/zpstats.cpp` lista todos los D maximales con 1 ∈ D para p = 13, 29, 41 y los 17 primos entre 43 y 113.
Alcanza con los maximales porque T crece con D. Resumen en `results/zp_maximal_profile.txt` (`src/profile.py`):
- El máximo de min_χ T coincide con el cómputo exhaustivo en los 20 primos: tercer control independiente.
- En cada uno de esos primos, tanto min_χ T como c₀d + c₁λ_min alcanzan su máximo en un conjunto **completo**.
  Entre los maximales no completos, min_χ T ≤ 0.0613, y c₀d + c₁λ_min ≤ 0.0710 si d ≥ 0.17.
- Ningún conjunto viola los Lemas P y Q.
- El ρ real está muy por encima de lo demostrable: ρ ≥ 1.96d siempre, y ρ ≥ 2.28d sin los residuos quínticos de ℤ₁₀₁. Es al menos 1.57 veces la cota de E1.
  La holgura ρ − ρ_req tiene mediana 0.28. La mínima es 0.031 (residuos quínticos, d = 0.198), y la siguiente 0.041 (p = 59).

| d | 0.17–0.19 | 0.19–0.21 | 0.21–0.23 | 0.23–0.25 | 0.25–0.27 | 0.27–0.29 | 0.29–0.31 | 0.31–0.34 |
|---|---|---|---|---|---|---|---|---|
| ρ mínimo encontrado (59 ≤ p ≤ 113) | 0.432 | 0.388 | 0.501 | 0.550 | 0.638 | 0.681 | 0.773 | 0.817 |
| ρ_req en los bordes | 0.205–0.318 | 0.318–0.409 | 0.409–0.485 | 0.485–0.548 | 0.548–0.602 | 0.602–0.648 | 0.648–0.689 | 0.689–0.741 |
| d/(1 − d), lo que da E1 | 0.205 | 0.235 | 0.266 | 0.299 | 0.333 | 0.370 | 0.408 | 0.449 |

**Qué hay en la literatura.** Leímos las secciones 2 y 3 de Deshouillers y Lev (arXiv:0705.4536) en su versión HTML.
Su coeficiente grande sale de las mismas dos identidades (Parseval y la cúbica): el "standard argument" da max |Â(z)| > α²p/(1 − α), lo mismo que E1.
Su Lema 1 agrega un efecto de discretitud (un espectro plano necesitaría un número no entero de coeficientes iguales), que en α = 0.318 sube la cota de 0.148p a 0.152p.
Después la rectificación de Lev convierte el coeficiente en un semicírculo con muchos elementos. Para 0.17 < d < 0.313 no conocemos nada más fuerte.
Así que S, en ese rango, es un enunciado nuevo de concentración de Fourier: el coeficiente más negativo tiene que ser entre 1.46 y 1.64 veces la cota cúbica.

**La ventana no ayuda [NUMÉRICO].** Tomar el carácter de E1 y sumar el hecho de ventana es un programa lineal (`src/winlp.py`).
Sube el umbral de E1 solo hasta ≈ 0.176 (0.1764 en p = 1009). En p = 157 y 307 no agrega ningún tamaño de D, y en 211 y 401 agrega uno.

**Observación Y: los extremales para p chico son ciclotómicos [CERTIFICADO las igualdades].** Sea H un subgrupo de ℤ_p^* con |H| ≥ 3, y D una unión de coclases de H.
Entonces T y λ son constantes en las coclases de H, y el mínimo sobre χ se toma sobre pocas clases. `src/cyc2.c` lista todos los D simétricos sin sumas de esa forma
con índice ≤ 48, decidiendo la ausencia de sumas con números ciclotómicos (`results/zp_cyclotomic.txt`, revisado por fuerza bruta con `src/cyc_recheck.py`).
- El máximo exacto de min_χ T en ℤ_p lo alcanza un conjunto ciclotómico en p = 13, 29, 41, 71, 73, 97, 101 y 113, con |H| = 4, 4, 10, 14, 4, 4, 20 y 8.
- Los cuatro primos donde un armónico no alcanza son todos ciclotómicos:
  - p = 5: el pentágono (ahí H = {±1}, el caso trivial).
  - p = 13: los residuos cúbicos.
  - p = 29: dos coclases del subgrupo de orden 4.
  - p = 41: una coclase de los residuos cuárticos.
  También lo es el récord 0.0773, los residuos quínticos de ℤ₁₀₁.
- Para 151 < p ≤ 2000 (índice ≤ 48) los récords ciclotómicos bajan. Lo más alto es min_χ T = 0.0644 y c₀d + c₁λ_min = 0.0720, ambos de los residuos sextos en p = 277 (d = 1/6).
  Con d ≥ 0.17 hay solo hasta p = 281, y después de p = 929 no hay ninguno con d ≥ 0.12.
- Esto corrige dos notas de la segunda parte. La búsqueda local no había pasado de 0.0701 en seis primos entre 211 y 1009, pero los residuos sextos dan 0.0720 en p = 277.
  Y en la Pregunta, 1/18 + c/p llega a c = 2.44 (p = 277) y 2.65 (p = 313), no solo 1.06–1.47. Los dos tienen d = 1/6, donde E1 ya alcanza.

**Lema Y (Weil) [DEMOSTRADO].** Los períodos de Gauss de H tienen módulo < √p, así que los coeficientes de una unión de m coclases son < m√p.
Con la identidad cúbica, si D no tiene sumas entonces |H| < √p (1 − d)/d. Para d ≥ 0.17 eso es |H| < 4.9√p:
la estructura multiplicativa en un conjunto sin sumas denso solo puede venir de subgrupos de orden O(√p). Es una cota de sanidad; los récords desaparecen mucho antes.

**Cómputo exhaustivo extendido [CERTIFICADO].** La Conjetura C vale en ℤ_p para todo primo p ≤ 179.
Para p = 157, 163 y 167, `bb3 -u -w` y `bb2 -u` prueban los dos que ningún D pasa floor(0.08p²)/p². Para p = 173 y 179 lo prueba `bb3` (41 y 69 millones de nodos); la corrida de `bb2` para 173 terminó en la cuarta parte (86 millones), y `bb3` probó también p = 181 (85 millones) (`results/zp_threshold_157_plus.txt`).

**Dónde queda S.** Hay tres regímenes:
- Para p chico, los extremales son multiplicativos, y todas las fallas del armónico único en ℤ_p son ciclotómicas.
- Para p intermedio, los peores son conjuntos completos, y para 43 ≤ p ≤ 113 todos los maximales cumplen S con holgura en ρ de al menos 0.031.
- Para p grande, las búsquedas locales y la caída de los récords ciclotómicos apuntan, como heurística, a conjuntos aditivos (tipo Bohr). La cuarta parte identifica los de rango uno: pares de intervalos ±(α, 2α), no el tercio medio.

Demostrar S, o C, para p > 181 y 0.1698 < d < 0.313 necesita un teorema de concentración de Fourier para conjuntos sin sumas en ℤ_p que no está en lo que leímos.
Ese teorema tiene que usar la aritmética de ℤ_p, porque las mismas desigualdades fallan en ℤ₂⁴ (Clebsch).
**Si alguien sigue:** (a) probar que un conjunto completo sin sumas en ℤ_p tiene ρ ≥ ρ_req(d), usando D + D = ℤ_p ∖ D;
(b) separar en un argumento "multiplicativo o aditivo" (Weil para lo primero, rectificación de Lev para lo segundo);
(c) seguir certificando primos: el tiempo crece ×1.09 por unidad de p (p = 167: 25 millones de nodos).
La cuarta parte, abajo, siguió (a).

## Cuarta parte: los conjuntos completos y el círculo (25 dic 2026)

La tercera parte dejó a la vista que los conjuntos que más se acercan a romper C y S son **completos**: D + D = ℤ_p ∖ D.
Acá preguntamos por qué, y cómo son esos conjuntos cuando p es grande.

| Resultado | Estado |
|---|---|
| El Lema Q es exactamente lo que dan d, Σλ², Σλ³, Σλ⁴ y una cota de λ_max: nada que use solo esos números prueba más | [DEMOSTRADO] |
| Con la energía y el λ_max verdaderos, el Lema Q prueba S para todos los 289 304 maximales incompletos, pero no para 1469 de los 250 517 completos | [CERTIFICADO] sobre los conjuntos del Cómputo R |
| En cada franja de densidad, el D de menor energía es completo | [CERTIFICADO] sobre esos conjuntos |
| En el círculo, con celdas hasta N = 181, el mejor conjunto sin sumas es siempre **un solo par de intervalos** | [CERTIFICADO] para la discretización |
| R* = ±(1/√60, 2/√60) ⊂ 𝕋 tiene min_m T = 5/6 − √15/5 ≈ 0.058737 > 1/18 | [DEMOSTRADO] |
| En ℤ_p, ±[u, 2u − 1] con u ≈ p/√60 tiene min_χ T > 1/18 para todo primo 100 < p ≤ 2000 | [CERTIFICADO] primo por primo |
| El máximo de min_χ T en ℤ_p **no** tiende a 1/18 | respondido para los primos probados; el límite ≥ 0.0587 es [CONJETURA] |
| Conjetura K: en el círculo, ningún D sin sumas pasa 5/6 − √15/5 | [CONJETURA] |
| Conjetura C en ℤ_p para todo p ≤ 181 (con las dos versiones del programa hasta 173) | [CERTIFICADO] |

**Lema Q en una línea [DEMOSTRADO].** Con M ≥ λ_max y L = −λ_min, cada término de Σ_{r≠0} λ(r)²(M − λ(r))(λ(r) + L) es ≥ 0.
Desarrollando con Parseval, la identidad cúbica y a = Σ_{r≠0} λ⁴ sale a ≤ MLd(1 − d) − (M − L)d³, que es el Lema Q.
Y es óptimo: la medida ν = Σ λ(r)² δ_{λ(r)} vive en [−L, M], y cualquier par (media, segundo momento) que cumpla esa desigualdad lo realiza una medida de dos átomos.
Así que ningún argumento que use solo esos cuatro números da más.

**Cómputo Q: la barrera de cuatro momentos [CERTIFICADO].** `fourmoment.py` aplica el Lema Q a cada maximal del Cómputo R (p ≥ 43, d ≥ 0.17) con su energía y su λ_max verdaderos.
- Los 289 304 incompletos salen todos (margen mínimo 0.0002).
- De los 250 517 completos quedan afuera 1469, aunque cumplen S (L − ρ_req·d ≥ 0.0098). Tienen 0.214 ≤ d ≤ 0.298.
- Son entre 18 y 134 por primo, mientras que los completos pasan de 41 (p = 43) a 76 865 (p = 113).
- En cada franja de densidad el conjunto de menor energía E/|D|³ es completo: espectro más plano, justo lo que S prohíbe.

La completitud casi no agrega nada del lado de Fourier: dice 1_D ∗ 1_D ≥ 1 fuera de D, donde el promedio es d²p/(1 − d), unos 0.05p.
Solo puede pesar en los bordes de D + D, y eso es información de posiciones, no de momentos [heurístico].
El peor caso, p = 59 y |D| = 14, en su mejor dilatado es {8, 20, 21, 22, 23, 26, 27}: un bloque cerca de p/2 y un "satélite" en 8 que le saca 24, 25, 28 y 29.

**El círculo.** Si R ⊂ 𝕋 es simétrico y sin sumas, {x ∈ ℤ_p : x/p ∈ R} también lo es, en todo ℤ_p [DEMOSTRADO]. Son los objetos límite de rango uno.
`torus.cpp` enumera todos los conjuntos maximales sin sumas hechos de N celdas (N impar, la celda c es el intervalo abierto ((c − 1/2)/N, (c + 1/2)/N)).
Para N = 31 a 181 (de 17 a 1 881 989 conjuntos maximales), el que tiene mayor min T es siempre un solo par de intervalos.
A veces es un dilatado del tercio medio y a veces ±(α, ≈2α) con α ≈ 0.13. Con 0.17 ≤ μ < 0.31, el rango abierto de S, el mayor S es a lo sumo 0.0665.

**Proposición K [DEMOSTRADO].** R* = ±(1/√60, 2/√60) es sin sumas y completo, de medida 1/√15 ≈ 0.258, y su min_m T vale **5/6 − √15/5 ≈ 0.058737**, más que 1/18 ≈ 0.055556.
*Prueba.* R_α = ±(α, 2α) no tiene sumas si α ≤ 1/6 y es completo si α ≥ 1/8. En ese rango T(1) = 2α − 6α², T(2) = 20α² − 6α + 1/2 y T(3) = 30α² − 6α + 1/3.
T(2) y T(3) se igualan en α² = 1/60. Para m ≥ 4, la serie de Fourier de 1 − 2‖t‖ y |λ(n)| ≤ 2/(πn) dan T(m) ≥ α − 7ζ(3)/(π³m) ≥ 0.0612. ∎
En la misma familia, S llega a 0.0679 (α ≈ 0.129), contra 0.0658 del tercio medio [NUMÉRICO].

**Corolario K en ℤ_p [CERTIFICADO].** Para cada primo 100 < p ≤ 2000, uno de los tres conjuntos ±[u, 2u − 1] con u = round(p/√60) + {−1, 0, 1} no tiene sumas y tiene min_χ T > 1/18, contando todos los caracteres.
- El margen es ≥ 0.0005, y ≥ 0.0029 para p > 1000.
- En p = 5003, 10007 y 20011 da 0.05871, 0.05872 y 0.05874.
- El mínimo cae siempre en r = 2 o r = 3, como en el círculo.
- Nunca supera los máximos exactos del Cómputo Z, y para p = 11, 13, 17, 19, 23 y 43 es el óptimo.

Esto responde la Pregunta de la segunda parte: el máximo **no** es 1/18 + O(1/p). Esperamos que tienda a por lo menos 5/6 − √15/5, pero esa cota para todo p grande es [CONJETURA]: falta escribir el error para los caracteres de cualquier tamaño.

**Dónde queda.** En el límite de rango uno, los extremales de C y de S son pares de intervalos completos, con min T → 0.0587 y S ≈ 0.068: márgenes de 0.021 y 0.012 bajo 2/25.
Los ciclotómicos de p chico y los satélites de p intermedio son efectos de p finito. Los conjuntos de Bohr de rango ≥ 2 (sin sumas en 𝕋^m) no están cubiertos.
Probamos una búsqueda local en 𝕋², pero en el círculo esa misma búsqueda erraba el óptimo exacto por 0.01, así que no reportamos nada para m ≥ 2.

**Si alguien sigue:** (a) demostrar la Conjetura K en el círculo; tiene la forma de un problema de optimización sobre uniones de intervalos;
(b) escribir el error en ℤ_p para el par de intervalos, lo que daría liminf max min T ≥ 5/6 − √15/5;
(c) estudiar 𝕋² con una herramienta exacta, porque ahí puede aparecer algo que no sea un par de intervalos.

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
Segunda parte, también desde `stageD/src`:
```bash
python3 lemmaE.py
```
```bash
g++ -O3 -march=native -o bb3 bb3.cpp && ./bb3 -u -w 101 && ./bb3 -u -w -g 2/25 -s 300 137
```
```bash
g++ -O3 -march=native -o bbk bbk.cpp && ./bbk -u 101
```
```bash
g++ -O3 -march=native -o ls2 ls2.cpp && ./ls2 0.3334 50 7 211 | python3 recheck_zp.py
```
Tercera parte, también desde `stageD/src`:
```bash
g++ -O3 -march=native -o zpstats zpstats.cpp && mkdir -p st && for p in 13 29 41 43 47 53 59 61 67 71 73 79 83 89 97 101 103 107 109 113; do ./zpstats $p > st/st_$p.txt; done && python3 profile.py st ../results/zp_exact_max.txt
```
```bash
gcc -O2 -o cyc2 cyc2.c -lm && ./cyc2 5 151 48 0.0 && python3 cyc_recheck.py
```
```bash
./bb3 -u -w -g 2/25 -s 3300 167 && g++ -O3 -march=native -o bb2 bb2.cpp && ./bb2 -u -g 2/25 -s 7000 167
```
Cuarta parte, también desde `stageD/src` (el primero usa la carpeta `st` de la tercera parte):
```bash
python3 fourmoment.py st
```
```bash
g++ -O3 -march=native -o torus torus.cpp && for N in 31 45 61 75 91 105 121 127 151 181; do ./torus $N; done
```
```bash
python3 rstar.py && gcc -O2 -o intervalpair intervalpair.c -lm && ./intervalpair 100 2000
```
Las salidas guardadas están en `results/`.
