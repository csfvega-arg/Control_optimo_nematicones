# Respuesta a la revisión de v1 (`revision/revision_v1.md`)

Versión que responde: **v2** (`articulo/articulo_v2.pdf`, `articulo/articulo_v2_limpio.pdf`).
Convención: cada observación lleva ACEPTADA (qué se hizo y dónde) o RECHAZADA (argumento). Las referencias a
secciones, tablas y observaciones del artículo usan la numeración de v2. Los cambios de texto siguen la
convención de azul (todo lo que no es traducción del borrador original está en azul).

Resumen: **25 observaciones, 25 aceptadas** (ninguna rechazada). Las observaciones C1–C18 del informe de código
están cubiertas por las O correspondientes (se indica entre paréntesis).

## Observaciones mayores

**O1 (C2, C3) — Evidencia numérica del Teorema 4.4 débil o tautológica.** ACEPTADA.
La evidencia débil se retiró del artículo (columnas de pendientes de la tabla de contactos, frase sobre ∫g con
"incertidumbre 0.4", tabla de la pendiente de la última celda) y se reemplazó por pruebas implementadas en
`articulo/codigo/experiments/exp_09_regularidad.py` (salida en `resultados/exp_09_regularidad/`, tablas
`tablas/e9_*.tex` y versión corta `tablas/art_regularity.tex`, `tablas/art_free_slope.tex`). No se cita ni se
importa nada de `revision/`.
- (a) **C¹ en el contacto** (§7.6, Tabla "Behavior at the free boundaries under refinement"): casos (a) y (b)
  con n_c = 100, 200, 400; en cada extremo de un intervalo de contacto se ajusta una recta a las pendientes de las
  tres celdas adyacentes del lado inactivo y se informa la posición de su cero (en celdas, respecto del primer
  nodo de contacto) y su valor en ese nodo. Resultado: el cero queda a ≤ 0.47 celdas en los 17 extremos
  disponibles; el valor ajustado en el nodo baja de 8.4 a 1.3 en (a) (con |q̇| ≈ 40 en las capas) y de 0.14 a
  0.02 en (b). **No es monótono extremo por extremo** (en (a): 8.4/6.8 → 0.93/2.3 → 1.26/1.33) y un extremo de
  (b) solo admite el ajuste en las dos mallas finas (0.72 → 0.18): el texto lo dice.
- (b) **∫g en el intervalo inactivo interior** del caso (b): +0.084, −0.100, −0.004 para n_c = 100, 200, 400,
  frente a la resolución Δ(|g_l|+|g_r|) = 0.74, 0.38, 0.19 y a ∫|g| ≈ 2.7 (misma tabla). Coincide con los
  valores del revisor.
- (c) **Condición natural** (§7.8, Tabla "Derivative … at z = ζ, extrapolated …"): el texto dice ahora
  explícitamente que la pendiente de la última celda **no** es una prueba (vale Δg(ζ)/2 por construcción del
  sistema discreto). En su lugar se extrapola q̇ a z = ζ desde las cuatro celdas anteriores a la última (ajuste
  lineal y cuadrático, sin usar g ni la última celda), para extremo libre y, como control, para extremo fijo
  del mismo problema. Libre: −1.3·10⁻³ → −3.1·10⁻⁴ → −7.7·10⁻⁵ (gemelo, lineal; razón ≈ 4) y
  3.5·10⁻⁵ → 1.2·10⁻⁶ (cuadrático); fijo: +1.08 y −2.99, del tamaño de max|q̇|: el test discrimina.
- **Redacción:** en los tres casos el texto dice "consistent with"; §7.6 agrega que tres mallas no son un
  estudio de convergencia, pero que la prueba detectaría una discontinuidad de q̇ del tamaño de las pendientes
  en las capas.

**O2 (C1) — Cola del espectro de Gauss–Newton.** ACEPTADA.
`exp_01_gemelo.py` calcula ahora el espectro con diferencias centradas extrapoladas
por Richardson (pasos 10⁻³, 5·10⁻⁴ y 2.5·10⁻⁴), y solo se muestran los autovalores en que dos extrapolaciones
sucesivas coinciden dentro del 10 %: son 15 (desde k = 16 discrepan 22–240 %). Valores nuevos: μ₁…μ₇ = 153,
2.41·10⁻², 1.80·10⁻⁴, 4.14·10⁻⁵, 1.98·10⁻⁷, 1.08·10⁻⁷, 2.2·10⁻⁹ (coinciden con los del revisor); la cola de v1
estaba sobreestimada 1–3 órdenes (μ₁₀: 1.8·10⁻⁹ → 5.4·10⁻¹²). La figura 3 (derecha) se regeneró, el pie indica
los pasos y el criterio de fiabilidad, y el texto de §7.4 dice que para κ = 10⁻⁴ la tercera dirección es un
caso frontera (μ₃ = 0.9·2κ). El conteo de direcciones resueltas (2, 2, 2, 4) no cambia. Reserva que dejamos
escrita en el pie: son valores de Ritz en el espacio de los 30 primeros modos seno.

**O3 (C4, C5, C11, C13) — Cuatro frases que exceden los datos.** ACEPTADA, las cuatro.
- (a) *"only L-BFGS-B attained the tolerance"*: en §7.6 ahora dice que L-BFGS-B se detuvo por su propio criterio
  de decrecimiento del costo tras 193 gradientes con ρ/ρ₀ = 8.8·10⁻⁶, que SPG-H¹ no convergió en 800 (costo
  final 30 % mayor) y que, por lo tanto, el control del caso (b) no tiene verificación cruzada en el sentido
  del protocolo. El protocolo (§7.3) declara ahora que L-BFGS-B puede parar por su propio criterio con ρ/ρ₀
  entre 10⁻⁶ y 10⁻⁴.
- (b) *Marcas y columna ρ/ρ₀*: se cambió la regla en `codigo/experiments/tablas_articulo.py` (función `shown`).
  Para cada problema se muestra **un** control (entre los que tienen costo a menos de 10⁻⁶ relativo del
  mínimo, el de menor ρ) y **todas** las columnas de la fila, incluida ρ/ρ₀, se calculan para ese control a
  partir de los NPZ/JSON guardados. La regla y el significado de las marcas están descritos en §7.3. Con la regla
  nueva quedan con `**` el gemelo con κ = 10⁻⁵, el objetivo (a) con κ = 10⁻⁵ y el objetivo (b) con κ = 10⁻⁴, y
  con `*` el haz gaussiano +3 %, κ = 10⁻⁴; la frase de §7.5 se reescribió para decir exactamente eso (ya no
  dice "κ ≤ 10⁻⁴ … as the marks indicate").
- (c) *"converges only for κ ≳ 65"*: se corrieron κ = 80, 65 y 50 (400 iteraciones cada uno,
`exp_07_barrido.py`). κ = 80 converge (72 iteraciones, c = 0.824, 2κc = 131.8); κ = 65 y 50 no convergen
(2-ciclo). El texto de §7.10 dice ahora: converge para κ ≥ 80 y no para κ ≤ 65; "the observed threshold,
between 65 and 80, is thus in agreement with the prediction μ_max/2 ≈ 66; for the problem considered it is
about four orders of magnitude above the values of κ used in the previous sections". Las Conclusiones dicen
"In the problem where we tested it, the plain sweep converged only for κ ≥ 80, in agreement with the threshold
predicted by the linearization".
- (d) *Explicación por la fase (haz gaussiano)*: se quitó como "razón". §7.7 da ahora como razón principal la
  autoridad limitada del control (medida: −3.3 % y +6.6 % con q ≡ 4.2 y q ≡ 7) y dice explícitamente que la
  influencia de usar la distancia L² no se cuantificó y que el residuo **no** se explica por una fase global
  (minimizar sobre una fase constante cambia el error relativo en menos de 1.5 %; dato de
  `resultados/exp_04_fisico/summary.json`).

## Observaciones menores: matemática y atribuciones

**O4 — Remark 3.5 (corrección de AMOP).** ACEPTADA. (i) La lista de fórmulas afectadas es ahora la completa:
(38a), (38c), (39a), (40)–(42), (43a), (43c), (44d), (44f) y (44g) (verifiqué (42) en el PDF publicado: usa
`−2Re(ūp)` de (38c)). (ii) La frase sobre `T*` se reemplazó por la sugerida: el enunciado de la Prop. 4 dice
`T*(p_ζ) = −2⟨y,θ⟩`, el cálculo al final de su demostración da `−⟨y,θ⟩`, y el factor 2 entra recién en `D_qJ`.

**O5 — Corolario 4.3.** ACEPTADA. Se agregó (en azul, al final del enunciado negro): "with g frozen; an optimal
control corresponds to a fixed point, g = g[q*]".

**O6 — Remark 5.4.** ACEPTADA. (i) "is covered if ζ²L_R ≤ 1−2α (which requires α < 1/2)"; (ii) "L_R scales like
1/κ for fixed R"; además se agregó, marcado como formal, el criterio local: la linealización de Φ en un punto
estacionario con cotas inactivas es −(2κ)⁻¹H, de modo que el barrido puro solo puede converger localmente si
μ_max < 2κ (es el criterio que se contrasta en §7.10).

**O7 — Lo que cubre el teorema de convergencia.** ACEPTADA. Resumen: "we prove that a relaxed sweep with an
Armijo rule decreases the cost monotonically and converges, up to subsequences, to stationary points". §7.3:
se dice explícitamente que SPG-H¹ y L-BFGS-B no están cubiertos por el Teorema 5.3, que se usan como
resolvedores prácticos evaluados a posteriori con ρ, y que el Algoritmo 1 se estudia en §7.10. No agregamos
el Remark opcional sobre la teoría de [BMR2000]: nuestro SPG usa el gradiente "optimizar y luego discretizar",
que no es exactamente el gradiente de J_h, y no quisimos afirmar una convergencia que no verificamos.

**O8 — Lema 5.2, dependencia de las constantes.** ACEPTADA. La demostración escribe ahora las dos cotas de AMOP
que usa (`‖u(z)‖_{H¹} ≤ C(ζ,‖u₀‖_{H¹},‖q‖_{H¹})`, estimación (26), y
`‖u(z)‖_{H²} ≤ ‖u₀‖_{H²} exp(C∫₀^z‖u‖²_{H¹})`, demostración del Corolario 2; ambas verificadas en el PDF) y
enumera de qué dependen las constantes (ζ, ν, m, M, κ, ‖u₀‖_{H²}, ‖u₁‖_{H¹}; m y ν a través de la cota de A_q⁻¹).

**O9 — Remark 4.11, última frase.** ACEPTADA. Ahora: "the proofs above apply verbatim away from that endpoint",
con la precisión de qué se usa (el Lema 4.6 es local; los Lemas 4.8–4.10, aplicados a puntos de contacto
a_i > 0, o b_i < ζ, solo usan variaciones soportadas lejos de ese extremo).

**O10 — Remark 3.6.** ACEPTADA. Se reemplazó "the adjoint flow does not introduce gain or loss" por "the
principal part … is therefore conservative (the coupling term −2iuy does not preserve the L² norm of p in
general)". El Remark se condensó además a un párrafo (pedido de extensión, D9).

**O11 — Terminación finita del conjunto activo con cotas bilaterales.** ACEPTADA, con la opción prudente (D8b):
no pudimos confirmar en una fuente primaria un resultado de terminación finita con cotas en ambos lados, así
que §6.3 ya no lo afirma. Dice que el método "can be interpreted as a semismooth Newton method [HIK2002]" y que
"in all our computations it terminated after finitely many iterations with the complementarity system
satisfied up to round-off (Section 7.2)". La Introducción se ajustó en el mismo sentido ("in our computations
is solved to round-off accuracy in a finite number of tridiagonal solves").

**O12 / O24 — Atribuciones de la Introducción.** ACEPTADA. (i) "demonstrated experimentally
[Peccianti2004, Peccianti2006] and modeled theoretically [AssantoSmythXia2012]". (ii) "the existence of
solitary waves was studied in [PanayotarosMarchant2014], and exact and approximate solitary wave solutions
were obtained in [MacNeilSmythAssanto2014]; well-posedness and solitary waves for models including saturation
… [BPRS2018, BPRS2020]".

## Observaciones menores: código, experimentos y reproducibilidad

**O13 (C12) — Limitación de la caja periódica.** ACEPTADA (según D8c, sin repetir los experimentos con R = 30).
Se declara en §7.1 (al fijar los datos) y en las Conclusiones, además de §7.9. Se agregó, con salida propia (`resultados/exp_05_convergencia/part_vi.json`), que el haz gaussiano
de §7.7 es insensible a la caja: su ancho de salida con q ≡ 4.2, 5 y 7 coincide entre R = 20, 30 y 40 con
diferencia relativa ≤ 2·10⁻⁸ (frase en §7.9).

**O14 (C6) — Algoritmo 1 del texto frente al código.** ACEPTADA. Los valores usados (α = 10⁻⁴, γ = 1/2,
ε = 10⁻⁶‖d₀‖_a, es decir el criterio relativo ρ(q_k) ≤ 10⁻⁶ρ(q₀)) están en el Apéndice D y se remite a él
después del Algoritmo 1. La última columna de la tabla del barrido se calcula
ahora con el Algoritmo 1 tal como está escrito (arranque en caliente; clave `eta_median_warm` de
`exp_07_barrido/summary.json`) y el pie lo dice. (Con retroceso simple desde η = 1 las medianas coinciden
salvo en κ = 10⁻² y 10⁻³; ambas quedan guardadas.)

**O15 (C7) — Parámetros y versiones.** ACEPTADA. Nuevo Apéndice D: constantes de SPG-H¹ (memoria 10, constante
10⁻⁴, paso espectral en [10⁻¹⁰, 10¹⁰], primer paso 1/(2κ), interpolación cuadrática salvaguardada), de
L-BFGS-B (20 pares, tolerancias propias 10⁻¹⁶ y 10⁻¹⁴), de PG-L², presupuestos de gradientes por sección y
versiones de Python/NumPy/SciPy. Los mismos datos quedan en `resultados/parametros_optimizadores.json`.

**O16 (C9) — Cifras sin salida guardada.** ACEPTADA. `T(q≡5)` de los dos objetivos (397.380 y 14.856) queda guardado en
`resultados/exp_02_kappa/summary.json` (claves `T0`, `T0_rel`) y en `exp_02_kappa/T0.json`.

**O17 (C8) — Huecos de la suite de tests.** ACEPTADA. Tests nuevos en `codigo/tests/test_stiffness_phi.py` y `tests/test_gradient.py`: (i) con κ grande
y cotas inactivas, Φ(q) coincide con la solución del problema lineal (igualdad); (ii) `sobolev_gradient` con
`bc="free"` contra una resolución densa; (iii) acople de las dos copias de la matriz de rigidez para ambos
tipos de extremo; (iv) el umbral 10⁻⁶ del test de gradiente está justificado en el código con el margen medido
(≈ 30×) y hay un caso con control rugoso con tolerancia 10⁻³ (medido 3.1·10⁻⁴). El programador comprobó que las
dos mutaciones que sobrevivían (paso 1/κ en `phi_step`; esquina 2/Δ de la rigidez) ahora hacen fallar la suite.
Total: 54 tests, todos pasan. No se agregó el test de regresión contra la implementación del Grupo 2 (era
opcional y exigiría depender de `revision/`).

**O18 (C10) — Casos elegidos por exploración.** ACEPTADA. §7.6 dice ahora que los dos casos se eligieron entre
varios candidatos explorados con N = 64, con qué criterio, y que con las cotas [4, 8] ninguno de los objetivos
probados activó ambas cotas. §7.7 ya decía que ν se eligió tras una exploración preliminar y da las tres
sensibilidades medidas.

**O19 (C14) — Los dos métodos comparten el gradiente.** ACEPTADA. §7.3: "Both methods use the same gradient …
so that their agreement validates the optimization but not the gradient, which is validated independently by
the Taylor test of Section 7.2". En todo el texto "independent methods" pasó a "different optimization
methods".

**O20 (C15) — README y modo `--quick`.** ACEPTADA. El README dice ahora que `--quick` es una prueba de humo (resultados no convergidos, no
interpretar), con el tiempo medido (432 s con 4 procesos), y corrige el tiempo de E0 (≈ 2 min). Agrega un
apartado con los parámetros de los optimizadores.

**O21 (C18) — Continuación en κ del gemelo.** ACEPTADA. Nuevo `exp_10_continuacion.py` (salida en `resultados/exp_10_continuacion/`): partiendo de la
solución de κ = 10⁻⁴ y usando cada control como arranque del siguiente (L-BFGS-B, hasta 1500 gradientes por κ),
e_rel = 0.25, 0.11, 0.074 para κ = 10⁻⁵, 10⁻⁶, 10⁻⁷, con T/‖u₁‖² → 2·10⁻¹² y ‖q̇‖ → 1.64 (‖q̇_ref‖ = 1.68);
coincide con lo que obtuvo el revisor. §7.4 lo incorpora (párrafo nuevo y panel izquierdo de la figura 3) y
reemplaza la frase sobre κ = 10⁻⁵. Se dice también lo que no es tan limpio: κ = 10⁻⁵ y 10⁻⁶ pararon por el
criterio propio de L-BFGS-B y κ = 10⁻⁷ por presupuesto (gradiente proyectado nodal ≤ 2·10⁻⁸), de modo que se
presentan como minimizadores aproximados.

**O22 (C16) — Higiene del repositorio.** ACEPTADA en lo que nos corresponde: la salida del chequeo del modelo
tangente dejó de ser un `.log` versionado contra el `.gitignore` (ahora
`resultados/verificacion_independiente/tangent_check_salida.txt`). El PDF de AMOP y los cuadernos originales
están fuera de `articulo/` y no se tocan (queda para las autoras; anotado en `PENDIENTES.md`).

**O23 (C17) — Error de discretización temporal de J.** ACEPTADA. Con salida propia (`resultados/exp_00_verificacion/J_vs_nz.json`): el error relativo de J_h
con n_z = 400 respecto de n_z = 3200 es 5·10⁻⁷ (para el control y el objetivo del estudio de orden; el 3.4·10⁻⁶
del revisor corresponde a otro control). Frase agregada al final de §7.9.

## Bibliografía

**O24.** Ver O12.

**O25 — [BPRS2020] (Physica D).** ACEPTADA en la forma que indicó el Coordinador: no se resuelve; la entrada
queda con el dato mínimo que pudimos confirmar (revista, volumen 408, año 2020) y la discrepancia con la
referencia [3] de AMOP 2024 ("379(30), 1705–1714 (2020)") está anotada en `PENDIENTES.md` y en
`BIBLIOGRAFIA_VERIFICADA.md` para que las autoras den el dato correcto. Para [BPRS2018] se restituyó el rango
de páginas 1535–1559 con la fuente indicada (referencia [4] del PDF publicado de AMOP 2024, verificada); el
DOI sigue sin incluirse.

## Extensión (D9)

Hecho todo lo indicado en D9: §6.4 (flujo penalizado) con su tabla y su párrafo de 7.2 pasó al Apéndice A (en el
cuerpo queda un párrafo de resumen en §6.3); las tablas secundarias de verificación, la de convergencia del
control y la de dependencia de malla pasaron al Apéndice C; §7.9 quedó en tres párrafos y el Remark 3.6 en uno.
Además, por sugerencia del revisor, la demostración del lema de la función de corte (Lema 4.7) pasó al
Apéndice B, se abreviaron dos tablas (barrido en κ: 5 de 8 valores; barrido puro: 10 filas) y se achicaron
cuatro figuras. Las demostraciones del Teorema 4.4 siguen en el cuerpo.

**Resultado: el cuerpo (hasta las Declaraciones) ocupa 34 páginas, no las ≈ 32 del objetivo**; el total con
apéndices y referencias es 43. La diferencia se debe a que la propia revisión pidió contenido nuevo en el cuerpo
(protocolo ampliado de §7.3, tabla y párrafo de O1, continuación en κ, declaración de la limitación del
dominio): aproximadamente 1.5 páginas. Si el Coordinador quiere llegar a 32, los candidatos que quedan son
(i) la deducción del borrador sobre la inversión de z para el sistema adjunto (§6.2, ≈ 1 página, texto negro),
que la discretización de §6.3 hace innecesaria, y (ii) el experimento del haz gaussiano (§7.7, ≈ 1.3 páginas).
No los movimos porque no estaban en D9.

## Otros cambios de v2 no pedidos por la revisión

- Tabla de contactos (§7.6): se quitaron las columnas de pendientes (eran la evidencia débil de O1).
- Figura 3, panel izquierdo: ahora muestra los controles de la continuación en κ (antes, los de κ = 10⁻²…10⁻⁵
  desde arranque en frío, que siguen en `figuras/e1_controls.pdf`).
- `codigo/experiments/tablas_articulo.py`: además de la regla de O3(b), genera `art_regularity.tex` y la nueva
  `art_free_slope.tex`; `run_all.py` incluye `exp_09`, `exp_10` y este script.
- `compilar.sh` y README: `lmodern` agregado a los requisitos (pedido del Coordinador).

## Pasada de estilo de v2

Informe del agente de estilo en `INFORME_ESTILO_v2.md` (31 hallazgos). Se aplicaron los que eran errores o
ambigüedades reales: el rango de la razón del ajuste cuadrático en §7.8 (4.6–5.8, no "5–6"); la frase del
Apéndice A sobre la violación de la cota (la tabla muestra que crece al bajar δt hacia el valor g/β del problema
penalizado sin splitting, no que lo alcance); la redacción de la fila (b), κ = 10⁻⁵ de la tabla de κ (sin marca
porque los dos controles difieren menos que el umbral, aunque L-BFGS-B no llegó a la tolerancia); el
multiplicador continuo del Remark 4.5 pasó de μ a λ para no chocar con los autovalores μ_k; `x₀` → `δ₀` en la
tabla de regularidad; división de un párrafo largo de §7.6; detalles de inglés. No se aplicaron: el reparo al
Lema 4.7 (el enunciado es correcto: el soporte de η es un compacto contenido en (a₋, b₊), también si a₋ = 0 o
b₊ = ζ), dos hallazgos que ya estaban resueltos en v1 (símbolo del espacio de variaciones; constantes α, γ), y
los renombres de `R` y `λ` del texto del borrador. Las cifras del texto que no están en una tabla del artículo
(hallazgos 6–11 de ese informe) salen de las salidas guardadas en `resultados/`, que se distribuyen con el
artículo.

## Lo que no se hizo

- **Extensión:** 34 páginas de cuerpo en lugar de ≈ 32 (ver arriba).
- **O1(a), caso (a):** no se obtuvo un decrecimiento monótono del valor ajustado de q̇ entre n_c = 200 y 400; con
  tres mallas no se demuestra O(Δ). El texto lo presenta como "consistent with".
- **O7:** no se agregó el Remark opcional sobre la teoría de convergencia de SPG.
- **O17:** no se agregó el test de regresión opcional contra la implementación independiente del Grupo 2.
- **O21:** la continuación con κ = 10⁻⁷ terminó por presupuesto, no por criterio de convergencia.
- **O22:** el PDF de AMOP y los cuadernos originales no se tocaron (fuera de `articulo/`).
- **O25:** [BPRS2020] queda sin resolver, por indicación del Coordinador.
- **Normas de JOTA / plantilla:** siguen sin poder verificarse (D6).
- No se repitieron los experimentos con R = 30 ni R = 40 (D8c).
- No se volvió a correr `run_all.py --quick` después de los cambios de esta ronda (sí la suite de tests).
