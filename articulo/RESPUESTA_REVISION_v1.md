# Respuesta a la revisión de v1 (`revision/revision_v1.md`)

Versión que responde: **v2** (`articulo/articulo_v2.pdf`, `articulo/articulo_v2_limpio.pdf`).
Convención: cada observación lleva ACEPTADA (qué se hizo y dónde) o RECHAZADA (argumento). Las referencias a
secciones, tablas y observaciones del artículo usan la numeración de v2. Los cambios de texto siguen la
convención de azul (todo lo que no es traducción del borrador original está en azul).

Resumen: **25 observaciones, 25 aceptadas** (ninguna rechazada). Las observaciones C1–C18 del informe de código
están cubiertas por las O correspondientes (se indica entre paréntesis).

## Observaciones mayores

**O1 (C2, C3) — Evidencia numérica del Teorema 4.4 débil o tautológica.** ACEPTADA.
@@O1@@

**O2 (C1) — Cola del espectro de Gauss–Newton.** ACEPTADA.
@@O2@@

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
- (c) *"converges only for κ ≳ 65"*: @@O3c@@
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
Se declara en §7.1 (al fijar los datos) y en las Conclusiones, además de §7.9. @@O13@@

**O14 (C6) — Algoritmo 1 del texto frente al código.** ACEPTADA. Los valores usados (α = 10⁻⁴, γ = 1/2,
ε = 10⁻⁶‖d₀‖_a, es decir el criterio relativo ρ(q_k) ≤ 10⁻⁶ρ(q₀)) están en el Apéndice D y se remite a él
después del Algoritmo 1. @@O14@@

**O15 (C7) — Parámetros y versiones.** ACEPTADA. Nuevo Apéndice D: constantes de SPG-H¹ (memoria 10, constante
10⁻⁴, paso espectral en [10⁻¹⁰, 10¹⁰], primer paso 1/(2κ), interpolación cuadrática salvaguardada), de
L-BFGS-B (20 pares, tolerancias propias 10⁻¹⁶ y 10⁻¹⁴), de PG-L², presupuestos de gradientes por sección y
versiones de Python/NumPy/SciPy. Los mismos datos quedan en `resultados/parametros_optimizadores.json`.

**O16 (C9) — Cifras sin salida guardada.** ACEPTADA. @@O16@@

**O17 (C8) — Huecos de la suite de tests.** ACEPTADA. @@O17@@

**O18 (C10) — Casos elegidos por exploración.** ACEPTADA. §7.6 dice ahora que los dos casos se eligieron entre
varios candidatos explorados con N = 64, con qué criterio, y que con las cotas [4, 8] ninguno de los objetivos
probados activó ambas cotas. §7.7 ya decía que ν se eligió tras una exploración preliminar y da las tres
sensibilidades medidas.

**O19 (C14) — Los dos métodos comparten el gradiente.** ACEPTADA. §7.3: "Both methods use the same gradient …
so that their agreement validates the optimization but not the gradient, which is validated independently by
the Taylor test of Section 7.2". En todo el texto "independent methods" pasó a "different optimization
methods".

**O20 (C15) — README y modo `--quick`.** ACEPTADA. @@O20@@

**O21 (C18) — Continuación en κ del gemelo.** ACEPTADA. @@O21@@

**O22 (C16) — Higiene del repositorio.** ACEPTADA en lo que nos corresponde: la salida del chequeo del modelo
tangente dejó de ser un `.log` versionado contra el `.gitignore` (ahora
`resultados/verificacion_independiente/tangent_check_salida.txt`). El PDF de AMOP y los cuadernos originales
están fuera de `articulo/` y no se tocan (queda para las autoras; anotado en `PENDIENTES.md`).

**O23 (C17) — Error de discretización temporal de J.** ACEPTADA. @@O23@@

## Bibliografía

**O24.** Ver O12.

**O25 — [BPRS2020] (Physica D).** ACEPTADA en la forma que indicó el Coordinador: no se resuelve; la entrada
queda con el dato mínimo que pudimos confirmar (revista, volumen 408, año 2020) y la discrepancia con la
referencia [3] de AMOP 2024 ("379(30), 1705–1714 (2020)") está anotada en `PENDIENTES.md` y en
`BIBLIOGRAFIA_VERIFICADA.md` para que las autoras den el dato correcto. Para [BPRS2018] se restituyó el rango
de páginas 1535–1559 con la fuente indicada (referencia [4] del PDF publicado de AMOP 2024, verificada); el
DOI sigue sin incluirse.

## Extensión (D9)

@@EXT@@

## Otros cambios de v2 no pedidos por la revisión

@@OTROS@@

## Lo que no se hizo

@@NOHECHO@@
