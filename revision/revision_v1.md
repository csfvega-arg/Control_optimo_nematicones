# Revisión de la versión v1 (Grupo 2, ronda 1 de 3)

fecha: 2026-12-01
versión revisada: `articulo/articulo_v1.pdf` y `articulo_v1_limpio.pdf` (40 pp.), fuentes `articulo/main.tex` + `secciones/`, código `articulo/codigo/`, commit del Coordinador 2bf6ad8
revisores: matemático revisor (líder) y programador revisor (informe completo y reproducible en `revision/revision_codigo_v1/informe_codigo_v1.md`, observaciones C1–C18)
etiquetas: [BLOQUEANTE] / [MAYOR] / [MENOR]

## Veredicto: CAMBIOS_MENORES

La matemática nueva es correcta (no encontré errores en teoremas ni demostraciones), el adjunto corregido coincide con mi deducción y con dos implementaciones independientes, y la reproducibilidad es excepcional. Quedan **3 observaciones [MAYOR]**, todas de redacción o de evidencia (afirmaciones que dicen más de lo que muestran los datos, y una figura con valores imprecisos), de arreglo barato y sin teoría nueva, y 22 [MENOR]. No hay [BLOQUEANTE].

## Resumen para el Coordinador

- **Bloqueantes: 0. Mayores: 3. Menores: 22** (O4–O25; algunas informativas). Ver índice al final.
- Matemática: Prop. 3.1, Teo. 3.3, Prop. 4.1–4.2, Lemas 4.6–4.10, Teo. 4.4 (incluido el hueco que yo había detectado en el borrador, que el Grupo 1 cerró bien), Prop. 5.1, Lema 5.2 y Teo. 5.3: verificados línea por línea, correctos. H² entra solo para tener u∈L^∞ (acotar B(z) en L² y ‖ūφ‖_{L²}); la Lipschitz local de J' está efectivamente demostrada.
- Código: 46/46 tests en venv limpio; J, gradiente nodal y dJ[δq] coinciden con mi implementación independiente a 1e-14; el 6.4e-10 de `cruce_grupo2.txt` queda confirmado (Richardson en Δ² del P1 de control; contra mi valor convergido coincide a 4.6e-12). E0, E1, E3 (a)(b), E7 y E8 salen **bit a bit** iguales a lo guardado; las 9 tablas `art_*.tex` se regeneran byte a byte.
- Mis mayores: (O1) la evidencia “numérica” de C¹ en el contacto y de la condición natural es débil o tautológica pero el texto dice que “confirma”; (O2) cola del espectro de Gauss–Newton (figura 5 derecha) sobreestimada 1–2 órdenes por el ε de las diferencias finitas; (O3) cuatro frases del texto sobrepasan los datos (“alcanzó la tolerancia”, marcas, κ≳65 como observación, explicación por la fase del haz gaussiano).
- Honestidad: el Resumen, la Introducción y las Conclusiones **no** afirman más de lo que muestran los datos salvo lo anotado en O3 y O13 (límite de la caja periódica ausente del Resumen/Conclusiones).

## Seguimiento de la revisión anterior
No corresponde (ronda 1).

---

## A. Revisión matemática

### Respuestas a las prioridades 1–2 del Coordinador
- **(a) Teo. 5.3 / Lema 5.2.** Está realmente demostrada la Lipschitz local de J' (en la métrica de H¹₀ con constante Λ_R=2κ(1+ζ²L_R)). Cadena verificada: u∈C(H²) acotada sobre bolas de H¹ (Cor. 2 y (26) de AMOP) ⇒ u,ũ acotadas en L^∞; δu,δθ por AMOP (19),(16); p∈C(H¹) por Gronwall con B(z) acotado en H¹; e=Y(q̃,ũ,p̃)−Y(q,u,p̃) en H² por AMOP Prop. 1 y Gagliardo–Nirenberg; δp en L² por Duhamel (grupo unitario) y Gronwall con B(z) acotado en L² (**aquí** hace falta ‖u‖_∞, o sea H²), r acotado en L² por H²⊂L^∞; δy en H²; |g[q̃]−g[q]|≤C‖δq‖_C. Luego lema de descenso, η_min por inducción (η_k≥min{1,η_{k−1},γη̄}), tasa O(k^{-1/2}) del residuo, y compacidad/convergencia fuerte en H¹. Correcto.
- **(b) Remark 5.4**: ζ²L_R ≤ 1−2α ⇔ 1 ≤ 4κ(1−α)/Λ_R ✓, y coincide con el criterio local κ>μ_max/2 (verificado numéricamente por el programador revisor: μ_max=131.3 con κ=100 da el factor de contracción 0.6567 que mide el Grupo 1).
- **(c) Lema 4.9 (condición natural).** Correcto, con q*(ζ) interior y con q*(ζ)=M (m análogo), y el caso ζ en el conjunto de contacto queda cubierto por el Lema 4.10 con la remisión al Lema 4.9.
- **(d) Hipótesis m<q₀<M, m<q_ζ<M y contraejemplo.** Correctos (la recta con g≡0, q₀<q_ζ=M llega a M con pendiente ≠0). La afirmación de que “todo lo demás vale en compactos de (0,ζ]” (Rem. 4.11) es plausible pero no está demostrada; ver O9.
- **(e) W^{2,∞} y signos de g en el contacto.** Lipschitz global de q̇ (con constante ‖g‖_C) y q̈=−gχ_A c.t.p. correctos; la prueba de g≥0 sobre {q*=M} (y g≤0 sobre {q*=m}) es correcta, incluidos los puntos de contacto aislados. (iv) con a_i>0 y b_i<ζ (o b_i=ζ en el caso libre) correcto, y coincide con 1.5.5 del plan.
- **(f) Teoría unificada libre/fijo.** Correcta y legible (espacio de variaciones 𝒱, Tabla 2.1). Todos los enunciados valen para ambos conjuntos; la Prop. 2.1(d) para Q^ζ_ad (cerrado y convexo en C) es aceptable por cita.
- **Remark 3.5 (corrección de AMOP).** Contenido correcto y tono sobrio (“must be corrected”, primera persona del plural, sin adjetivos); verifiqué en la imagen del PDF que (39a) lleva la `i` de más delante de todo el paréntesis, que (38a) tiene −2uy y (43a) +2uy, y que (44g) de AMOP no lleva κ. Detalles de precisión en O4.

### Observaciones matemáticas (todas [MENOR])

**O4 [MENOR] Remark 3.5, lista de ecuaciones y frase sobre T\*** (03_optimalidad.tex, Remark `rem:amop`). (i) Falta (42) de AMOP en la lista de ecuaciones afectadas: se deduce de (38c) y por lo tanto cambia (`−2Re(ūp)` → `2Im(ūp)`); la lista correcta es (38a), (38c), (39a), (40), (41), (42), (43a), (43c), (44d), (44f), (44g). (ii) La frase “the operator in the statement of Proposition 4 is T\*(p_ζ)=−⟨y,θ⟩, as obtained at the end of its proof” es confusa: el *enunciado* de AMOP dice −2⟨y,θ⟩ y lo que sale al final de la demostración es −⟨y,θ⟩ (el 2 aparece recién en D_qJ=2⟨u(ζ)−u₁,T(δq)⟩). *Sugerencia:* “the statement of Proposition 4 reads T\*(p_ζ)=−2⟨y,θ⟩, whereas the computation at the end of its proof gives T\*(p_ζ)=−⟨y,θ⟩; the factor 2 only enters in D_qJ”.

**O5 [MENOR] Corolario 4.3** (04_subproblema.tex, texto negro, “and therefore the variational inequality (3.x)”). La desigualdad (q\*_optimo) tiene g=⟨y,θ\*⟩/κ, que depende de q\*; el corolario con g dado solo da la VI con g congelado. El párrafo azul al comienzo de la sección lo aclara, pero el corolario sigue diciendo “therefore”. *Sugerencia:* “… and therefore \eqref{eq: q*_optimo} with g frozen; the optimal control corresponds to the fixed point g=g[q\*]”.

**O6 [MENOR] Remark 5.4** (05_gradiente.tex): (i) “is covered only if ζ²L_R≤1−2α” debería ser “is covered if” (condición suficiente) y exige α<1/2; (ii) “L_R is proportional to 1/κ” es heurístico: L_R depende de κ también a través de R (que sale de J(q₀)/κ) y del estado; escribir “scales like 1/κ for fixed R”. Lo que sí está medido y verificado es que el umbral local es κ>μ_max/2.

**O7 [MENOR] Convergencia: lo que cubre y lo que no** (Resumen, Intro (3) y 07:§7.3). El Resumen dice “we prove the convergence to stationary points of a relaxed sweep”: el Teo. 5.3 prueba convergencia de subsucesiones (en H¹) a puntos estacionarios y tasa O(k^{-1/2}) del residuo, no de la sucesión completa (que el propio texto deja como abierto en Conclusiones). Además, **los experimentos 7.4–7.9 se resuelven con SPG-H¹ y L-BFGS-B**, que el Teo. 5.3 no cubre; el Algoritmo 1 (el que tiene teorema) se usa solo en 7.10. *Sugerencia:* decir “convergence of subsequences” en el Resumen y agregar al comienzo de 7.3 una frase explícita (“the optimizers used below are not covered by Theorem 5.3”) y, si se quiere, un Remark: SPG-H¹ en el espacio discreto con la métrica K es el método de [BMR2000] aplicado a un problema de dimensión finita, para el cual existe teoría de convergencia (no monótona).

**O8 [MENOR] Lema 5.2: dependencias de las constantes.** Escribir explícitamente la cota de H² que se usa (‖u(z)‖_{H²}≤‖u₀‖_{H²}exp(C∫₀^z‖u‖²_{H¹}), de la prueba del Cor. 2 de AMOP) y que las constantes dependen de m (por K(m)) y de ν. Hoy solo se remite a “(26) y la prueba del Corolario 2”.

**O9 [MENOR] Remark 4.11, última frase.** “In general, if q₀∈{m,M} … all the statements remain valid on compact subsets of (0,ζ]” no está demostrado: se afirma que “the proofs above show”. Es plausible (todas las pruebas usan z₀>0 o a_i>0), pero conviene decir “the proofs above apply verbatim there” y precisar en qué pasos se usa (i) (q̇(a_i⁺)=0 requiere a_i>0).

**O10 [MENOR] Remark 3.6 (estructura hamiltoniana).** La identidad P=−ip está bien (verificada a mano) y el comentario sobre la simpléctica es correcto, pero “the adjoint flow does not introduce gain or loss” es cierto solo para la parte principal: el flujo linealizado completo no conserva la norma L² (el acople −2uy). Reformular (“the principal part is conservative”).

**O11 [MENOR] Algoritmo 2 (PDAS) y terminación finita con cotas en ambos lados** (06_metodo.tex). Se afirma que, por ser K_FF una M-matriz, PDAS converge en finitos pasos [BIK1999, HIK2002]. Con una sola cota la teoría es clásica; con cotas bilaterales las hipótesis de convergencia que encontré (p. ej. secundarias, de las notas de Kunisch) piden M-matriz más un control sobre c; no pude confirmar en un registro primario que HIK2002 enuncie la terminación finita bilateral. *Sugerencia:* verificar el alcance de la cita (teorema y sección) y, si es solo unilateral, escribir “in all our runs it terminated in finitely many iterations (at most N)” o citar el resultado bilateral correcto.

**O12 [MENOR] Intro, tres atribuciones bibliográficas** (01_intro.tex). (i) “voltage-controlled steering … demonstrated experimentally [Peccianti2004, Peccianti2006, AssantoSmythXia2012]”: el tercero es un trabajo teórico (modulation theory); (ii) “well-posedness and existence of solitary waves were established in [PanayotarosMarchant2014, MacNeilSmythAssanto2014]”: el primero trata existencia de solitones, el segundo da soluciones exactas y variacionales, no buena postura (la buena postura es de AMOP y de [BPRS2018]). Ver también la sección de bibliografía.

## B. Revisión de código y reproducibilidad (síntesis; detalle en `revision_codigo_v1/informe_codigo_v1.md`)

Instalación limpia (Python 3.13, numpy 2.5.5, scipy 1.18.1), suite 46/46 en 34 s sin warnings. Contraste con mi implementación independiente (RK4-IF y Strang, FFT periódica): J, término terminal, penalización, gradiente nodal completo y dJ[δq] coinciden a 1e-14 (N=64 y 128; q suave y rugoso; κ=0 y κ>0; extremo libre y fijo). Test de Taylor del Grupo 1 reproducido (orden ≈2.00 con el adjunto corregido y ≈1 con el de AMOP). **`cruce_grupo2.txt`: confirmado**: “extrapolar en la malla del control” es Richardson en Δ² (q y δq son P1 en nc celdas y difieren de mi referencia suave en O(Δ²): razones de diferencias sucesivas 4.0001 y 4.0000), es legítimo, y el 6.4e-10 es el error temporal de *mi* referencia (sub=2); contra mi valor convergido (sub=16) el Grupo 1 extrapolado coincide a 4.6e-12. Re-ejecutados bit a bit: E0, E1 (5/5, κ=1e-5 y N=128 incluidos), E3 (a),(b) y refinamientos, E7 (κ=300,100,30), E8; las 9 tablas `art_*.tex` byte a byte; `run_all.py --quick` termina OK (9/9). No re-ejecutados (30–100 núcleo-minutos cada uno): E2 completo, E4 (N=128), E5, E6, E7 con κ≤10, E8 con refinamientos; se comprobó que corren en `--quick` y que tablas y cifras del texto se derivan de las salidas guardadas. Validación cruzada del optimizador con mi L-BFGS-B: gemelo κ=1e-2…1e-5 (J* a 1e-13…1e-9); caso (a) de 7.6 idéntico (‖Δq‖∞=2.3e-9); caso (b) J*=1.77836e-3 con contactos y pendientes idénticos (‖Δq‖∞=2.9e-7 contra el L-BFGS-B del Grupo 1; **el SPG-H¹ quedó estancado**, diferencia 0.34, J=2.33e-3, como el texto dice).

Mutaciones (12 errores plausibles inyectados en una copia): 10 detectados, 2 sobreviven (O17).

## C. Experimentos: ¿están respaldadas las conclusiones? (prioridad 4)

Para cada punto: veredicto sobre su aceptabilidad en JOTA.

| Punto | Datos | Veredicto |
|---|---|---|
| Gemelo no recupera q_ref | Hessiano de seguimiento μ₁…μ₄ confirmados con Gauss–Newton independiente; con continuación en κ el error relativo baja 0.25→0.11→0.077 (κ=1e-5,1e-6,1e-7) con T→1.7e-9 | **Aceptable.** Mal condicionamiento real, no defecto del algoritmo. Añadir la evidencia de continuación (O21) y corregir la cola del espectro (O2). |
| Algoritmo 1 monótono pero lento | monotonía recalculada: 0 subidas; ρ/ρ₀=1e-2 (A) y 0.755 (B) tras 600 gradientes | **Aceptable tal cual.** Explicitar (O7) que los experimentos usan SPG-H¹/L-BFGS-B. |
| Filas con asteriscos (κ≤1e-4) | marcas `**` en gemelo κ=1e-5, E2(a) κ=1e-5, E2(b) κ=1e-4; ninguna con `*` | **Aceptable con corrección de la regla** (O3/C5): el ρ/ρ₀ de las tablas es el mínimo entre solvers y no el del control mostrado; el texto dice “κ≤1e-4 marcado” pero E2(a) κ=1e-4 y E2(b) κ=1e-5 no tienen marca. |
| Barrido puro solo converge para κ≳65 | datos: converge en κ=1000, 300, 100; no en 30; μ_max≈131 independiente da el factor de contracción observado | **Aceptable reformulando**: 65 es predicción lineal, el umbral observado está entre 30 y 100 (O3). Generalizar “cuatro órdenes de magnitud” a partir de un problema es excesivo. Opcional y barato: dos corridas más (κ=50 y 80; 60 iteraciones cada una, minutos) cierran la brecha. |
| Haz gaussiano 18–36 % | cálculo desde `summary.json`: 31/36 % (+3 %), 22/30 % (−3 %), 18/19 % (+10 %) | **Aceptable como resultado honesto** (autoridad limitada de q: −3.3 %/+6.6 %). **Quitar o reformular la explicación por la fase**: la fase global no explica el residuo (O3). Insensible a R (ancho idéntico a 5 cifras en R=20,30,40). |
| Dominio R=20 no convergido (J* cambia 4.3 % con R=40) | respaldado: J*=9.514e-4, 9.151e-4, 9.120e-4 (R=20,30,40) | **Aceptable con una oración en Resumen/Conclusiones** (O13). Repetir con R=30 (N=96, misma malla) cuesta 2–4× (estimación del Grupo 1) y no es necesario para la versión actual; recomendable para el gemelo y 7.6 si hay tiempo (cambia 0.3 % en J*). |
| Caja activa, caso (b): solo convergió L-BFGS-B; pendientes junto al contacto no decrecen monótonamente | mi L-BFGS-B independiente reproduce J*, contactos y pendientes; las pendientes no monótonas son propiedad de la solución discreta, no un defecto del optimizador | **Aceptable**, pero reemplazar la evidencia débil de C¹ (O1) y precisar que L-BFGS-B paró por `ftol` (O3). |
| Independencia de malla | Algoritmo 1: costo a 200 iteraciones varía <0.1 % entre n_c=25 y 200; η mediana igual; SPG errático y el texto lo dice | **Aceptable** (el texto no sobrerreclama; “no conclusion can be drawn” para SPG). |

### Observaciones [MAYOR]

**O1 [MAYOR] Evidencia numérica de C¹ en el contacto, de ∫g=0 y de la condición natural: débil o tautológica, pero el texto dice que “confirma”** (07:§7.6 y §7.8, tablas `art_contact`, `art_free_slope`; informe de código C2, C3). (a) La cota “slope ≤ Δ|g|” (1.63 vs 16.85) la cumpliría también un salto de q̇ de tamaño 2–6 en nc=100, y al refinar las pendientes no decrecen (1.63→5.41→3.38; 2.67→6.49→0.62) —el texto lo reconoce pero concluye “consistent with continuity”. (b) “∫g=0.08 con incertidumbre Δ|g|≈0.4” no tiene poder (0.4≫0.08). (c) La concordancia al 1.3 % de la pendiente de la última celda con Δ|g(ζ)|/2 es una **tautología** de la condición discreta −2b_nc+2κ(Kq)_nc=0; no confirma q̇\*(ζ)=0. *Corrección (ya probada por el programador revisor, scripts en `revision_codigo_v1/validar_optimizador.py`, `int_g_interior.py`):* (a) ajustar q̇ cerca del contacto y mostrar que el cruce por cero está a ≤0.5 celdas en nc=100/200/400 (−0.44…+0.38); (b) mostrar ∫g=+0.083, −0.100, −0.004 para nc=100/200/400 frente a las cotas 0.39, 0.20, 0.10; (c) reformular “consistent with” o comparar q̇ en un punto interior cercano a ζ con q̈=−g. Es lo único que respalda numéricamente el Teo. 4.4 y hoy no lo hace con fuerza.

**O2 [MAYOR] Cola del espectro de Gauss–Newton sobreestimada 1–2 órdenes** (Fig. 5 derecha y `e1_gn_modes.tex`; informe de código C1). `exp_01_gemelo.py:51` usa ε=2e-3 en las diferencias finitas centradas del gradiente: el error O(ε²) domina los autovalores pequeños. Con ε=5e-4 y Richardson: μ₇=2.2e-9 (publicado 1.19e-8), μ₁₀=2.7e-11 (1.83e-9), μ₁₂=6.3e-12 (8.15e-10). μ₁…μ₄ son fiables (≤2 %), μ₅,μ₆ al ~20 %; el conteo “2/4 modos con μ_k>2κ” **no cambia** y la conclusión cualitativa tampoco, pero la figura muestra ruido de FD. *Corrección:* ε menor + Richardson (o producto Hessiano-vector exacto), o truncar en k=6, e indicar ε en el pie. Nota: con κ=1e-4, μ₃=1.8e-4 está a 0.9·(2κ): “two directions” es un caso frontera; decirlo.

**O3 [MAYOR] Cuatro frases del texto exceden los datos** (informe de código C4, C5, C11, C13).
 (a) 07:§7.6: “only L-BFGS-B attained the tolerance (ρ/ρ₀=8.8·10⁻⁶ after 193 gradient evaluations)” contradice el protocolo de 07:§7.3 (parada en ρ≤1e-6ρ₀): L-BFGS-B terminó por `ftol` (también en E8). Decir “reached ρ/ρ₀=8.8·10⁻⁶ and stopped by ftol” o declarar que el umbral de las marcas (1e-4) es el que se cumple.
 (b) Marcas y columna ρ/ρ₀ de las tablas `art_*`: `tablas_articulo.py:45` toma el **mínimo** entre solvers con J equivalente, no el ρ/ρ₀ del control que se muestra. En E2(b) κ=1e-5 la fila muestra 3.6e-9 (SPG) con el control de L-BFGS-B (ρ/ρ₀=0.11) y sin marca; el texto (07:§7.5) dice que κ≤1e-4 queda marcado y E2(a) κ=1e-4 y E2(b) κ=1e-5 no lo están. Reportar el ρ/ρ₀ del control mostrado o describir la regla en el pie, y ajustar la frase.
 (c) 07:§7.10 y 08:Conclusiones: “the plain sweep converges only for κ≳65” se presenta como observado; los datos acotan el umbral entre 30 y 100 (65 es μ_max/2 con μ_max≈131). Escribir “the observed threshold lies between 30 and 100, in agreement with μ_max/2≈65”, y limitar “four orders of magnitude above the values of interest” a “for the problem considered” (se generaliza desde un problema).
 (d) 07:§7.9: la explicación “the functional measures the L² distance including its phase, and not the width” no tiene evidencia: el único diagnóstico (fase global libre vs T_rel, ≤1.5 %) la desmiente. Presentarla como hipótesis o quitarla; la segunda razón (autoridad limitada de q) sí está medida.

### Observaciones [MENOR] de código, experimentos y reproducibilidad

**O13 [MENOR] La limitación de la caja periódica no figura en Resumen/Conclusiones** (C12). J\* del vórtice cambia 4.3 % entre R=20 y R=40 (07:§7.9) y T(q≡5) 12 %; poner una oración en las Conclusiones y, preferentemente, en 7.1 (no solo al final de 7.9). Aclarar que el haz gaussiano de 7.9 es insensible a R (ancho idéntico a 5 cifras).

**O14 [MENOR] Algoritmo 1 del texto vs `optim.fbsm_armijo`** (05:42–58 vs `optim.py:74-76,133,160`; C6). Texto: parada absoluta ‖d_k‖_a≤ε, γ genérico, α genérico; código: parada relativa ρ≤rtol·ρ(q_ini), γ=1/2 y σ(α)=1e-4 fijos, no declarados. La tabla “sweep” rotula “median η_k (Algorithm 1)” pero `exp_07_barrido.py:38` calcula con Armijo **simple** (retroceso desde η=1, `warm_start=False`). Declarar α, γ y el criterio, y rotular “plain Armijo” o recalcular con `warm_start=True`.

**O15 [MENOR] Parámetros y versiones faltan en el artículo** (C7). Constantes de SPG (memoria 10, γ=1e-4, τ∈[1e-10,1e10], paso inicial 1/(2κ)), de L-BFGS-B (maxcor=20, ftol=1e-16, gtol=1e-14; presupuestos 400/600/800/1500) y versiones de numpy/scipy/python: ponerlos en 7.3 o en una tabla del apéndice (están en `params.json`/README).

**O16 [MENOR] Cifras del texto sin salida guardada** (C9). T(q≡5)=397.4 y 14.86 (07:§7.5) no están en ninguna salida de `resultados/`; son correctas (397.38, 14.8563). Agregarlas al `summary.json` de `exp_02_kappa` (el README afirma que todo número sale de un script).

**O17 [MENOR] Huecos de la suite de tests** (C8). La prueba de mutaciones muestra que sobreviven (i) el factor del paso de Φ (1/κ en vez de 1/(2κ), `obstacle.py:186`) y (ii) las esquinas de la rigidez 1/Δ→2/Δ en extremo libre (`grid.py:117`): `test_phi_is_descent_direction` corre con 100 % de nodos en las cotas y `test_sobolev_gradient` solo con `bc="fixed"`; la rigidez está duplicada (`grid.py:109-126` y `obstacle.py:25-39`) sin test que las acople. Agregar: Φ(q)=solución de K r=b/κ con cotas inactivas (igualdad); `sobolev_gradient` con `bc="free"` contra `solve(K_FF)`; el umbral 1e-6 de `test_gradient_vs_finite_differences` sin justificación (30× de margen). Opcional: test de regresión de valores contra `contraste_G1_vs_indep.py`.

**O18 [MENOR] Casos de 7.6 y ν=20 elegidos por exploración** (C10). El caso (b) con caja [4.7,5.3], κ=1e-4 es el candidato 14; con la caja [4,8] ninguno de 13 candidatos activa ambas cotas. Decirlo en una frase (“chosen among candidates explored at N=64”); lo mismo con ν=20 y a=1.9916 en 7.9.

**O19 [MENOR] Los “dos métodos independientes” comparten el gradiente** (C14). El acuerdo SPG-H¹/L-BFGS-B valida optimizadores, no el gradiente, que está validado por Taylor/FD y por la implementación independiente del Grupo 2. Decirlo en 7.3.

**O20 [MENOR] README y modo `--quick`** (C15). El modo no produce resultados convergidos (E8: 0.55 vs 0.993) y tarda ~19 min: avisar “smoke test, no interpretar”. El tiempo de E0 (~2 min) no coincide con “~1 min” del README.

**O21 [MENOR] Evidencia de recuperación con continuación en κ** (C18). Con continuación (cada κ arranca del anterior) e_rel baja 0.25→0.11→0.077 para κ=1e-5, 1e-6, 1e-7 (733/1148/668 gradientes de L-BFGS-B) con T→1.7e-9: el dato sí contiene la información a costa de κ→0. Puede reemplazar la frase “for κ=1e-5 neither method attained the tolerance within 1500 gradient evaluations”.

**O22 [MENOR] Higiene del repositorio** (C16). `tangent_check.log` versionado pese a `*.log` en `.gitignore`; `Paper AMOP publicado.pdf` (PDF editorial) en un repositorio público: revisar derechos de redistribución; cuadernos originales (4.5 MB) podrían ir a un release.

**O23 [MENOR/INFO] Discretización temporal** (C17). Con nz=400 el J del Grupo 1 tiene error relativo 3.4e-6 frente al límite convergido (RK4 más fino y Strang); ninguna conclusión depende de ello; una frase en 7.9.

(Del informe de código, también aceptables sin cambio: la prueba de mutaciones detecta 10/12; instalación limpia sin warnings.)

## D. Bibliografía (prioridad 5)

Entorno sin acceso a Crossref/doi.org: verifiqué por búsqueda web. **Confirmadas con el dato citado:** Peccianti2006 (Nat. Phys. 2, 737–742, doi 10.1038/nphys427, “Tunable refraction and reflection of self-confined light beams”), AssantoSmythXia2012 (JNOPM 21(3), 1250033, doi 10.1142/S0218863512500336), MacNeilSmythAssanto2014 (Physica D 284, 1–15), PanayotarosMarchant2014 (Physica D 268, 106–117, “Solitary waves in nematic liquid crystals”), Turitsyn1985 (TMF 64(2), 226–232; ‘Spatial dispersion of nonlinearity and stability of multidimensional solitons’; respalda la frase donde se cita: la no localidad estabiliza solitones multidimensionales), BorgnaPanayotarosRialSanchez2018 (Nonlinearity 31, 1535, “Optical solitons in nematic liquid crystals: model with saturation effects”), HintermullerItoKunisch2002 (título y DOI; volumen/páginas sin registro primario, el Grupo 1 ya lo anota). **No pude confirmar** BorgnaPanayotarosRialSanchez2020 (Physica D 408, “arbitrary deviation angle model”): solo encontré referencias a un trabajo posterior de ese tipo en resúmenes de congresos; es un trabajo propio, las autoras pueden confirmar volumen/artículo/DOI directamente. El resto de las 41 entradas (libros, SIAM, ACM, IEEE, Nature, Phys. Rev., etc.) son consistentes con lo que conozco (autores, revista, año, volumen) pero **no las re-verifiqué independientemente** en este entorno.

**O24 [MENOR]** Ver O12 (atribuciones de [AssantoSmythXia2012] y [MacNeilSmythAssanto2014]). **O25 [MENOR]** Confirmar [BPRS2020] como se dice arriba (el Grupo 1 anotó una verificación por repositorios que mi búsqueda no reprodujo). **O11** (alcance de la cita de HIK2002 para terminación finita bilateral).

## E. Uso del azul / negro (prioridad 7, muestreo)

Comparé las líneas negras de las 9 secciones con el borrador (similitud ≥0.85) y las entradas de `CAMBIOS.md` (§2 y §3): coinciden. En negro quedan solo traducciones del borrador y estructuras de entornos; los cambios de contenido (hipótesis (4.9), ítems (ii)–(iv) del Teo. 4.4, Lemas 4.8–4.10, `g(z)`, Fatou→s.c.i. débil, “barrier”→“penalty”, `ℓ`, `ϖ`) están en azul y listados en CAMBIOS.md. Observaciones: (1) el Corolario 4.3 conserva su texto negro con “therefore the variational inequality” (O5); (2) ya no hay `\textcolor{red}` ni TODO salvo el de autoría; (3) los dos PDFs compilan (40 pp. cada uno, sin “??”). No hallé cambios de sentido sin marcar.

## F. Extensión (prioridad 6): 40 pp.

Recortes que recomiendo, en este orden: (1) **a un apéndice**: §6.4 (flujo penalizado con Lie–Trotter del borrador) con el párrafo de 7.2 y la tabla `lie_trotter_error`, conservando en el cuerpo 3–4 líneas (nombre correcto “penalización”, fórmula de la solución exacta del paso lineal, el sesgo O(δt) del punto fijo y el criterio de parada |Δq|/δt); ahorra ~3–4 páginas; (2) **a un apéndice**: las tablas de verificación de 7.2 (`e0_mass_residual`, `e0_arrow4_closed_form`) y la tabla de dependencia de malla (`art_mesh`), dejando las cifras principales en el texto; ~1.5 páginas; (3) condensar 7.9 (Table box en el cuerpo, resto a apéndice) y el Remark 3.6 (hamiltoniano) a 3 líneas. No recomiendo mover las demostraciones del Teo. 4.4 (son la contribución central (2)); sí se puede pasar a apéndice la prueba del Lema 4.7 (η), que es estándar. Estimación: 40 → ~32 páginas. Las normas de longitud de JOTA no son verificables desde aquí (D6).

## G. Lo que está bien

- Corrección explícita del error de AMOP, con origen exacto, alcance y tono apropiados; verificada por tres vías (deducción propia, mi código, código del Grupo 1).
- Teoría unificada para extremo libre/fijo y teorema de regularidad más fuerte que el del borrador (W^{2,∞}, signos de g, contraejemplo).
- La interpretación del barrido como gradiente proyectado de Sobolev y su convergencia (Teo. 5.3) son contribuciones genuinas y están bien demostradas.
- Honestidad de los experimentos: el texto reporta que el gemelo no recupera q_ref, que el Algoritmo 1 es lento, que el barrido puro solo funciona para κ grande, que el gaussiano logra una fracción del cambio de ancho, y que R=20 no está convergido. Los resultados negativos están en el cuerpo y no escondidos.
- Reproducibilidad bit a bit y tablas regenerables desde las salidas; paquete y README claros; 46 tests.

## H. Índice de observaciones por severidad

- **BLOQUEANTE (0).**
- **MAYOR (3):** O1 (evidencia débil/tautológica de C¹, ∫g=0, condición natural), O2 (cola del espectro GN), O3 (cuatro frases que exceden los datos).
- **MENOR (22):** O4–O12 (matemática y atribuciones), O13–O23 (código/experimentos/reproducibilidad, incluidas C14 y C18 del informe de código como informativas), O24–O25 (bibliografía).
