# Revisión de la versión v2 (Grupo 2, ronda 2 de 3, focalizada)

fecha: 2026-12-02
versión revisada: `articulo/articulo_v2.pdf` y `articulo_v2_limpio.pdf` (43 pp.: 34 de cuerpo + apéndices A–D + referencias; ambos sin “??”), commit abc9412
revisores: matemático revisor (líder) y programador revisor (informe completo y reproducible en `revision/revision_codigo_v2/informe_codigo_v2.md`, observaciones CN1–CN10)
etiquetas: [BLOQUEANTE] / [MAYOR] / [MENOR]

## Veredicto: APROBADO

Las 25 observaciones de la ronda 1 (3 mayores incluidas) están resueltas; ninguna quedó sin resolver y solo O25 (ya acordada con el Coordinador) y la parte de repositorio de O22 quedan en manos de las autoras. No encontré observaciones nuevas [MAYOR] ni [BLOQUEANTE]. Quedan **15 menores nuevos o residuales** (todos de redacción, de precisión de una cifra o de documentación), listados al final para cerrarlos en la versión final sin otra ronda.

## Resumen para el Coordinador

- Bloqueantes: 0. Mayores: 0. Menores nuevos/residuales: 15 (N1–N5 míos, CN1–CN10 del código).
- Seguimiento: O1–O25: 23 resueltas, 2 resueltas parcialmente por decisión externa (O22: PDF de AMOP y cuadernos fuera de `articulo/`; O25: [BPRS2020] sin dato confirmado, anotado en PENDIENTES). C1–C18 del informe de código: 17 resueltas y 1 parcial (C16, la misma de O22).
- Código: 54 tests en 40 s sin warnings; el paquete `nematicon_oc` **no cambió** entre v1 y v2 (git diff vacío); mutaciones: 17 inyectadas, 17 detectadas (las dos que sobrevivían en v1 ahora las detectan solo los tests nuevos); re-contraste con mi implementación independiente (15 casos, N=64/128, extremo libre y fijo): J ≤3e-14, gradiente nodal ≤2.4e-14, dJ ≤1.5e-14.
- Experimentos tocados: 92 comparaciones idénticas a lo guardado (E9, E10, E7 κ=80/65/50, espectro GN, T0, exp_05(vi), J_vs_nz); las 10 tablas `art_*.tex` se regeneran byte a byte; `run_all.py --quick` termina OK (12/12, 1203 s secuencial con carga).
- El texto afirma ahora solo lo que muestran los datos (O1, O3, O21 verificados).

## A. Seguimiento punto por punto de O1–O25

Resuelta = el cambio pedido está hecho y lo comprobé en el texto y/o en las salidas.

| Obs. | Estado | Comprobación |
|---|---|---|
| **O1** (evidencia C¹, ∫g, condición natural) | **Resuelta** | La evidencia débil (columnas de pendientes, “incertidumbre 0.4”, tabla de la última celda) se retiró y se reemplazó por `exp_09_regularidad`: el programador revisor la reprodujo con soluciones independientes: cero del ajuste de q̇ a ≤0.466 celdas en los 17 extremos (diferencia con el Grupo 1: 0.000 celdas); ∫g=+0.083/−0.100/−0.004 (igual a lo del texto); q̇(ζ) extrapolada: razón ≈4 (lineal) y 4.5–5.8 (cuadrática) en extremo libre, O(1) en extremo fijo. §7.8 reconoce explícitamente que la pendiente de la última celda es una tautología. Redacción “consistent with”; §7.6 dice que tres mallas no son un estudio de convergencia. Ver CN6 y N6 (precisiones). |
| **O2** (espectro GN) | **Resuelta** | Richardson con pasos 1e-3, 5e-4, 2.5e-4 y solo 15 autovalores fiables. μ₁…μ₇ = 153, 2.41e-2, 1.80e-4, 4.14e-5, 1.98e-7, 1.08e-7, 2.2e-9: coinciden con los míos (4.135e-5, 1.98e-7, 1.08e-7, 2.2e-9) y el programador revisor los confirma hasta k=12 con otros dos cálculos (≥4 cifras). Se declara que son valores de Ritz en 30 modos seno y que μ₃ es frontera en κ=1e-4 (ver CN7 para κ=1e-2). |
| **O3** (cuatro frases) | **Resuelta** | (a) L-BFGS-B “paró por su propio criterio”, SPG no convergió, el caso (b) no tiene verificación cruzada: correcto. (b) La regla de marcas muestra un control por fila y ρ/ρ₀ de ese control: el programador reimplementó la regla sobre 29 JSON y coinciden todas las celdas y marcas. (c) κ=80 converge (2κc=131.8), κ=65 y 50 no: μ_max independiente = 131.81/132.25/132.81, que da 2κc con 0.01 %; κ=65 es linealmente inestable (multiplicador −1.017) y su no convergencia no depende del presupuesto; la frase “threshold between 65 and 80, in agreement with μ_max/2≈66” es correcta (ver CN5/N5 para dos precisiones). (d) la explicación por la fase se cambió a “no cuantificamos” con el dato del 1.5 %. |
| **O4** (Remark 3.5) | **Resuelta** | Lista completa (38a), (38c), (39a), (40)–(42), (43a), (43c), (44d), (44f), (44g) y frase sobre T\* exacta. |
| **O5** (Cor. 4.3) | **Resuelta** | “with g frozen; an optimal control corresponds to a fixed point, g=g[q\*]” en azul. |
| **O6** (Remark 5.4) | **Resuelta** | “covered if”, α<1/2, “scales like 1/κ for fixed R”; agrega el criterio local formal μ_max<2κ (la linealización de Φ es −H/(2κ): verificado, y μ_max es radio espectral). |
| **O7** (alcance del teorema) | **Resuelta** | Resumen: “converges, up to subsequences”; §7.3 dice que SPG-H¹ y L-BFGS-B no están cubiertos por el Teo. 5.3. No agregaron el Remark opcional sobre la teoría de SPG: su razón (el gradiente no es exactamente el de J_h) es válida; lo doy por cerrado. |
| **O8** (Lema 5.2) | **Resuelta** | Escribe (26) y la cota de H² (Cor. 2 de AMOP) y la lista de dependencias de las constantes; verificado contra el PDF de AMOP. |
| **O9** (Remark 4.11) | **Resuelta** | “apply verbatim away from that endpoint” con la explicación de qué lemas usan qué. |
| **O10** (Remark 3.6) | **Resuelta** | “principal part conservative; the coupling does not preserve the L² norm”, condensado. |
| **O11** (PDAS bilateral) | **Resuelta** | Ya no se afirma terminación finita en general; “in all our computations it terminated after finitely many iterations …”. Intro ajustada. |
| **O12/O24** (atribuciones) | **Resuelta** | Peccianti 2004/2006 experimentales; AssantoSmythXia2012 teórico; Panayotaros–Marchant (existencia) y MacNeil–Smyth–Assanto (soluciones exactas/aproximadas) correctamente separados. |
| **O13** (caja R=20) | **Resuelta** | Declarada en §7.1, §7.9 y Conclusiones; dato nuevo: el haz gaussiano es insensible a R (2·10⁻⁸). Ver N1. |
| **O14** (Alg. 1 vs código) | **Resuelta** | α=1e-4, γ=1/2 y ε relativo en Apéndice D (comprobados contra `params.json` y el código); la mediana de η del barrido ahora usa arranque en caliente (el programador revisor la reprodujo). |
| **O15** (parámetros) | **Resuelta** | Apéndice D coincide con el código (SPG memoria 10, 1e-4, [1e-10,1e10], τ₀=1/(2κ); L-BFGS-B 20 pares, 1e-16, 1e-14; presupuestos; versiones). Detalles: CN8, CN9. |
| **O16** (T(q≡5) sin salida) | **Resuelta** | 397.380 y 14.856 en `exp_02_kappa/summary.json` y `T0.json` (recalculados: idénticos). |
| **O17** (tests) | **Resuelta** | 54 tests; `test_stiffness_phi.py` cierra los dos huecos: las mutaciones (paso 1/κ en Φ; esquina 2/Δ) ahora fallan 2 y 4 tests, ninguno de la suite previa. 17/17 mutaciones detectadas. El test de regresión contra mi implementación (opcional) no se agregó: lo doy por cerrado. |
| **O18** (casos por exploración) | **Resuelta** | Dicho en §7.6; ver CN10 para una precisión (“the first”, no “the only”). |
| **O19** (gradiente compartido) | **Resuelta** | §7.3: “agreement validates the optimization but not the gradient”. |
| **O20** (README/--quick) | **Resuelta** | “smoke test, no interpretar”; tiempo de E0 corregido. Restos de documentación: CN1, CN3. |
| **O21** (continuación en κ) | **Resuelta** | e_rel 0.246/0.112/0.074 (mi ronda 1: 0.25/0.11/0.077) con 1035/1461/1502 gradientes; el texto declara que son minimizadores aproximados y que κ=1e-7 paró por presupuesto. No sobrerreclama en lo medido; ver CN4 y N4 para dos precisiones. |
| **O22** (higiene) | **Resuelta en lo que le corresponde al Grupo 1** | `tangent_check_salida.txt` (sin `.log`). El PDF editorial de AMOP y los cuadernos originales siguen en el repositorio público, fuera de `articulo/`: decisión de las autoras (anotado en PENDIENTES). |
| **O23** (error en nz) | **Resuelta** | 5·10⁻⁷ en el caso de prueba del Grupo 1 (el 3.4·10⁻⁶ mío es para otro control): la explicación es correcta. |
| **O25** ([BPRS2020]) | **Resuelta por acuerdo** | Entrada mínima y discrepancia con la ref. [3] de AMOP anotada en PENDIENTES y BIBLIOGRAFIA_VERIFICADA; las autoras deben dar el dato correcto. Sigo sin poder confirmarla. |

## B. Texto nuevo o movido en v2 (apéndices incluidos)

- **Traslados.** §6.4 (flujo penalizado) → Apéndice A; Lema 4.7 (η) → Apéndice B; tablas secundarias → Apéndice C; parámetros → Apéndice D. Compilan sin “??”, las referencias cruzadas funcionan (Lema 4.7 → “Appendix B”; Intro → “Appendix A”; §7.2 → “Appendix C”). Ningún enunciado quedó sin contexto: el Lema 4.7 mantiene su enunciado en el cuerpo y su demostración se remite al Apéndice B; §6.3 conserva un párrafo azul que resume el Apéndice A con la cifra “7.5 a 250 veces menos preciso” que sale de la tabla del apéndice.
- **Azul/negro.** El texto negro movido (apéndices A y B) sigue siendo la traducción fiel del borrador; lo agregado por el Grupo 1 está en azul; CAMBIOS.md §6 lo describe y lo comprobé (solo el Cor. 4.3 recibió texto azul adicional dentro de un enunciado negro).
- **Teoría tocada**: Remarks 3.5, 3.6, 4.11, 5.4, Lema 5.2 y §6.3: leídos; correctos.
- **Resumen, Introducción y Conclusiones (lectura final de árbitro).** El Resumen dice ahora “converges, up to subsequences”; la Introducción ya no sobrerreclama terminación finita ni atribuciones; las Conclusiones declaran el umbral del barrido solo para el problema probado y la limitación de la caja periódica. No hay afirmaciones que excedan los datos, salvo las precisiones N1 y N4.
- **Extensión.** 43 pp. totales (34 de cuerpo): el Grupo 1 no llegó a 32 por el contenido nuevo pedido. Mi recomendación (punto 7 del Coordinador): pasar a apéndice la deducción de la inversión de z (§6.2) **sí** (es texto negro del borrador, ≈1 página, que la discretización de §6.3 vuelve innecesaria: basta una referencia a que el costado hacia atrás se integra con paso negativo); **mantener el haz gaussiano en el cuerpo** (es el único experimento con motivación física y la honestidad del resultado limitado aporta); lo que sobra: el párrafo de “Dependence of the iterations on the control mesh” aparece dos veces (§7.9 y Apéndice C) → dejarlo solo en el apéndice (N2). Con eso el cuerpo baja a unas 32–33 páginas.

## C. Observaciones nuevas / residuales (todas [MENOR]; para la versión final)

Mías:
- **N1 [MENOR] Conclusiones y §7.1: “does not affect the comparison of the methods”.** El efecto de R=20 se midió en el gemelo (J\*, q\*) y en el haz gaussiano; no se midió en el barrido puro ni en la comparación de métodos (problema A con vórtice). Decir “as far as we tested (twin problem and Gaussian beam)” o quitar “nor the comparison of the methods”.
- **N2 [MENOR] Duplicación.** El párrafo “Dependence of the iterations on the control mesh” (y parte de “Optimal control”) está casi completo en §7.9 y otra vez en el Apéndice C: dejarlo una vez (ahorra ~0.3 pp.).
- **N3 [MENOR] Sobrecarga del símbolo λ.** En v2 λ pasó a ser el multiplicador continuo (Remark 4.5) y el discreto (§6.3), pero λ_k (autovalores de la serie de senos, Apéndice A) y λ_± (Apéndice B) siguen usándose: usar otro símbolo para el multiplicador (p. ej. ϰ o ν_c) o para λ_k, λ_±.
- **N4 [MENOR] §7.4, “can be extracted … e_rel=0.074”.** Con error relativo 7 % después de 1500 gradientes y sin convergencia del criterio, “extracted” es fuerte: decir “partially recovered” o “the error decreases to 0.074”; y quitar el segundo decimal (0.077 en mi corrida): ver CN4.
- **N5 [MENOR] §7.10, “in agreement with the prediction”.** Aclarar que μ_max≈131 se estima en cada κ con 2κc (consistencia interna: 2κc es constante entre κ) y que el cálculo independiente por Hessiano (el programador revisor obtuvo 131.8/132.3/132.8) lo confirma sin circularidad; y que κ=65 está a 1.4 % del umbral lineal μ_max/2 (CN5). El experimento distingue “≤65 no, ≥80 sí”, no el umbral exacto.
- **N6 [MENOR] §7.6, sensibilidad de la prueba de C¹.** La frase “would detect a discontinuity of q̇ of the size of the slopes in the layers” es correcta pero conservadora: la sensibilidad real es ≳ gΔ/2 (≈4–8 en el caso (a), que es 10–20 % de las pendientes); ver CN6 (depende de la ventana: x₀ máx = 0.47/0.64/0.92/1.34 celdas con 3/4/5/6 celdas de ajuste). Declarar la ventana usada (3 celdas) y esta sensibilidad.

Del programador revisor (detalle en `informe_codigo_v2.md`):
- **CN1** README dice “~46 tests, ~30 s”: hoy 54 y ~40 s; falta el tiempo secuencial de `--quick` (1203 s).
- **CN2** §7.8: “between 4.6 and 5.8” es 4.5–5.8 (mínimo 4.536).
- **CN3** `ESPECIFICACION.md` es el diseño inicial (caja [4.6,5.6], N=256, etc.) y no lo advierte: agregar una nota o actualizarlo.
- **CN4** κ=1e-7 terminó por presupuesto (ρ/ρ₀=0.24 respecto del arranque): “0.074” no está estabilizado y “2·10⁻⁸” no tiene escala.
- **CN5** precisar que κ=65 está a 1.4 % del umbral lineal.
- **CN6** sensibilidad de la prueba de C¹ y ventana de ajuste (ver N6).
- **CN7** κ=1e-2 también es frontera en el conteo de modos (μ₂=1.21·2κ).
- **CN8** tiempos del Apéndice D (0.4/1.3 s) son de máquina cargada; sin carga 0.16/0.61 s.
- **CN9** faltan en el Apéndice D los presupuestos/tolerancias de E9 (L-BFGS-B ρ rel. 1e-9, 800 gradientes; 1e-8, 400); L-BFGS-B terminó ABNORMAL en el caso (b) nc=400 con ρ absoluto 4e-9.
- **CN10** §7.6: “case (b) is the only candidate in which both bounds became active” → “the first”: la exploración probó 14 de 16 candidatos y se detuvo al primero claro.

(El informe de código lista además tres puntos informativos —provisión de tiempos de pared como cotas superiores, E9/E10 recomputados con arranque en caliente desde las soluciones guardadas, μ_max respalda el umbral lineal y no la dinámica no lineal— ya reflejados arriba.)

## D. Respuestas a los siete puntos del Coordinador

1. **O1(a), caso (a).** La evidencia nueva alcanza para lo que el texto afirma hoy (“consistent with”, “no es un estudio de convergencia”, “detectaría una discontinuidad del tamaño de las pendientes en las capas”). El decrecimiento no monótono entre nc=200 y 400 está declarado y no se afirma O(Δ). Para afirmar menos o más: N6/CN6.
2. **O3(c).** La redacción coincide con los datos (80 converge; 65 y 50 no) y con la teoría (κ=65 linealmente inestable). Ver N5/CN5.
3. **O21.** Presentado sin sobrerreclamar lo medido; precisiones en N4/CN4.
4. **O11, O7, O17.** Cerrados. Los dos opcionales no agregados no son necesarios.
5. **Diferencias con cifras mías.** Aceptadas: 5·10⁻⁷ (caso del Grupo 1) frente a 3.4·10⁻⁶ (mi control, más rugoso); mediana de η con arranque en caliente reproducida.
6. **`run_all.py --quick`.** Corrido por el programador revisor: EXIT=0, 12/12 (pytest + 11 experimentos), 1203 s secuencial con carga. No interpretar resultados (modo quick).
7. **Extensión.** Ver §B arriba.

## E. Lo que no verifiqué

LaTeX/PDF (solo leí los PDFs ya compilados y busqué “??”); bibliografía (sin cambios relevantes desde la ronda 1); E3/E4/E6/E8/E5(i–v) y E1/E2 no se rehicieron desde cero esta ronda (sin cambios de código); E9/E10 se recomputaron con arranque en caliente desde las soluciones guardadas, no desde q≡5; los tiempos de pared son cotas superiores (3–6 procesos en 4 núcleos).

## F. Lo que está bien (adicional a la ronda 1)

El Grupo 1 respondió a cada observación con evidencia y sin rechazos infundados; reemplazó evidencia débil por pruebas genuinas (la prueba de extrapolación en extremo libre vs. fijo discrimina); declaró lo que no se pudo hacer; el código no se tocó salvo tests y experimentos; la reproducibilidad (tablas byte a byte, 92 comparaciones idénticas) se mantiene.
