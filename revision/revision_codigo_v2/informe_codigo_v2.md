# Informe del programador revisor (Grupo 2) — código y resultados numéricos, ronda 2 (v2, revisión focalizada)

Alcance: `articulo/codigo/` (v2 = HEAD tras el commit `2bf6ad8` de v1), `articulo/resultados/`, y su uso en `articulo/secciones/07_experimentos.tex`, `09_apendices.tex` (Apéndice D), `00_resumen.tex`, `08_conclusiones.tex`, más `articulo/RESPUESTA_REVISION_v1.md` y `articulo/CAMBIOS.md` §6.
Todo lo que sigue fue ejecutado por mí; scripts y salidas están en `revision/revision_codigo_v2/` (se citan en cada punto). No modifiqué `articulo/`: todas las corridas se hicieron sobre **copias** del código/resultados en el directorio temporal de la sesión.
Entorno: Python 3.13.18, numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, pytest 9.2.0 (venv limpio, `pip install -r articulo/codigo/requirements.txt`), 4 núcleos, 1 hilo por proceso. Las corridas largas compartieron CPU (hasta 6 procesos en 4 núcleos), así que los tiempos de pared de este informe son cotas superiores.
Nota de uso: los scripts de esta carpeta asumen la estructura `<raíz>/articulo/{codigo,resultados}` y `<raíz>/revision/{herramientas,revision_codigo_v2}`; yo los corrí sobre una raíz de trabajo en scratch (enlace simbólico a la copia del código). Ejecutados desde el repositorio escribirían solo `__pycache__` (ignorado por git).

## 1. Resumen ejecutivo

1. **Conclusión: el código y los resultados numéricos de v2 son correctos y reproducibles; no encontré bloqueantes ni mayores. 0 [BLOQUEANTE], 0 [MAYOR], 10 [MENOR] nuevos (CN1–CN10), 3 informativos.** El paquete `nematicon_oc` **no cambió** entre v1 y v2 (`git diff --stat 2bf6ad8 HEAD -- articulo/codigo/nematicon_oc` vacío); mi contraste independiente (J, gradiente nodal, dJ[δq]; 15 casos) reproduce **bit a bit** el de la ronda 1 (diferencias ≤3.1e-14).
2. **Tests: 54/54 en 40 s, 0 warnings.** Los tests nuevos cierran los dos huecos de la ronda 1: las mutaciones «paso de Φ = 1/κ» y «esquinas de rigidez 2/Δ» (que sobrevivían) ahora son **detectadas** (por `test_phi_equals_linear_solution_when_bounds_inactive` y otros tres tests nuevos); probé 17 mutaciones en total y **todas** son detectadas.
3. **Todo lo nuevo se reproduce bit a bit** desde los scripts (exp_09, exp_10, exp_07 κ=80/65/50, espectro GN, T0, exp_05(vi), exp_00 J_vs_nz); las 10 tablas `art_*.tex` se regeneran byte a byte; `run_all.py --quick` termina OK (pytest + 11 experimentos, 1203 s secuencial).
4. **Mi validación independiente respalda lo que el texto afirma** sobre: el espectro de Gauss–Newton (dos métodos independientes, uno de ellos sin adjunto: coinciden con el G1 a ≥4 cifras hasta k=12), los 17 extremos de contacto (cruce por cero idéntico a 3 decimales), ∫g, la pendiente extrapolada en ζ (libre vs fijo) y el umbral del barrido (μ_max mío = 131.8/132.3/132.8 en κ=80/65/50). Los matices (todos MENOR) son de redacción y de documentación: p. ej. el rango «4.6–5.8» del ajuste cuadrático es 4.5–5.8, κ=10⁻⁷ de la continuación está sin converger (e_rel 0.074 vs 0.077 mío), README con «~46 tests».
5. **C1–C18:** 17 resueltas y 1 parcial (C16: PDF de AMOP y cuadernos fuera de `articulo/`, a cargo de las autoras; C17 y C18 eran informativas y quedaron cubiertas). Detalle en §7.

---

## 2. Instalación y suite (tarea 1)

| comprobación | resultado | archivo |
|---|---|---|
| `pip install -r requirements.txt` en venv limpio | OK (numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, pytest 9.2.0) | — |
| `pytest tests -q -W default --durations=8` | **54 passed en 40.10 s** (41.3 s de reloj; 3 procesos más corrían a la vez); **0 warnings** | `pytest_v2.txt` |
| README: «~30 s» (l.16) y «~46 tests, ~30 s» (l.46) | desactualizado: 54 tests, ~40 s (→ CN1) | |
| `git diff --stat 2bf6ad8 HEAD -- articulo/codigo` | 15 archivos; **ninguno** en `nematicon_oc/` | §3 |

### 2.1 Tests nuevos o modificados (`git diff 2bf6ad8 HEAD -- articulo/codigo/tests`)
- `test_gradient.py`: (i) docstring que justifica el umbral 1e-6 (margen ~30×; coincide con mi medición de la ronda 1); (ii) nuevo `test_gradient_rough_control[free|fixed]`: control rugoso, tolerancia 1e-3 con error medido 2.2e-4/3.1e-4 (margen ~3×); es el test (iii) que yo había sugerido.
- `test_stiffness_phi.py` (nuevo, 8 casos): `test_phi_equals_linear_solution_when_bounds_inactive[free|fixed]` (κ=1e4, cotas inactivas: Φ(q) = solución de `K_FF p = b_F/κ − K_FD q_D` con rigidez densa ensamblada elemento a elemento, tolerancia 1e-12, y comprobación de no vacuidad |Φ(q)−q|>1e-7); `test_sobolev_gradient_matches_dense_solve[free|fixed]`; `test_the_two_stiffness_implementations_agree[free|fixed]` (acopla `grid.ControlMesh` y `obstacle`, banda y matvec, contra la densa).
- Los tres huecos de C8 quedan cubiertos: (i) Φ con igualdad, (ii) `sobolev_gradient` con `bc="free"` contra `solve` denso, (iii) las dos copias de la rigidez acopladas.

### 2.2 Mutaciones (tarea 1; `mutacion_v2.py`, `mutacion_detalle_v2.py`)
Copia del código v2 en scratch, un error plausible por vez, suite completa (`-x`) → `mutacion_v2_salida.txt`, `mutacion_v2_resultados.json`. Las 12 mutaciones de la ronda 1 más 5 nuevas:

| mutación | v1 | v2 | test que la mata primero |
|---|---|---|---|
| M1–M6, M9, M12 (adjunto, Simpson, índices, propagador, estado, masa) | detectada | detectada | `test_gradient_vs_finite_differences` |
| M3 factor 2κ, M10 Armijo, M11 signo PDAS | detectada | detectada | gradiente / `test_fbsm_armijo_monotone` / `test_tridiagonal_equals_discrete_dst_to_roundoff` |
| **M7** Φ: `s/(2κ)`→`s/κ` | **sobrevivía** | **DETECTADA** | `test_phi_equals_linear_solution_when_bounds_inactive[free]` |
| **M8** `grid.py` esquinas `1/Δ`→`2/Δ` | **sobrevivía** | **DETECTADA** | idem |
| M7b Φ con `s/(4κ)` | — | detectada | idem |
| M8b `obstacle.py` esquinas →`2/Δ` | — | detectada | `test_no_contact_closed_form[free]` (suite previa) |
| M8c `grid.py` solo la esquina final `0.5/Δ` | — | detectada | `test_phi_equals_linear_solution…` |
| M13/M14 matvec de la rigidez (último elemento ×1.1) en `obstacle.py` / `grid.py` | — | detectadas | `test_pdas_vs_independent_comparators[fixed]` / gradiente |

Detalle sin `-x` (¿qué tests nuevos son los que cierran el hueco?): M7 → 2 fallos, **los dos nuevos** (`…inactive[free]`, `[fixed]`), 0 de la suite previa; M8 → 4 fallos, **los cuatro nuevos** (Φ[free], sobolev[free], rigidez[free], rigidez[fixed]); M8b → 8 fallos (5 de la suite previa: la copia de `obstacle.py` ya estaba cubierta en v1; 3 nuevos). Es decir: el hueco de v1 estaba solo en la copia de `grid.py` y en el factor de Φ, y ambos los cierra únicamente el archivo nuevo → **O17/C8: resuelta, verificada por mutación** (`mutacion_detalle_v2_salida.txt`).

---

## 3. Cambios de lógica entre v1 y v2 (tarea 2)

`git diff --name-only 2bf6ad8 HEAD -- articulo/codigo`: NOTAS_PROGRAMADOR.md, README.md, `experiments/{_common,exp_00,exp_01,exp_02,exp_05,exp_07,exp_09(nuevo),exp_10(nuevo),parametros_optimizadores(nuevo),tablas_articulo}.py`, `run_all.py`, `tests/{test_gradient,test_stiffness_phi(nuevo)}.py`. **`nematicon_oc/` (estado, adjunto, gradiente, obstáculo, optimizadores, malla): 0 archivos cambiados.**

Lista de TODOS los cambios de lógica (no documentación) y su posible efecto sobre resultados:

| archivo | cambio | ¿afecta resultados guardados? |
|---|---|---|
| `_common.py` | nueva `proj_grad_norm` (norma sup del gradiente nodal proyectado) | no; solo diagnóstico de E9/E10 |
| `exp_00_verificacion.py` | calcula además `J_h` vs `nz_ref=3200` → `J_vs_nz.json` | no (clave nueva; el resto idéntico: reproducido) |
| `exp_01_gemelo.py` | espectro GN: 3 pasos ε (1e-3, 5e-4, 2.5e-4), Richardson R1/R2, máscara de autovalores fiables (|R1−R2|≤10 %); tabla `e1_gn_modes` con columnas μ_k/2κ | cambia **solo** `gn_spectrum.*`, figura 5-derecha y `e1_gn_modes.tex` (esperado; verificado en §4b) |
| `exp_02_kappa.py` | T0=T(q≡5) por blanco → claves `T0`, `T0_rel`, `T0.json` | no (claves nuevas) |
| `exp_05_convergencia.py` | nueva parte (vi): ancho RMS del haz gaussiano para R=20,30,40 | no (parte nueva) |
| `exp_07_barrido.py` | κ=80,65,50 con 400 iteraciones; corre además Armijo con arranque en caliente (mediana `eta_median_warm`); filas ordenadas por κ decreciente; columnas `n_iterations` | los κ previos se reutilizan de caché (idénticos a v1); la columna de η de la tabla ahora usa arranque en caliente (cambio declarado, O14) |
| `tablas_articulo.py` | `shown()`: un solo control por fila y **todas** las columnas (ρ/ρ₀, T, J, q, marcas) de ese control; `table_regularity`, `table_free` (nueva tabla `art_free_slope` con E9c), filtros `KAPPAS_ARTICLE`, `SWEEP_KAPPAS`; `table_contact` sin pendientes | **sí, intencional** (O3b/O1): cambian celdas ρ/ρ₀ y marcas de `art_twin/kappa/physical`; verificado en §5 |
| `run_all.py` | `DEPS` para exp_09/exp_10; escribe `parametros_optimizadores.json` | no |
| `exp_09`, `exp_10`, `parametros_optimizadores.py` | nuevos | evidencia nueva (§4) |

Ningún cambio altera la física, el estado, el adjunto ni los optimizadores. Contraste independiente sobre el código v2 (`contraste_G1_vs_indep.py`; 15 casos: N=64/128, q suave/rugoso, κ=0/1e-3/5e-2, extremos libre y fijo, nz=400 y 200): **J relativo ≤3.1e-14, gradiente nodal completo ≤2.4e-14 (relativo al máximo), dJ[δq] ≤1.5e-14**; y **los 15 valores de J_G1 y las 15 diferencias absolutas son idénticos bit a bit a los de la ronda 1** (comparación fila a fila de `contraste_G1_vs_indep.json` v2 contra v1). `contraste_G1_vs_indep_salida.txt`. Contraste del G1 con diferencias finitas de J_h: 8e-9 (suave) y 1.7e-6 (rugoso), igual que en v1.

---

## 4. Experimentos tocados (tarea 3)

Procedimiento: copia del código en scratch con una carpeta `resultados/` copia de la guardada, **de la que borré** lo que quería recomputar (exp_09 completo, exp_10 completo, `sweep|armijo_*_k{80,65,50}`, `gn_spectrum.*`); luego corrí cada script. Se reutilizan de caché los solves previos de E1/E2/E3/E8 (reproducidos bit a bit en la ronda 1). Comparación: `comparar_reproduccion_v2.py` → `comparar_reproduccion_v2_salida.txt` (**92 comparaciones IDÉNTICAS**, sin contar tiempos de pared; la única «diferencia» es la clave heredada `mu_old_eps2e-3` de `gn_spectrum.json`, que desaparece porque borré el archivo). Tiempos de pared (con carga): exp_09 b/c1/c2 273/972/722 s (en paralelo), exp_07 1409 s, exp_10 1941 s, exp_00 140 s, GN+T0+exp_05(vi) ~3 min.

### 4a. exp_09 regularidad (O1)
Reproducido bit a bit (`part_{a,b,c}.json` idénticos; controles `b_nc*`, `c*_nc*` con |Δq|=0).

**Contraste independiente** (mi L-BFGS-B + mi `nematicon_ref`, no importan nada de `articulo/codigo`; `validar_exp09_indep.py`, `int_g_interior.py`):
- **(a) 17 extremos** (6 en el caso a; 3+4+4 en el b): mi cruce por cero x₀ coincide con el del G1 a 3 decimales en los 17 (diferencia máxima 0.000 celdas); máx |x₀| = 0.466 celdas (≤0.47 ✓); el valor ajustado en el nodo de contacto coincide a 4 cifras para los valores ≥0.1 (8.3876 vs 8.3875; 1.2596 vs 1.2596) y a 1–2 % para los de orden 1e-3 (1.356e-3 vs 1.341e-3, límite de la resolución de las soluciones). El extremo (b, m, derecho) con nc=100 no admite ajuste de 3 celdas (n/a) ✓.
- **(b) ∫g** (trapecio con mi adjunto): +0.0831, −0.1002, −0.0038 frente al G1 (Simpson por celda) +0.0837, −0.1000, −0.0038; cotas de resolución Δ(|g_l|+|g_r|) = 0.741, 0.378, 0.186 (G1) → |∫g| < cota en las tres mallas ✓.
- **(c) extremo libre/fijo** (gemelo κ=1e-3; mis soluciones nc=100, 200): q̇(ζ) lineal libre −1.2727e-3 / −3.1277e-4 (G1 −1.2741e-3 / −3.1257e-4); cuadrática +3.36e-5 / +5.98e-6 (G1 +3.47e-5 / +5.97e-6); **fijo** +1.0826 / +1.0835 (G1 igual a 5 cifras). La razón ≈4 (lineal) y la no anulación en extremo fijo se reproducen. (nc=400 independiente: no corrido, ver §8.)
- Sensibilidad a la ventana del ajuste (mis controles): con 3 celdas máx|x₀|=0.47; con 4: 0.64; con 5: 0.92; con 6: 1.34 (la curvatura de q̇ contamina; ver CN6) → `sensibilidad_ventana_E9_salida.txt`.

**¿El texto afirma solo lo que los datos muestran?** Sí, con matices: §7.6 dice «consistent with» y «three meshes do not amount to a convergence study», admite la no monotonía por extremo (verificado: caso a nc=100→200→400: 8.39/0.93/1.26 y 6.81/2.28/1.33; (b,M,izq) 0.0133/0.0022/0.0013; (b,m,der) 0.72→0.18 solo en 2 mallas ✓), y las cifras 8.4→1.3, 0.14→0.02, +0.084/−0.100/−0.004, ∫|g|≈2.7 salen de `part_a/b.json` (`verificar_cifras_v2_salida.txt`). Frase «detectaría una discontinuidad de q̇ del tamaño de las pendientes en las capas»: correcta (el cero se desplaza ≈J/(gΔ) celdas; para J∼gΔ/2 el test no discrimina) — es honesta pero la sensibilidad real es «≳ la mitad del cambio de q̇ en una celda» (CN6). O1(c): correcta la admisión de que la pendiente de la última celda es tautológica.

### 4b. Espectro de Gauss–Newton (O2/C1)
G1 ahora: diferencias centradas del **gradiente adjunto** con ε∈{1e-3, 5e-4, 2.5e-4}, Richardson R1 (1e-3/5e-4) y R2 (5e-4/2.5e-4); «fiable» = |R1−R2|≤10 % para todo k'≤k → 15 autovalores. Mi contraste (`gn_sensibilidad_eps_v2.py`, mi adjunto con ε=2e-3…1.25e-4; y `gn_gram_indep.py`, **sin adjunto**: en q_ref T=0 y el hessiano es 2WᵀW con W=∂u(ζ)/∂q por diferencias del estado):

| k | G1-v2 (R2) | mío adjunto R3 | mío Gram (sin adjunto) |
|---|---|---|---|
| 1 | 1.5339e+02 | 1.5339e+02 | 1.5339e+02 |
| 2 | 2.4124e-02 | 2.4124e-02 | 2.4124e-02 |
| 3 | 1.7959e-04 | 1.7959e-04 | 1.7959e-04 |
| 4 | 4.1351e-05 | 4.1351e-05 | 4.1351e-05 |
| 5 | 1.9782e-07 | 1.9782e-07 | 1.9782e-07 |
| 6 | 1.0772e-07 | 1.0772e-07 | 1.0772e-07 |
| 7 | 2.1817e-09 | 2.1817e-09 | 2.1817e-09 |
| 8 | 4.5479e-10 | 4.5479e-10 | 4.5479e-10 |
| 9 | 1.3892e-10 | 1.3892e-10 | 1.3892e-10 |
| 10 | 5.3953e-12 | 5.3947e-12 | 5.3950e-12 |
| 11 | 3.2438e-12 | 3.2436e-12 | 3.2437e-12 |
| 12 | 4.7930e-13 | 4.7895e-13 | 4.7928e-13 |

Coinciden a ≥4 cifras (k≤12), 0.3–2 % en k=13–15 y empiezan a divergir en k≥16 (G1/Gram = 1.27, 2.6, 5.5 en k=16,17,18): la elección de 15 fiables es **conservadora y correcta**; y con el método sin adjunto queda descartado que la cola dependa del adjunto discretizado (la sospecha que yo tenía sobre el error O(h⁴) del gradiente). Mis valores de la ronda 1 con ε=5e-4/Richardson (μ₇=2.2e-9) ya anticipaban los nuevos hasta k=7 (mi Richardson de la ronda 1 combinaba ε=5e-4 y 2e-3, pasos de razón 4, y para k≥10 quedaba por encima: 2.7e-11 frente a 5.4e-12). **Reproducción desde su script: `gn_spectrum.json` idéntico (n_reliable=15), `e1_gn_modes.tex` idéntico.** Texto (§7.4): μ₁…μ₇ citados (153, 2.4e-2, 1.8e-4, 4.1e-5, 2.0e-7, 1.1e-7, 2.2e-9) ✓; «para κ=10⁻⁴ μ₃=0.9·2κ» ✓ (0.898); conteo 2,2,2,4 ✓ (`e1_gn_modes.tex`: 1.21/0.01 en κ=1e-2…; CN7: κ=1e-2 también es frontera, μ₂=1.21·2κ).

### 4c. Continuación en κ del gemelo (O21/C18)
Reproducida bit a bit (`controls.npz` |Δ|=0; `e10_continuacion.tex` idéntica): e_rel = 0.2460, 0.1116, 0.0744; gradientes 1035/1461/1502; paradas ftol/ftol/**presupuesto**; T/‖u₁‖²=2.2e-12; ‖q̇‖ 1.018→1.644 (ref. 1.675); ∇proy ≤1.4e-8. Mi ronda 1: 0.25→0.11→0.077 (733/1148/668 gradientes, L-BFGS-B parado por ftol). **¿Sobrerreclama?** No en lo central: el texto dice «approximate minimizers», declara las paradas y el presupuesto, y los números coinciden con los míos a 1–4 %. Dos matices (CN4): (i) con κ=10⁻⁷ el e_rel todavía se mueve ~4 % entre mi corrida (0.077) y la del G1 (0.074), así que «0.074» a dos cifras significativas no está estabilizado; y (ii) el criterio «gradiente nodal proyectado ≤2·10⁻⁸» se da sin escala de referencia (ρ/ρ₀ de esa etapa es 0.24 respecto del arranque, que es información más ilustrativa y está en `summary.json` y en la tabla `e10_continuacion.tex`, no en el texto).

### 4d. Barrido puro κ=80, 65, 50 (O3c/C11)
Reproducidos los **tres** (400 iteraciones, ~160 s c/u de barrido + Armijo): `summary.json`, historias y controles finales idénticos. κ=80 converge (72 it., c=0.8239, 2κc=131.82); κ=65 y 50 no (ρ final 183.6 y 311.0, J final 70.39 y 174.3; Armijo sí converge: J*=14.4751 y 14.4253).

**μ_max independiente** (`mu_max_E7_v2.py`: mi gradiente + mi L-BFGS-B hallan q*(κ) y la iteración de potencias da el autovalor dominante de K⁻¹T″ en q*):

| κ | μ_max (mío) | 2κ | multiplicador −μ/(2κ) | 2κc del G1 |
|---|---|---|---|---|
| 80 | 131.81 | 160 | −0.824 (contrae) | 131.82 |
| 65 | 132.25 | 130 | **−1.017 (inestable)** | (no converge) |
| 50 | 132.81 | 100 | −1.328 | (no converge) |
| (ronda 1: 100 / 300) | 131.34 / 129.50 | | | 131.34 / 129.48 |

⇒ **μ_max ≈ 131.8–132.8 (el «131–132» esperado)**, umbral μ_max/2 = 65.9–66.4. La frase «observed threshold between 65 and 80, in agreement with μ_max/2≈66» es correcta, y el 2κc de κ=80 coincide con mi μ_max a 0.01 %.

**¿Es robusto «no converge en 400 iteraciones» para κ=65?** Sí para el valor 65, y por una razón independiente del presupuesto: el punto fijo es linealmente inestable (|multiplicador| = 1.017>1), de modo que **ningún** presupuesto lo haría converger (la iteración sale de q≡5 con error O(1), ρ nunca baja de ρ₀=14.05 y satura en un 2-ciclo no lineal: J alterna 88.756/70.388, ρ≈183.59). Mi observación: ese «2-ciclo» en κ=65 aún deriva lentamente (J[-1]−J[-3]=5.5e-4; ρ crece 4e-4 por iteración), mientras que en κ=50 es un ciclo exacto a 1e-13 (el texto dice «oscillate between two controls», aceptable). **Pero** el experimento no discrimina entre κ=66 y κ=80: para κ ligeramente por encima de 66 la convergencia es válida pero lentísima (c=131.8/(2κ): κ=66.5 → c≈0.991, ~1500 it. para 1e-6; κ=70 → c≈0.94, ~220 it.), así que «converge/no converge a 400 it.» **depende del presupuesto** para κ∈(66, ~69). Esto no contradice el texto («observed threshold between 65 and 80»), pero conviene decir que 65 está a un 1.4 % del umbral lineal y que el criterio operativo («≤400 it.») solo es decisivo lejos de él (CN5).

### 4e. Otras tablas/figuras que cambiaron
- `exp_00` J_vs_nz (O23): reproducido idéntico; `rel_err_J(nz=400) = 5.03e-7` ✓ («5·10⁻⁷» en §7.9). Nota: mi valor de la ronda 1 era 3.4e-6 para otro control (el G1 lo aclara en RESPUESTA O23).
- `exp_05` parte (vi): idéntica; diferencias relativas de w_rms entre R=20,30,40: 2.2e-8 (q=4.2), 5.2e-9 (q=5), 2.2e-10 (q=7) → «2·10⁻⁸» ✓ (es el máximo); −3.3 %/+6.6 % ✓ (2.0509/2.1213/2.2609).
- `exp_02`: `T0.json` idéntico: 397.380 y 14.856 ✓ (ver §5).
- `e1_gn_modes.tex`, `e7_sweep.tex`, `e9_*.tex`, `e10_continuacion.tex`, `e0_*`, `e2_*`, `e5_box.tex`: idénticas a las guardadas (`comparar_reproduccion_v2_salida.txt`).
- E3, E4, E6, E8 y E5(i–v) no cambiaron de código y no los re-corrí desde cero en esta ronda (en la ronda 1 se reprodujeron E0, E1, E3, E7, E8 bit a bit).

---

## 5. Tablas y cifras del texto (tarea 4)

**Regeneración** (`tablas_articulo.py` en una copia con los 10 `art_*.tex` borrados): las **10** (`art_contact, free, free_slope, kappa, mesh, methods, physical, regularity, sweep, twin`) salen **byte a byte iguales** a las versionadas (`cmp`). Imprime `table_regularity {'n_a': 2, 'n_b': 3, 'excluded': [('b','m','right')]}` (consistente con el pie de la Tabla «regularity»).

**Regla de marcas y ρ/ρ₀ por fila (O3b):** reimplementé la regla (control con J a 1e-6 del mínimo y ρ mínimo; marca `**` si ρ/ρ₀>1e-4, `*` si diff>1e-2) sobre los 29 JSON de producción (E1, E2, E4) y comparé con las celdas de las tablas: todas coinciden (`verificar_cifras_v2_salida.txt`). Marcas resultantes: `**` en gemelo κ=1e-5 (3.6e-3), (a) κ=1e-5 (4.0e-4), (b) κ=1e-4 (2.6e-3); `*` en haz gaussiano +3 % κ=1e-4 (ρ/ρ₀=9.8e-7, diff 0.47) ✓ — coincide con lo que dicen RESPUESTA y §7.5. La fila (b) κ=1e-5 muestra ρ/ρ₀=3.6e-9 (SPG) sin marca aunque L-BFGS-B quedó en 0.11: el texto lo dice explícitamente ✓.

**Cifras del texto contra salida guardada** (`verificar_cifras_v2.py`; 30 comprobaciones automáticas: 29 OK, 1 REVISAR; más los listados de las marcas):
- O16: T(q≡5) = 397.380 (a) y 14.856 (b) en `exp_02_kappa/T0.json` y `summary.json` (claves `T0`, `T0_rel`) ✓ → resuelto (C9).
- §7.4 gemelo: factor J(q_ref)/J entre 1.21 y 5.04 ✓; T 2.4e-3…3.6e-6 ✓; T/‖u₁‖² 3.2e-6…4.9e-9 ✓; diferencias SPG–LB <3e-6 ✓; e_rel 0.51–0.68 ✓; J(q_ref)=2.81κ ✓.
- §7.4 continuación: 0.25/0.11/0.074 ✓, 1035/1461/1502 ✓, 2e-12 ✓, 1.02→1.64 (1.68) ✓, ∇proy 1.4e-8 <2e-8 ✓.
- §7.5: (a) T/‖u₁‖²≤1.19e-5 ✓; (b) 1.463e-2, 72.5 % de T(q≡5) («more than 70 %») ✓; T 12.3→10.9 y ‖q̇‖² 6.95→132.1 ✓.
- §7.6: contactos (a) M en [0.15,4.85], (b) M [0.2,0.9], m [1.55,4.9] ✓; L-BFGS-B 193 gradientes, ρ/ρ₀=8.8e-6, SPG ρ/ρ₀=1.16 y costo +30.9 % ✓; 8.4→1.3 / 0.14→0.02 / 0.72→0.18 ✓; ∫g ✓.
- §7.8: razón lineal 4.08/4.03/4.03/4.02 ✓ («close to 4»); ≤0.4 % de max|q̇| (0.396 % e1, 0.127 % e2a) ✓; extremo fijo |q̇ extrap.|/max|q̇| = 1.00–1.02 ✓. **[REVISAR] razón cuadrática «between 4.6 and 5.8»: valores 5.81, 5.10, 4.84, 4.54 → el mínimo es 4.54 (≈4.5), no 4.6 (→ CN2).**
- §7.10: 2κc ∈ [128.47, 131.82] ✓ («between 128 and 132»); κ≥80 converge, ≤65 no ✓; η_k (arranque en caliente) = 1 si converge y 0.75…0.0156 si no ✓.
- §7.9: 5.0e-7 ✓; 2e-8 ✓.

**Apéndice D contra el código real y `parametros_optimizadores.json`:** SPG-H¹: memoria 10 ✓, γ=1e-4 ✓, τ∈[1e-10,1e10] ✓, τ₀=1/(2κ) ✓ (`optim.py:176-181`), interpolación cuadrática salvaguardada con λ_nuevo∈[0.1,0.9]λ ✓ (`optim.py:218-219`), BB con ‖s‖_a²/(J′(q_k)[s]−J′(q_{k−1})[s]) ✓ (`τ = seminorm2(dq)/sy`, τ=τ_max si sy≤0; esto último no figura, irrelevante). L-BFGS-B: maxcor=20, ftol=1e-16, gtol=1e-14 ✓ (`optim.py:234-235`). PG-L²: σ=1e-4, factor 1/2, 1.er paso 2α_prev ✓. Algoritmo 1: α=1e-4 (`sigma`), γ=1/2 (backtracking_factor), criterio relativo ρ≤1e-6ρ₀ ✓. Presupuestos: E1 1500/800 ✓, E2/E4/E8 400 ✓, E3 800 ✓ (coincide además con E9b), E6 600 ✓, E5(v) 300 ✓. Versiones: Python 3.13, NumPy 2.5, SciPy 1.18 ✓ (`params.json`: 3.13.18/2.5.3/1.18.1). **Matices:** (i) los tiempos «0.4 s (N=64) y 1.3 s (N=128)» por evaluación de J y gradiente: sin carga mido **0.16 s y 0.61 s** (`tiempo_gradiente_salida.txt`); con 3 procesos en paralelo, 0.43–0.5 s y 1.7–1.9 s → las cifras del apéndice corresponden a máquina cargada (CN8). (ii) Faltan en el apéndice los presupuestos/tolerancias de E9 (L-BFGS-B ρ-relativo 1e-9, 800 gradientes en (b); 1e-8, 400 en (c); los refinamientos de (a) son los de E3: SPG, 300) y E10 (1500 por κ ya está en §7.4) — están en el README y en `params.json` (CN9).

---

## 6. Prueba de humo (tarea 5), README/ESPECIFICACION (tarea 6)

**`python run_all.py --quick`** (copia limpia del código, sin `resultados/`; secuencial, `--jobs 1`, **incluye pytest**): **EXIT=0; 12/12 OK** (pytest 54 passed en 42 s; exp_00…exp_10 todos OK); **tiempo total 1203 s (≈20 min)**, con otros 1–2 procesos míos corriendo en paralelo (exp_10 completo) sobre 4 núcleos. No interpreté resultados (modo quick no converge). README: «432 s con `--skip-tests --jobs 4`» es coherente con esto (secuencial ≈2.8×), pero la línea del comando por defecto (`python run_all.py --quick`) no dice que secuencial tarda ≈20 min (CN1). Salidas: `resultados/_quick/` y `figuras/_quick/` (ignorados por git: `_quick/` está en `articulo/.gitignore`).

**O20 (README):** reflejan el estado real en lo sustancial: aclara que `--quick` es prueba de humo y no interpretable, E0≈2 min (mi medición en v1: 127 s; ahora `exp_00` completo: 140 s con carga), apartado de parámetros de los optimizadores (verificado contra el código, §5), correspondencia artículo↔script incluye E9/E10/parámetros, `lmodern` agregado. Desactualizado: l.16 «~30 s» y l.46 «~46 tests, ~30 s» (hoy 54 tests, ~40 s) → CN1. `ESPECIFICACION.md` no cambió desde v1: es la especificación de diseño inicial; ya no describe el estado real (E3(b) «caja [4.6,5.6]» vs [4.7,5.3]; «N=256 para resultados finales» vs N=64/128; `--quick` «N=64» vs N=32; E1 con `bc="free"`; no menciona E8–E10) y el documento dice que las desviaciones se anotan en `NOTAS_PROGRAMADOR.md` (que sí está al día, con una sección «Fase 3 (ronda 2)») → CN3 (una línea de cabecera lo resuelve).

**O22 (`tangent_check.log`/.gitignore):** resuelto. `git ls-files | grep '\.log'` vacío; la salida es `resultados/verificacion_independiente/tangent_check_salida.txt` y `.gitignore` tiene `*.log`, `_quick/`, `__pycache__`, etc. (el archivo `.txt` no queda ignorado). El PDF editorial de AMOP y los cuadernos siguen en el repositorio fuera de `articulo/` (C16, a cargo de las autoras, anotado en `PENDIENTES.md`).

---

## 7. Seguimiento de C1–C18 (ronda 1)

| C | estado | evidencia |
|---|---|---|
| C1 cola del espectro GN dependiente de ε | **Resuelta** | Richardson de 3 pasos + máscara de fiables (15); mi adjunto (ε hasta 1.25e-4) y mi Gram sin adjunto coinciden a ≥4 cifras hasta k=12 (§4b); figura/tabla/texto usan solo los fiables y el pie dice los pasos; reserva «Ritz de 30 modos» declarada. |
| C2 evidencia débil de C¹ y ∫g | **Resuelta** | columnas de pendientes y «incertidumbre 0.4» retiradas; ajuste de q̇ en 17 extremos y ∫g contra su resolución; contrastado con mi solver (§4a). Límite honesto declarado (3 mallas, no monótono). |
| C3 condición natural tautológica | **Resuelta** | el texto dice que la última celda no es prueba; extrapolación desde 4 celdas previas, lineal y cuadrática, con control de extremo fijo; reproducido con mis soluciones nc=100,200 (§4a). Matiz CN2 (4.5 vs 4.6). |
| C4 «attained the tolerance» con ρ/ρ₀=8.8e-6 | **Resuelta** | §7.3 y §7.6 declaran parada por ftol, 193 gradientes, ρ/ρ₀=8.8e-6, SPG no convergió, «not cross-checked»; verificado en `solve_b_N128.json`. |
| C5 marcas/ρ/ρ₀ por fila | **Resuelta** | `shown()` (un control, todas las columnas); regla descrita en §7.3; reimplementada y contrastada en las 29 filas (§5); frase de §7.5 corregida. |
| C6 Algoritmo 1 vs código | **Resuelta** | Apéndice D da α=1e-4, γ=1/2, criterio relativo; la columna de η de la tabla del barrido usa arranque en caliente (`eta_median_warm`); coincidencia plain/warm salvo κ=1e-2 y 1e-3 ✓ (verificado). |
| C7 parámetros/versiones | **Resuelta** (con CN8–CN9) | Apéndice D verificado contra código y `params.json` (§5); faltan presupuestos de E9 y los tiempos de gradiente son de máquina cargada. |
| C8 huecos de tests (M7, M8) | **Resuelta** | las dos mutaciones ahora son detectadas, solo por los tests nuevos; 17/17 mutaciones detectadas (§2.2). |
| C9 cifras sin salida (397.4, 14.86) | **Resuelta** | `exp_02_kappa/T0.json` y `summary.json` (§5). |
| C10 selección de casos | **Resuelta** (con CN10) | §7.6 lo dice; verificado contra `exploracion_{a,b}.json`: (a) κ=3e-2 es el primero «claro» de 4 candidatos probados; (b) es el 14.º de 16, el exploración se detuvo al primero claro, de modo que «the only candidate» debería decir «the first». |
| C11 «κ≳65» predicción vs observación | **Resuelta** | κ=80/65/50 corridos; el texto da el umbral observado entre 65 y 80 y la predicción 66; mi μ_max lo respalda (§4d). Matiz CN5. |
| C12 limitación de la caja periódica | **Resuelta** | declarada en §7.1, §7.9 y Conclusiones; el haz gaussiano insensible a R con salida propia (`part_vi.json`, 2e-8 ✓). |
| C13 E4 explicación sin evidencia | **Resuelta** | §7.7: razón principal = autoridad limitada (−3.3 %/+6.6 % ✓ verificado), L² vs ancho declarado como no cuantificado, no es fase global (<1.5 %). |
| C14 los dos métodos comparten gradiente | **Resuelta** | §7.3: «validates the optimization but not the gradient»; «independent methods» → «different optimization methods». |
| C15 `--quick` y tiempos | **Resuelta** (con CN1) | README: «prueba de humo», 432 s, E0≈2 min. Falta el tiempo secuencial (≈20 min medido aquí). |
| C16 higiene del repositorio | **Parcial** | `.log` ya no versionado y la salida es `.txt`; PDF de AMOP y cuadernos originales siguen en el repositorio público (fuera de `articulo/`; pendiente de las autoras). |
| C17 error de discretización temporal | **Resuelta** | frase en §7.9 con `J_vs_nz.json` (5.0e-7 a nz=400 vs 3200); reproducido. |
| C18 continuación en κ | **Resuelta** | §7.4 + `exp_10`; reproducido bit a bit y coincidente con mi 0.25/0.11/0.077 (CN4). |

---

## 8. Observaciones nuevas (CN)

Ninguna [BLOQUEANTE] ni [MAYOR].

**CN1 [MENOR] README desactualizado en tests y tiempos.** `articulo/codigo/README.md:16` («pytest tests -q # ~30 s») y `:46` («tests/ pytest (~46 tests, ~30 s)»): hoy 54 tests y ≈40 s (`pytest_v2.txt`: «54 passed in 40.10s»). El comando por defecto `python run_all.py --quick` (l.18; secuencial) no indica su duración: medí **1203 s** (`reproduccion/run_all_quick_resumen.txt`), frente a los 432 s del README, que corresponden a `--skip-tests --jobs 4`. *Corrección:* «54 tests, ~40 s» y «secuencial ≈20 min; ≈7 min con `--jobs 4`».

**CN2 [MENOR] «4.6 and 5.8» (07_experimentos.tex, §7.8, «free terminal value») es 4.5–5.8.** Evidencia: `verificar_cifras_v2.py` → razones cuadráticas |q̇_quad| de `part_c.json`: 5.813, 5.098, 4.838, **4.536**. *Corrección:* «between 4.5 and 5.8» (o «about 4.5–5.8»). La razón lineal «close to 4» es correcta (4.02–4.08).

**CN3 [MENOR] `ESPECIFICACION.md` no refleja el estado real y no lo dice.** Es el diseño inicial (E3(b) con caja [4.6,5.6], «N=256 para los resultados finales», `--quick`=N=64, E1 con `bc="free"`; no incluye E8–E10). La cabecera afirma ser «la referencia para el programador y para quien revise el código». *Corrección:* añadir al inicio «Documento de diseño inicial; el estado real y las desviaciones están en `README.md` y `NOTAS_PROGRAMADOR.md`».

**CN4 [MENOR] Continuación κ=10⁻⁷ sin converger: dos decimales de e_rel sobran y falta la escala del criterio.** Evidencia: `exp_10_continuacion/summary.json`: κ=1e-7 paró por presupuesto, ρ/ρ₀=0.24 respecto del arranque, ∇proy=1.4e-8; mi corrida de la ronda 1 (L-BFGS-B, 668 gradientes) dio 0.077 vs el 0.074 del G1 (1502 gradientes): el tercer dígito no está estabilizado. El texto (§7.4) acompaña bien con «approximate minimizers», pero escribe «0.074» y «nodal projected gradients below 2·10⁻⁸» sin referencia. *Corrección:* «≈0.07–0.08» (o «0.074, still decreasing») y dar ρ/ρ₀=0.24, o la norma del gradiente nodal en q≡5 como escala. No cambia la conclusión (e_rel baja de 0.51 a ≈0.07 con T/‖u₁‖²→2e-12).

**CN5 [MENOR] El umbral del barrido (§7.10): precisar qué distingue la observación.** Con mi μ_max (131.8, 132.3, 132.8 en κ=80, 65, 50; §4d) κ=65 está a 1.4 % del umbral lineal μ_max/2≈66 y es linealmente inestable (multiplicador −1.017), por lo que su no convergencia **no** depende del presupuesto; en cambio, para κ∈(66,≈69) la iteración converge pero necesita >400 iteraciones, y el experimento (κ=80 vs 65) no distingue el umbral lineal de, p. ej., 70. *Corrección:* añadir «κ=65 lies 1.4 % below the predicted threshold μ_max/2≈66, and its non-convergence is the instability predicted by the linearization (the multiplier is −μ_max/2κ≈−1.02); values between 66 and 80 were not tested». Opcional: citar mi μ_max como chequeo (el G1 ya lo estima por 2κc en κ=80: 131.8).

**CN6 [MENOR/INFO] La prueba de C¹ (E9a) depende de la ventana del ajuste y su sensibilidad es «≳ gΔ/2», no «del tamaño de las pendientes».** Con mis controles: ventana de 3 celdas → máx|x₀|=0.47; 4 → 0.64; 5 → 0.92; 6 → 1.34 (`sensibilidad_ventana_E9_salida.txt`) porque q̈=−g no es constante. El criterio «dentro de media celda» vale para 3 celdas (el pie de la tabla lo dice) y la frase final de §7.6 («would detect a discontinuity … of the size of the slopes in the layers») es correcta pero conservadora. *Corrección (opcional):* una oración: «with a three-cell window the test would detect a jump of q̇ larger than about Δ|g|/2» (≈0.17 en (b) nc=100; ≈2 en (a) nc=400), y decir que se fijó la ventana antes de ver los datos.

**CN7 [MENOR] Frontera en el conteo de modos para κ=10⁻².** `e1_gn_modes.tex`: μ₂/(2κ)=1.21 en κ=1e-2 (y 0.90 para μ₃ en κ=1e-4, que el texto sí marca como frontera). «Two directions resolved» para κ=10⁻² también es un caso límite (μ₂=1.2·2κ). *Corrección:* ampliar la frase: «borderline for κ=10⁻² (μ₂=1.2·2κ) and for κ=10⁻⁴ (μ₃=0.9·2κ)».

**CN8 [MENOR] Tiempos del Apéndice D son de máquina cargada.** «0.4 s (N=64) y 1.3 s (N=128)» por evaluación de J y gradiente: mido 0.16 s y 0.61 s sin carga (mediana de 3, `tiempo_gradiente_salida.txt`) y 0.43–0.5 s / 1.7–1.9 s con 3 procesos en paralelo. *Corrección:* indicar «medido con 4 procesos simultáneos» o dar los valores sin carga.

**CN9 [MENOR] Faltan en el Apéndice D los presupuestos/tolerancias de E9.** E9(b): L-BFGS-B con arranque de la malla anterior, ρ relativo 1e-9, 800 gradientes; E9(c): 1e-8, 400; los refinamientos del caso (a) son SPG con presupuesto 300 (E3), de modo que «Budgets» no los menciona (el «800 en §7.6» coincide con E9b por casualidad). Además, para nc=400 (caso b) L-BFGS-B terminó con `ABNORMAL` (línea de búsqueda) con ρ absoluto 4.2e-9 y gradiente nodal proyectado 2.6e-9 (`solver_report.json`); el ρ/ρ₀ de esas corridas es relativo al arranque (6e-5, 7.6e-7, 1.0), no a q≡5. Nada de esto está en el texto; todo está en README/NOTAS/`params.json`. *Corrección:* una línea en §7.6 o en el apéndice: «the refinements were solved to ρ ≤ 8·10⁻⁷ (absolute; see `solver_report.json`)» y las tolerancias de E9.

**CN10 [MENOR] «case (b) is the only candidate in which both bounds became active» (§7.6).** `exploracion_b.json`: se exploraron 14 de 16 candidatos y la exploración se detuvo al primero «claro» (`exp_03_restricciones.py: explore`, `break`); los dos restantes no se probaron. Es verdadero entre los explorados, pero «the first» sería más exacto; además el criterio es de resolución (≥2 celdas de los extremos y ≥3 entre tramos) y no solo de activación de ambas cotas. *Corrección:* «the first of the candidates explored in which both bounds became active and the contact sets were resolved».

**Informativas**
- **I1** `exp_07_barrido/params.json` conserva `iterations: 60` y `kappas_requested` de la ronda 1 y no registra las 400 iteraciones de κ=80/65/50 (están en el pie de la tabla y en `summary.json: n_iterations`).
- **I2** `summary.json` de E7 guarda para los κ no convergentes `contraction=1.0` y `2κc=130/100/…` como marcador (no es un factor medido); la tabla del artículo los muestra como «--» ✓.
- **I3** Los 17 extremos de la RESPUESTA (O1a) están todos en `part_a.json`; el pie de la tabla del artículo habla de 2+3 extremos «comunes» a las tres mallas: coherente (17 = 6 + 11).

---

## 9. Qué no pude verificar

- **No compilé el LaTeX ni revisé los PDF**; solo el texto fuente y las cifras. Cifras del artículo que no están en esta lista (secciones 1–6, apéndices A–C salvo lo citado, bibliografía) están fuera de mi alcance de código.
- **E3, E4, E6, E8, E5(i–v) y E1/E2 no se reprodujeron desde cero** en la ronda 2 (sin cambios de código; reproducidos bit a bit en la ronda 1). Las cifras de §7.5–7.7 que no cambiaron se contrastaron contra las salidas guardadas, no contra una corrida nueva.
- **Los solves de E9 y E10 se recomputaron desde su script, partiendo de las soluciones E1/E3/E8 guardadas** (arranques en caliente), no desde q≡5; la independencia respecto del arranque la cubro con mis propias soluciones (L-BFGS-B desde q≡5/interpolación): (a) y (b) a nc=100/200/400, y (c) solo a nc=100 y 200 (el nc=400 independiente del extremo libre lo omití por costo ≈6 min/caso con la CPU saturada).
- **Normas de JOTA, bibliografía y referencias** (fuera del alcance del código); el 2-ciclo de κ=65 lo caractericé por la historia de J y ρ, no ajustando un ciclo de periodo 2 a los controles (solo se guarda el control final).
- **Tiempos de pared:** medidos con 3–6 procesos sobre 4 núcleos; son cotas superiores (en máquina libre un gradiente N=64 cuesta 0.16 s).
- **μ_max a κ=65/50 como autovalor del hessiano en q\*(κ)**: q\* viene de mi L-BFGS-B (sin cotas activas); el barrido real oscila lejos de q\* (con cotas activas en κ=50), así que mi cálculo respalda el umbral **lineal**, no la dinámica no lineal posterior.

## 10. Archivos de esta carpeta

Scripts (todos ejecutados): `mutacion_v2.py`, `mutacion_detalle_v2.py`, `contraste_G1_vs_indep.py`, `gn_sensibilidad_eps_v2.py`, `gn_gram_indep.py`, `validar_exp09_indep.py`, `int_g_interior.py`, `sensibilidad_ventana_E9.py`, `mu_max_E7_v2.py`, `verificar_cifras_v2.py`, `comparar_reproduccion_v2.py`, `validar_optimizador.py` (biblioteca de mi solver, de la ronda 1). Salidas: `*_salida.txt`, `*.json`, `q_indep_caja_*.csv` (mis controles de la ronda 1, usados por `validar_exp09_indep.py`), `pytest_v2.txt`, `reproduccion/` (logs de las reproducciones y del `run_all --quick`).
