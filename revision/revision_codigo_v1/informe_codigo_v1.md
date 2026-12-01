# Informe del programador revisor (Grupo 2) — código y resultados numéricos, versión v1

Alcance: `articulo/codigo/` (paquete `nematicon_oc`, `experiments/`, `tests/`, `run_all.py`, README), `articulo/resultados/` y su uso en
`articulo/secciones/05_gradiente.tex`, `06_metodo.tex`, `07_experimentos.tex`, `00_resumen.tex`, `08_conclusiones.tex`.
Todo lo que sigue fue ejecutado por mí; los scripts y las salidas están en `revision/revision_codigo_v1/` (se citan al final de cada punto).
Entorno: Python 3.13.18, numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, pytest 9.2.0 (venv limpio, `pip install -r articulo/codigo/requirements.txt`), 4 núcleos, 1 hilo por proceso.
No modifiqué `articulo/`: las reproducciones corrieron sobre una copia del código en el directorio temporal de la sesión (la salida va a un `articulo/resultados/` vacío de esa copia).

## 1. Resumen ejecutivo

1. **No encontré errores de signo, conjugado, factor ni índice en el código del Grupo 1, ni bloqueantes ni mayores.** Estado, adjunto corregido y gradiente coinciden con mi implementación independiente a 1e-14 (J, término terminal, penalización, gradiente nodal completo y dJ[δq]; N=64 y 128; q suave y rugoso; κ=0 y κ>0; extremos libre y fijo); el optimizador (Φ/PDAS, SPG-H¹, L-BFGS-B) reproduce los J*, q* y conjuntos de contacto con mi solver independiente (§5) y el factor de contracción teórico del barrido (§5.4); el adjunto de AMOP reproduce su fallo (orden de Taylor ≈1).
2. **Reproducibilidad excelente:** suite 46/46 en 34 s sin warnings; E0, E1 (todos los κ y N=128), E3 (a), (b) y refinamientos, E7 (κ=300,100,30) y E8 (E1 libre) reprodujeron **bit a bit** las salidas guardadas (incluso con numpy 2.5.3 → 2.5.5); las 9 tablas `art_*.tex` se regeneran byte a byte desde los JSON; `run_all.py --quick` termina OK (9/9 experimentos, 19 min).
3. **El cruce con el Grupo 2 se confirma y es mejor de lo afirmado:** la «extrapolación en la malla del control» es una extrapolación de Richardson en Δ² (razón de diferencias sucesivas 4.0001/4.0000), legítima; el residuo de 6.4e-10 es el error temporal de *mi* valor de referencia (sub=2); contra mi valor convergido (sub=16) el G1 extrapolado coincide a 4.6e-12.
4. **Validación cruzada del optimizador:** mi L-BFGS-B independiente reproduce J* a 1e-13…1e-9 y q* a 2e-7…5e-5 (gemelo, κ=1e-2…1e-5), y reproduce J*, conjuntos de contacto y pendientes del caso con caja activa (a) y (b) (el caso (b) con L-BFGS-B ajustado a 1e-9 de KKT). Las observaciones de la Sec. 7 se sostienen; encontré **18 observaciones (16 menores y 2 informativas)** (cifras/espectro con artefacto numérico, pruebas débiles en 7.6–7.9, redacción vs. datos, brechas en los tests detectadas por mutación) y ninguna invalida una conclusión.
5. **Lo más útil para corregir antes de enviar:** C1 (cola del espectro de Gauss–Newton dependiente de ε, figura y tabla), C2–C3 (las comprobaciones de C¹, ∫g=0 y de la condición natural son poco informativas tal como se presentan; doy versiones más fuertes que funcionan), C4–C6 (criterio de parada/marcas/Algoritmo 1 vs. código), C8 (dos mutaciones plausibles sobreviven a la suite).

---

## 2. Instalación y tests del Grupo 1 (tarea 1)

| comprobación | resultado | archivo |
|---|---|---|
| `pip install -r requirements.txt` en venv limpio | OK (numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, pytest 9.2.0; el README declara numpy 2.5, scipy 1.18, mpl 3.11: coinciden) | — |
| `pytest tests -q -W default` | **46 passed en 34.2 s** (35.5 s de reloj); **0 warnings** | `pytest_g1.txt` |
| README: «~46 tests, ~30 s» | exacto | |

**¿Prueban lo que dicen?** Leí los 5 archivos de tests y medí los márgenes (`margen_tests_G1.py`):

* `test_gradient_vs_finite_differences` usa q **suave** (5+0.8 sin(2πs)·s), 3 direcciones (una rugosa de ruido nodal) y exige error relativo < 1e-6. Márgenes medidos: 1.4e-8 … 3.3e-8 con FD centrada ε=1e-4 (el error de la propia FD es ≈3e-8: con ε=1e-3 difiere 3e-6). El umbral 1e-6 está justificado para este régimen, pero **no está justificado en el código** y deja pasar errores relativos < 1e-6. Con q y dirección **rugosos** (ruido nodal 0.3) el error adjunto-vs-FD(Richardson) es **1.3e-5**: es el error O(h⁴) de «optimizar-luego-discretizar» que el texto declara (06_metodo.tex, párrafo «Reduced gradient»), pero ningún test lo cubre (`margen_tests_G1_salida.txt`).
* **Controles negativos: sí existen** (`test_amop_variants_wrong`, `test_taylor_slope_one_for_amop44`: pendiente 1 y error relativo O(1)). Test de Taylor con pendiente en [1.9, 2.1]. Mis propias corridas de Taylor sobre su código (`taylor_G1.py`): órdenes por pares consecutivos 1.91, 1.96, 1.98, 1.99, 1.99, 2.00, 2.00, 2.00, 2.00 (adjunto corregido); AMOP(44): 2.33, 3.53, 0.42, 0.11, 0.70, 0.87, 0.94, 0.97, 0.99 → 1; AMOP(38): →1.02.
* Tests de estado: orden 4 (pendiente en [3.8,4.2]), conservación de masa < 1e-9, solución exacta de la propagación libre (gaussiana) para el estado hacia adelante **y** para el integrador del adjunto con acoplamiento apagado (< 1e-10): buenos, prueban los factores exp(−iσh/4), exp(+iσh/2).
* **Prueba de mutaciones** (`mutacion.py`: un error plausible por vez sobre una copia, corro la suite): de 12 mutaciones, 10 son detectadas (signo −2uy→+2uy; Im(ūp)→Im(up); factor 2 de la penalización; pesos de Simpson; índice del control en el adjunto; exp(+iσh/2)→exp(+iσh/4); control del punto medio en el estado; Armijo sin pendiente; signo del multiplicador en PDAS; factor 2j→2.0001j) y **2 sobreviven**: **M7** (paso del barrido `q − s/(2κ)` → `q − s/κ`, `obstacle.py:186`) y **M8** (esquinas de la matriz de rigidez 1/Δ → 2/Δ, `grid.py:117`, es decir la condición natural del extremo libre en el gradiente de Sobolev). Ver C8.
* Tests que son más débiles de lo que sugiere su nombre: `test_stationarity_residual_vanishes_when_g_zero` (`test_optim.py:48`) usa objetivo u[q≡5] y q≡5: G≡0 trivialmente (HALLAZGOS §4 ya lo advertía para los cuadernos; aquí es un test unitario honesto pero trivial). `test_phi_is_descent_direction` (`test_optim.py:60`) corre con κ=1e-3 y en **los 6 casos del test el 100 % de los nodos libres de Φ(q) quedan en las cotas [4,8]** (`phi_test_activo.py`): la proyección domina y nunca se ejercita el régimen sin cotas activas, que es el que fija el factor 1/(2κ) (por eso M7 sobrevive).

**Lectura del código fuente** (`state.py`, `adjoint.py`, `gradient.py`, `grid.py`, `obstacle.py`, `optim.py`, `problems.py`, `config.py`, `diagnostics.py`): verifiqué línea por línea:

* `state.py:62-73` (`nonlin`): u_z=(i/2)∇²u+2iθu con factor integrante exp(−iσh/4); etapas k1–k4 y combinación `E2 k1 + 2E(k2+k3) + k4` coinciden con el texto (06_metodo.tex §«State»). θ resuelto con `rfft2` y `q_half[2n], q_half[2n+1], q_half[2n+2]` (valores del control en los extremos y punto medio del paso).
* `adjoint.py:33-38`: costado `2jθp − 2uy`, `rhs_y = 2 Im(ūp)`, paso `tau=−2h`, factor `Eb=exp(+iσh/2)`; etapas en los nodos n, n−1, n−1, n−2 **sin interpolación en z** (el estado almacenado en todos los nodos finos). `p(ζ)=u(ζ)−u1`. Coincide con el adjunto correcto de HALLAZGOS §1 y con la deducción del líder; las variantes `amop_44`/`amop_38` están solo para la tabla E0.
* `gradient.py:197`: `grad = −2 b + 2κ K q`, `grad[fixed]=0`; `simpson_load` (pesos Simpson por celda, nodos H alineados con los nodos de control porque nz=4r·nc); caché por hash de q.
* `obstacle.py` (PDAS): `lo_new=(lam+c(p−m)<0)&~up_new`, residuo KKT escalado; `project_H1` carga `K w` y valores de Dirichlet de `w`; DST-I con autovalores discretos (4/Δ²)sin²(kπ/2nc) iguales al tridiagonal a 1e-13 (test). Sin índices de DST/DCT incorrectos.
* `optim.py`: Armijo `Jt ≤ J + σ η grad·d` con `slope = grad@d` (grad es el gradiente discreto, no exactamente ∇J_h: error O(h⁴)); `spg_H1` (BB en métrica K, GLL con memoria 10); `lbfgsb` (cota [m,M], callback con `StopIteration` por el criterio común ρ ≤ rtol·ρ(q_ini)).
* **Sin interpolaciones de orden bajo en z, sin mal uso de semillas** (semillas fijas: `default_rng(20260101)`, `default_rng(nc)`, tests con semillas fijas), sin dependencia de `google.colab`/`seaborn`.
* Parámetros «hardcodeados» relevantes (ver C6/C7): `γ=1/2` implícito en `min(1, 2·eta_used)` (`optim.py:160`), `σ_Armijo=1e-4` (`optim.py:133`), memoria SPG=10, γ_SPG=1e-4, L-BFGS-B `maxcor=20, ftol=1e-16, gtol=1e-14` (`optim.py:234-236`): **ninguno aparece en el artículo**.

## 3. Contraste numérico con mi implementación independiente (tarea 2)

Mismo (q nodal P1, δq, u₀, u₁ — se pasan los **mismos arrays**, malla N, R, ν, ζ, nz, κ). Mi esquema es RK4 con factor integrante con la misma estructura de mallas (mi `nz=nc`, `sub=2r` ⇔ G1 `nz=4·nc·r`): la coincidencia mide la implementación, no la discretización (para ésta ver 3.3). Script `contraste_G1_vs_indep.py` (`contraste_G1_vs_indep_salida.txt`, `.json`, tabla en `contraste_tabla.md`).

| caso | N | nc (nz G1) | κ | J (G1) | J (indep.) | dif. rel. J | máx. dif. abs. del gradiente nodal (rel. a máx\|g\|) | dJ[δq] (G1) | dJ[δq] (indep.) | dif. rel. dJ | dJ(G1) vs FD-Richardson del J_h de G1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| defecto G1, q suave | 64 | 100 (400) | 0 | 0.0847672842946 | 0.0847672842946 | 4.9e-15 | 1.0e-15 (1.2e-14) | 2.653670475 | 2.653670475 | 2.3e-15 | 8.4e-09 |
| defecto G1, q suave | 64 | 100 (400) | 1e-3 | 0.0856410977021 | 0.0856410977021 | 4.9e-15 | 1.0e-15 (1.2e-14) | 2.653664196 | 2.653664196 | 2.3e-15 | 8.4e-09 |
| defecto G1, q rugoso | 64 | 100 (400) | 0 | 4.20901844796 | 4.20901844796 | 5.1e-15 | 6.2e-15 (1.0e-14) | 18.47746766 | 18.47746766 | 2.7e-15 | 1.7e-06 |
| defecto G1, q rugoso | 64 | 100 (400) | 1e-3 | 4.52829927489 | 4.52829927489 | 4.7e-15 | 6.2e-15 (1.1e-14) | 18.47760706 | 18.47760706 | 2.7e-15 | 1.7e-06 |
| defecto G1, q suave | 128 | 100 (400) | 0 | 0.0847672842946 | 0.0847672842946 | 3.1e-14 | 2.1e-15 (2.4e-14) | 2.653670475 | 2.653670475 | 1.5e-14 | 8.3e-09 |
| defecto G1, q suave | 128 | 100 (400) | 1e-3 | 0.0856410977021 | 0.0856410977021 | 3.1e-14 | 2.1e-15 (2.4e-14) | 2.653664196 | 2.653664196 | 1.5e-14 | 8.3e-09 |
| defecto G1, q rugoso | 128 | 100 (400) | 0 | 4.02941307184 | 4.02941307184 | 2.4e-15 | 5.9e-15 (1.0e-14) | 17.97886707 | 17.97886707 | 1.4e-15 | 1.6e-06 |
| defecto G1, q rugoso | 128 | 100 (400) | 1e-3 | 4.33048241323 | 4.33048241323 | 2.3e-15 | 6.0e-15 (1.1e-14) | 17.97924116 | 17.97924116 | 1.6e-15 | 1.6e-06 |
| defecto G1, extremos fijos, q suave | 64 | 100 (400) | 0 | 3.28821114954 | 3.28821114954 | 4.1e-15 | 5.8e-15 (1.1e-14) | 15.96750505 | 15.96750505 | 2.1e-15 | 7.5e-09 |
| defecto G1, extremos fijos, q suave | 64 | 100 (400) | 0.001 | 3.28988591426 | 3.28988591426 | 4.0e-15 | 5.8e-15 (1.1e-14) | 15.9682239 | 15.9682239 | 2.1e-15 | 7.5e-09 |
| defecto G1, extremos fijos, q rugoso | 64 | 100 (400) | 0 | 4.33369444485 | 4.33369444485 | 1.2e-15 | 5.6e-15 (9.2e-15) | 18.67944866 | 18.67944866 | 7.6e-16 | 1.3e-06 |
| defecto G1, extremos fijos, q rugoso | 64 | 100 (400) | 0.001 | 4.60516098078 | 4.60516098078 | 1.2e-15 | 5.6e-15 (9.3e-15) | 18.67929544 | 18.67929544 | 5.7e-16 | 1.3e-06 |
| cruce G2 (ν=0.8, L=14, ζ=2, gaussianas) | 64 | 100 (400) | 0 | 6.26138343625 | 6.26138343625 | 0 | 4.3e-16 (1.1e-14) | −1.776114081 | −1.776114081 | 1.3e-16 | 1.3e-10 |
| ídem | 64 | 100 (400) | 0.05 | 6.27898698355 | 6.27898698355 | 0 | 4.2e-16 (9.9e-15) | −1.753841585 | −1.753841585 | 1.3e-16 | 1.3e-10 |
| ídem, r=2 | 64 | 50 (400) | 0.05 | 6.27896065074 | 6.27896065074 | 2.8e-16 | 4.0e-16 (4.7e-15) | −1.753188012 | −1.753188012 | 0 | 1.4e-10 |

Con q rugoso la diferencia gradiente-adjunto vs. FD del J_h (1.7e-6) no es un fallo: es el error O(h⁴) del adjunto continuo discretizado (mi código tiene exactamente el mismo comportamiento: coincide con el del G1 a 1e-15).

### 3.1 `cruce_grupo2.txt`: ¿qué significa «extrapolar en la malla del control» y es legítimo? (`cruce_analisis.py`, `cruce_analisis_salida.txt`)

* **Reproducido:** `exp_00` completo (N=128) vuelve a dar `cruce_grupo2.{txt,json}` **idénticos byte a byte**.
* **Qué significa:** el valor de referencia del G2 (−1.776337930, κ=0; −1.754059631, κ=0.05) se calculó con q(z) y δq(z) **funciones suaves** evaluadas en la malla fina. El G1 solo admite q P1 nodal (nc celdas); al tomar q_j=q(Z_j), δq_j=δq(Z_j) la derivada difiere en O(Δ²) por el error de interpolación P1. Hace nc=100,200,400,800 (nz=4nc) y extrapola en Δ² (Richardson: (4a₂−a₁)/3 con las dos mallas más finas).
* **Es legítimo:** las diferencias sucesivas del G1 son +1.677e-04, +4.193e-05, +1.048e-05 (κ=0) con **razones 4.0001 y 4.0000**; el Richardson de 2.º nivel (Δ² y Δ⁴) da el mismo valor a 10 cifras (−1.7763379311). Mis valores nodales P1 con mi código coinciden con los del G1 a 2.5e-16…8.9e-16 en nc=100,200,400 (κ=0 y 0.05).
* **Lo que sí hay que matizar:** el 6.4e-10 (κ=0) / 3.5e-10 (κ=0.05) **no es el error del G1 sino el de mi valor de referencia** (calculado con sub=2: paso temporal del adjunto h/2). Con mi misma función de control continuo y sub=2,4,8,16 obtengo −1.776337932474, −1.776337931208, −1.776337931128, −1.776337931123: **contra el valor convergido (sub=16) el Richardson del G1 (400,800) coincide a 4.6e-12** (κ=0.05: 4.6e-12). La afirmación «a ~6e-10» es correcta pero conservadora; conviene decir «coincide con la referencia dentro del error temporal de la propia referencia (~6e-10); contra la referencia convergida, 5e-12».
* Observación metodológica: este cruce usa **el mismo esquema RK4-IF y los mismos nodos espectrales** (N=32 en ambos), así que valida el adjunto/gradiente y los factores, no la discretización espacial; la espacial la cubren las pruebas de convergencia en N (E5(i), no reproducidas por mí) y mi comparación N=64 vs 128 (5e-13, §3.3).

### 3.2 Test de Taylor del G1 (tarea 2)

* `exp_00_verificacion.py` reproducido: pendiente **2.000** (ε∈[1e-6,1e-2]) para el adjunto corregido y **0.999** para AMOP (44d,f), en los dos pares (q,u1); `taylor.csv`, `taylor_pair2.csv` y las tablas e0_* **idénticos byte a byte** a los guardados. Derivada direccional: p. ej. δq=sin(πz/ζ): FD 26.4376660, adjunto corregido 26.4376664 (1.5e-8), AMOP(44) 64.910 (err. rel. 1.46), AMOP(38) 1.135 (0.96).
* Mi propio Taylor sobre su código (`taylor_G1.py`, N=64, κ=0 libre y κ=1e-2 fijo): ver §2. El residuo del adjunto corregido es idéntico para κ=0 y κ=1e-2 (el término de penalización es exactamente cuadrático: su gradiente es consistente), y los órdenes de AMOP convergen a 1 lentamente (0.42→0.99): es normal con una dirección grande y debe leerse en el rango de ε pequeños.

### 3.3 Discretización (el error de J, dJ del G1 a su resolución por defecto)

`error_discretizacion_G1.py`: con el q suave de arriba (N=64, nz=400, nc=100, κ=1e-3), J(G1)=0.0856410977; mi RK4 con sub=8 y 16: 0.0856408043 y 0.0856408032 (error del G1 **3.4e-6 relativo en J y 1.7e-6 en dJ**); mi Strang (esquema distinto, orden 2) sub=32, 64: 0.0856415127, 0.0856409805, que extrapolado (Richardson en sub²) da 0.0856408030 (coincide con el RK4 refinado a 2e-10). Error espacial N=64 vs N=128: 5e-13. Es coherente con la tabla `e0_mass_residual` (error en u de 1.9e-8 en nz=400): el J relativo se amplifica por ‖u‖/‖u−u₁‖ ≈ 93 → 3.5e-6. Los objetivos u₁ del gemelo se generan con la misma discretización (se declara en el texto), de modo que este error se cancela cerca de q_ref.

## 4. Reproducción de S1, E1, E3 (tarea 3)

Procedimiento: copia del código en el directorio temporal (`.../scratchpad/g1repo`), sin ninguna salida guardada; `comparar_resultados.py` compara contra `articulo/resultados/` (JSON: máxima diferencia relativa numérica, ignorando tiempos y versiones; NPZ: máxima diferencia absoluta de los controles e historias; CSV/TEX: byte a byte; con control negativo del comparador: dos casos distintos dan 0.108).

| experimento | qué corrí | tiempo (1 hilo, con otros 4–6 procesos en paralelo) | resultado |
|---|---|---|---|
| **S1 / E0** (N=128, completo) | `exp_00_verificacion.py` | 2 min 9 s | **todos los CSV/TEX idénticos byte a byte** (incl. `cruce_grupo2`, `taylor*`, `state_vs_nz`, `directional_derivative`, tablas e0_*); `params.json` solo difiere en tiempos y en numpy (2.5.3 → 2.5.5) |
| **E1 / Sec. 7.4** (gemelo) | `exp_01_gemelo.py --cases` N64_1e-02, N64_1e-03, N64_1e-04, N128_1e-03, **N64_1e-05** (completo, 1500 gradientes) | 1m43, 3m38, 9m53, 23m54 (N=128), 37m02 de reloj / 24 min de CPU (κ=1e-5) | los 5 casos: JSON y NPZ **idénticos (dif. 0.0)**, incl. κ=1e-5 (SPG 1500 gradientes ρ/ρ₀=1.2e-2; L-BFGS-B 1077, ρ/ρ₀=3.6e-3, detenido por `ftol`); además `--assemble-only` (espectro GN + tablas) regenera `e1_recovery/e1_solvers/e1_gn_modes.tex`, `gn_spectrum.*`, `summary_*.json` y `art_twin.tex` idénticos |
| **E3 / Sec. 7.6** (caja activa) | `exp_03_restricciones.py`: `explore_a` (reproducida la elección κ=3e-2), `solve_a` (N=128), `refine` (6 corridas SPG N=64), `solve_b` (N=128; la elección del caso (b) se tomó del `exploracion_b.json` guardado: no reproduje la exploración de los 14 candidatos del grupo (b) con L-BFGS-B), `assemble` | 39 min 48 s de reloj (34 min 50 s de CPU; en `solve_b` SPG 1903 s y L-BFGS-B 333 s) | `solve_a`, los 6 refinamientos, `solve_b` (SPG 800 gradientes ρ/ρ₀=1.16, J=2.329e-3; L-BFGS-B 193 gradientes ρ/ρ₀=8.8e-6, J=1.77836e-3, ‖Δq‖_∞=0.338), `analysis_{a,b}.npz`, `summary.json` y las tablas `e3_contact/e3_interior_integral/e3_refinement.tex`: **idénticos** |
| E7 reducido | κ=300,100,30 (60 it., N=64) con `reproducir_E7_reducido.py` | 2×1 min | it. de convergencia 10/33/—, contracción 0.2158/0.6567/1.000, 2κc = 129.48/131.34/60, subidas de J 0/1/31: **idénticos** a `summary.json` |
| E8 reducido | E1 con extremo libre (N=64, κ=1e-3, presupuesto 400) | 6 min | JSON/NPZ **idénticos** |
| `run_all.py --quick --skip-tests` | todos los experimentos en baja resolución | 18 min 51 s (carga alta) | 9/9 OK; los resultados `--quick` están **no convergidos** (p. ej. E8: cociente pendiente/predicción 0.55 vs. 0.993 completo): sirven solo para probar que el flujo funciona |

**No reproduje con el código** (por costo): E2 completo (16 resoluciones con presupuesto 400), E4 (N=128, 6 casos), E5 (convergencia (i)–(v); R=40 con N=128), E6, E7 con κ ≤ 10, E8 con refinamientos. Sí verifiqué que cada uno **corre** (modo `--quick`) y que sus tablas cortas se derivan de las salidas guardadas (siguiente punto).

**¿Cada cifra de las tablas del artículo sale de una salida guardada?**

* Las 9 tablas `art_*.tex` (twin, kappa, contact, physical, free, free_slope, mesh, methods, sweep): regeneradas con `tablas_articulo.py` a partir de los **JSON/NPZ guardados** (sin resolver EDP) en una copia: **idénticas byte a byte**. Las tablas `e0_*` y `e5_*` usadas en el texto las genera su experimento; las e0 se reprodujeron.
* Cifras en el cuerpo del texto sin salida guardada: **`T(q≡5)=397.4`** (blanco (a), Sec. 7.5) y **`14.86`** (blanco (b)) no están en ningún `.txt/.json/.md` de `resultados/` (solo `14.86` aparece como J₀ en el NPZ de E6). Las recalculé (`cifras_texto_sin_salida.py`): 397.38 y 14.8563 → correctas. Ver C9.
* Cifras derivadas verificadas contra tablas guardadas: «7.5 veces / entre 15 y 250 veces» (Lie–Trotter vs PDAS: 2.89e-4/3.84e-5=7.5; 5.94e-4/3.84e-5=15.5; 9.51e-3/3.84e-5=248), «mejora 1.9–3.6» (libre vs fijo), «21–44 % de reducción de T_rel», «22–36 %» y «<20 %» de cambio de ancho (31/36, 22/30, 18/19 %), «variación < 0.1 %» y η=1/64 (Tabla mesh: 12.935/12.930/12.929/12.928; mediana η=0.015625 en las 4 mallas): todas correctas.

## 5. Validación cruzada del optimizador con mi L-BFGS-B (tarea 4)

`validar_optimizador.py`: reconstruyo el problema **sin importar nada de `articulo/codigo`** (u₀ vórtice a₁=2.5, β₁=3.5; q_ref de la Sec. 7.4; ν=200, R=20, ζ=5, nc=100, caja [4,8], bc fijo; u₁=u[q_ref](ζ) con mi estado), L-BFGS-B de scipy (`maxcor=30, ftol=1e-15, gtol=1e-12`), gradiente discreto de `nematicon_ref.py`.

### 5.1 Gemelo (Sec. 7.4), arranque q≡5 en κ=1e-2 y continuación en κ (cada κ arranca del anterior)

| κ | J* (G1) | J* (indep.) | dif. rel. J | ‖q−q_G1‖_∞ | e_rel (indep.) | ‖q−q_ref‖_∞ (indep.) | T (indep.) | ‖q̇‖ (‖q̇_ref‖=1.675) | gradientes (indep.) |
|---|---|---|---|---|---|---|---|---|---|
| 1e-2 | 5.564744e-3 | 5.564744e-3 | 3.5e-13 | 2.4e-7 | 0.678 | 0.627 | 2.375e-3 | 0.565 | 158 |
| 1e-3 | 9.514160e-4 | 9.514160e-4 | 8.0e-14 | 4.8e-7 | 0.537 | 0.471 | 1.086e-4 | 0.918 | 160 (arranque en caliente) |
| 1e-4 | 1.317157e-4 | 1.317157e-4 | 2.7e-11 | 2.3e-6 | 0.514 | 0.470 | 2.80e-5 | 1.018 | 361 |
| 1e-5 | 2.316284e-5 (marcado `**`) | 2.316e-5 | 2.8e-9 | **4.8e-5** | 0.246 | 0.237 | 3.59e-6 | 1.399 | 733 |
| 1e-6 | — | 2.662e-6 | — | — | **0.112** | 0.108 | 4.4e-8 | 1.618 | 1148 |
| 1e-7 | — | 2.72e-7 | — | — | **0.077** | 0.084 | 1.7e-9 | 1.644 | 668 |

(detalle: `val_gemelo_cont_salida.txt`; KKT: gradiente nodal proyectado ≤ 1.7e-8 en todos).

* **Mismo J y mismo q**: el optimizador del G1 (los dos solvers) es correcto en estos casos. En **κ=1e-5 el G1 marca `**` (ρ/ρ₀=3.6e-3, solvers difieren 1.2e-2) pero su control L-BFGS-B ya está a 4.8e-5 (sup) del mío totalmente convergido** (J a 2.8e-9): el criterio de parada ρ ≤ 1e-6ρ₀ en la métrica de Sobolev es muy conservador en ese caso; la tabla del texto lo describe bien («best control found»), pero es más pesimista de lo necesario.
* **¿q_ref no se recupera por mal condicionamiento real o por defecto del algoritmo?** Lo primero para κ finito, y la recuperación **mejora al bajar κ** si se usa continuación: e_rel = 0.68, 0.54, 0.51, 0.25, **0.11 (κ=1e-6)**, **0.077 (κ=1e-7)** con T→1.7e-9 y ‖q̇‖→1.64 (→‖q̇_ref‖=1.675). Es la conducta de Tikhonov con q_ref de seminorma mínima: **el dato sí contiene la información, pero solo se recupera a costa de κ→0 y de cientos de gradientes**; la afirmación del artículo («not a defect of the optimization but a property of the problem») es correcta, y conviene agregar que el cold start desde q≡5 del protocolo (1500 gradientes por método) no alcanza en κ=1e-5 pero la **continuación en κ** (mi corrida: 733 gradientes en κ=1e-5 a partir de la solución de 1e-4) sí. Mi espectro de Gauss–Newton independiente (`gn_indep_*`) confirma μ₁=153.4, μ₂=2.41e-2, μ₃=1.80e-4, μ₄=4.1–4.2e-5 (ver C1 para la cola).

### 5.2 Caja activa, caso (a) (u₁=u[q≡9], κ=3e-2, caja [4,8]), N=64, nc=100/200/400

| nc | J_h (G1, SPG N=64) | J_h (indep.) | contacto con M (G1) | contacto (indep.) | \|q̇\| celda izq./der. fuera del contacto (G1) | (indep.) |
|---|---|---|---|---|---|---|
| 100 | 52.93525 | 52.935250 | [0.150,4.850] | [0.150,4.850] | 1.63 / 2.67 | 1.630 / 2.668 |
| 200 | 52.73434 | 52.734344 | [0.125,4.875] | [0.125,4.875] | 5.41 / 6.49 | 5.408 / 6.488 |
| 400 | 52.68830 | 52.688304 | [0.125,4.863] | [0.125,4.863] | 3.38 / 0.62 | 3.375 / 0.624 |

**Los números del G1 (incluida la no monotonía de las pendientes) se reproducen exactamente con un optimizador y un gradiente independientes** (nc=100: ‖q_indep−q_G1‖_∞=2.3e-9 contra el control L-BFGS-B del G1, `comparacion_q_caja_salida.txt`), es decir que la no monotonía es una propiedad de la solución discreta (cuantización por la posición de la frontera libre en la celda, como dice el texto) y no un defecto de convergencia de SPG (que además converge en 8 gradientes en ese caso).
Prueba más fuerte de C¹ que la del texto (ver C2): ajuste lineal de q̇ en las 3 celdas adyacentes al contacto y cruce por cero en unidades de celda respecto del primer nodo de contacto: nc=100: −0.44 (izq.) / +0.38 (der.); nc=200: +0.11 / −0.28; nc=400: +0.30 / +0.34. Es decir, el q̇ extrapolado se anula a ≤ 0.5 celdas del contacto en las tres mallas (con un salto J de q̇ el cruce estaría a J/(gΔ) celdas, no acotado por 0.5 al refinar).

### 5.3 Caja activa, caso (b) (caja [4.7,5.3], κ=1e-4, objetivo q_ref), N=64 (el G1 usa N=128; mi J* con N=64 coincide con el suyo a 8 cifras)

| | J* | contacto con M | contacto con m | \|q̇\| M (entra/sale) | \|q̇\| m (entra/sale) | ∫g interior [0.9,1.55] | gradientes |
|---|---|---|---|---|---|---|---|
| G1 (L-BFGS-B, N=128, nc=100) | 1.77836e-3 | [0.20,0.90] | [1.55,4.90] | 0.366 / 0.192 | 0.290 / 1.141 | +0.0837 | 193 |
| G1 SPG-H¹ (800 gradientes, no convergió) | 2.329e-3 | — | — | — | — | — | 800 |
| **indep. L-BFGS-B, nc=100** | **1.77836e-3** (8 cifras) | [0.20,0.90] (15 nodos) | [1.55,4.90] (68 nodos) | 0.366 / 0.192 | 0.290 / 1.141 | +0.0831 | 141 |
| indep., nc=200 | 1.77028e-3 | [0.20,0.90] | [1.575,4.90] | 0.186 / 0.105 | 0.017 / 0.211 | −0.1002 | 137 |
| indep., nc=400 | 1.76836e-3 | [0.20,0.90] | [1.5625,4.9125] | 0.094 / 0.064 | 0.065 / 0.643 | −0.0038 | 149 |

* **Mi L-BFGS-B reproduce J*, los dos conjuntos de contacto y las 4 pendientes del G1** (violación KKT máx. 1.1e-9; nc=100: ‖q_indep−q_G1,L-BFGS-B‖_∞=2.9e-7, mientras que contra el SPG-H¹ no convergido del G1 es 0.34); J_h disminuye como Δ² (diferencias 8.1e-6, 1.9e-6, razón 4.2). El control del G1 en (b) es entonces el óptimo (local) correcto y **el SPG-H¹ simplemente estaba estancado** (J=2.33e-3 vs 1.78e-3), como informa el artículo.
* **∫g sobre el intervalo inactivo interior** (Teorema (iii): ∫g=0): +0.083, −0.100, **−0.004** para nc=100, 200, 400, con ∫|g|≈2.6–2.8 y la cota Δ·máx|g| = 0.39, 0.20, 0.10: el teorema se sostiene y el valor cae a 0.14 % de ∫|g| al refinar. El G1 solo mostró nc=100 (RESUMEN §4: «no se comprobó su decrecimiento con Δ en (b)»). Ver C2.
* **Ambas cotas activas** se obtienen solo con la caja angosta [4.7,5.3] y κ=1e-4; confirmo el comportamiento cualitativo (conjuntos de contacto y signos de g). La elección de este caso fue por exploración: es el **14.º** candidato probado del grupo (b) (`exploracion_b.json`: los 13 anteriores solo activan la cota inferior o ninguna) y el caso (a) el 4.º κ de su lista; la Sec. 7.6 los presenta con «we consider»: conviene decirlo (C10).

### 5.4 Chequeo independiente de la teoría del barrido puro (Sec. 7.8) (`mu_max_E7.py`)

Con mi gradiente, resuelvo E2(b) con κ=100 (L-BFGS-B, 225 gradientes; cotas inactivas) y estimo por iteración de potencias el autovalor dominante de K_FF⁻¹T″ (diferencias finitas centradas del gradiente de T, ε=1e-3, métrica K): **μ_max=131.34 → factor de contracción predicho μ/(2κ)=0.6567, exactamente el 0.6567 observado por el G1 (2κc=131.34)** y umbral κ>μ_max/2=65.7; con κ=300 (239 gradientes): μ_max=129.50 → 0.2158 = el 0.2158 del G1 (2κc=129.48). Confirma de forma independiente la interpretación «el barrido es un paso de gradiente de longitud 1/(2κ) en la métrica de Sobolev» (Prop. 5.1(b)).

## 6. Afirmaciones del texto vs. salidas guardadas (tarea 5) (`verificar_afirmaciones.py`, `verificar_afirmaciones_salida.txt`)

**(i) «Algoritmo 1 monótono pero lento»; filas con asteriscos.**
* Monotonía recalculada desde las historias guardadas (J[k+1] ≤ J[k] con tolerancia relativa 1e-14): **0 subidas** en FBSM-Armijo (A y B, 600 gradientes), también en `armijo_plain` (B), L-BFGS-B y PG-L²; SPG-H¹ sube 50 (A) / 43 (B) veces (no monótono por diseño, como dice el texto); FBSM η=1 y η=0.1 suben 300/299 y 300/150. Todo coincide con el texto.
* «Lento»: tras 600 gradientes ρ/ρ₀=1.0e-2 (A, J−J_min=3e-5) y **0.755** (B; J=5.87e-3 vs. óptimo 9.51e-4: «seis veces» ✓). Sustentado.
* Marcas: re-derivé la regla (`tablas_articulo.py:33-48`) para las 5+16 corridas de producción: `**` en gemelo κ=1e-5, E2(a) κ=1e-5, E2(b) κ=1e-4; ninguna con `*`. El texto (07:114) dice «para κ ≤ 1e-4 los problemas se vuelven demasiado mal condicionados, como indican las marcas», pero (a) κ=1e-4 **no** está marcada y (b) κ=1e-5 **tampoco** (ρ/ρ₀=3.6e-9 de SPG mientras el control reportado, de L-BFGS-B, tiene ρ/ρ₀=0.11 y difiere 4.4e-3 de SPG). Ver C5.

**(ii) «El barrido puro solo converge para κ≳65».** Los datos (exp_07, κ=1000, 300, 100: convergen en 6, 10, 33 iteraciones; κ=30: no) **acotan el umbral entre 30 y 100**; el «≈65» es la predicción lineal μ_max/2 con μ_max≈130, **no un valor observado** (la grilla no tiene puntos entre 30 y 100). Mi chequeo independiente (§5.4) respalda la teoría; el texto lo escribe como si fuera observado («the plain sweep is convergent only for κ≳65»). Además se generaliza a «cuatro órdenes de magnitud por encima de los κ de interés» (conclusiones, 08:6) a partir de **un** problema (E2(b)); en el gemelo μ₁=153 (otro punto, otro blanco). Ver C11.

**(iii) Caja periódica R=20 no convergida (J* cambia 4.3 % con R=40).** Salidas: J* = 9.51416e-4, 9.15084e-4, 9.12002e-4 (R=20,30,40) → 4.3 % y 0.34 %; u(ζ) 2.46e-2 y 7.9e-4; T(q≡5) 12.1 % y 0.66 %. **Respaldado**, y el texto (07: 197) lo dice con claridad. Mi complemento (`ancho_vs_R.py`): para el haz gaussiano de E4 (ν=20, a=1.9916) el ancho w(ζ) con q=4.2/5/7 es **idéntico a 5 cifras** en R=20, 30, 40 (fracción de masa en el borde ≤ 1e-13): el efecto afecta solo a los experimentos con vórtice y ν=200. El Resumen y las Conclusiones **no mencionan** la limitación (solo la Sec. 7.9) (C12).

**(iv) Haz gaussiano 18–36 % del cambio de ancho pedido.** Cálculo desde `exp_04_fisico/summary.json` (w_unc=2.12132): +3 %: 31 %, 36 %; −3 %: 22 %, 30 %; +10 %: 18 %, 19 % (κ=1e-3, 1e-4). El texto dice «entre 22 % y 36 % para ±3 % y menos de 20 % para +10 %»: **respaldado**. Pero la explicación «el funcional mide la distancia L² al campo objetivo, incluida su fase, y no el ancho» se presenta como una de «dos razones» sin evidencia: el diagnóstico guardado (fase libre ≈ T_rel con diferencias ≤1.5 %) muestra justamente que la **fase global** no explica el residuo. La segunda razón (autoridad limitada: q≡4.2 y q≡7 cambian el ancho solo −3.3 % y +6.6 %) sí está medida (y la reproduzco: −3.32 %/+6.58 %). Ver C13.

**(v) Extremo libre (exp_08).** Cocientes pendiente/predicción 0.993, 0.996 (E1 nc=100, 200) y 0.987, 0.994, 0.997 (E2(a) nc=100, 200, 400), mejora de J 1.9–3.6 ✓, q(ζ)=4.39, 7.09, 6.70 ✓ (también reproducido bit a bit el E1 libre). **El test es casi una tautología**: en el nodo libre ζ la condición de optimalidad discreta es −2b_nc+2κ(Kq)_nc=0 con (Kq)_nc = pendiente de la última celda y b_nc≈G(ζ)Δ/2; por lo tanto «pendiente = Δ|g(ζ)|/2» vale a menos de la variación de G en una celda en cuanto el optimizador converge, sin importar si la condición natural continua q̇(ζ)=0 es la correcta (`exp_08_libre.py:36`). Lo que sí aporta es que g(ζ) queda acotado al refinar (la pendiente → 0 como Δ). Ver C3.

## 7. Reproducibilidad (tarea 6)

* **Semillas:** fijas (`default_rng(20260101)` en E0, `default_rng(nc)` en el barrido de la flecha 4, `default_rng(7/3/0/2/1/5/11)` en los tests); el resto del flujo es determinista (sin muestreo). Prueba empírica: bit a bit con otras versiones de numpy.
* **Versiones declaradas:** README (Python ≥3.10, «probado con numpy 2.5, scipy 1.18, matplotlib 3.11, Python 3.13») + `requirements.txt` (cotas inferiores `numpy>=2.0 scipy>=1.13 matplotlib>=3.8 pytest>=8`, sin cota superior ni `pip freeze`; los `params.json` guardan las versiones reales). Bien; ver C7 para lo que falta en el artículo.
* **Comando por tabla/figura:** el README tiene una tabla artículo↔script↔archivos completa y los comandos para paralelizar y ensamblar. Todos los scripts nombrados existen y corren. Las 10 figuras incluidas por el texto (`e0_taylor, e1_controls, e1_gn_spectrum, e2_controls_a/b, e3_case_b, e4_controls, e4_width, e6_J, e8_controls`) están en `articulo/figuras/`.
* **`run_all.py`:** funciona (`--quick --skip-tests`: 9/9 OK en 18 min 51 s bajo carga; el README no da tiempo). El modo completo es de ≈2 h 20 min (RESUMEN §10) — no lo corrí entero (ver §10).
* **Salidas guardadas = lo que genera el código:** E0, E1 (5/5), E3 (a), (b) y refinamientos, E7 (3 κ), E8 (E1) idénticos bit a bit (dif. 0.0 en JSON/NPZ, byte a byte en CSV/TEX).
* **Cifras en el texto sin script/salida:** solo T(q≡5)=397.4 (y 14.86) (C9); el resto de las cifras que revisé sale de tablas o resúmenes guardados.
* **Archivos pesados/sobrantes:** `articulo/codigo_original/*.ipynb` 4.5 MB (3 cuadernos con salidas) y `articulo_v1*.pdf` 800 KB cada uno, `Paper AMOP publicado.pdf` 308 KB (versión editorial publicada en un repositorio público: revisar derechos de redistribución); No hay `__pycache__` ni `_quick/` en git (`articulo/.gitignore` los excluye; no hay `.gitignore` en la raíz, pero no hace falta para `articulo/`). `tangent_check.log` está versionado a pesar de la regla `*.log` (C16).

## 8. Observaciones numeradas

Clasificación: [BLOQUEANTE] invalida un resultado; [MAYOR] afecta una conclusión o la verificabilidad; [MENOR] precisión, claridad, robustez. **No hay [BLOQUEANTE] ni [MAYOR].**

**C1 [MENOR] Cola del espectro de Gauss–Newton (Fig. 5 derecha, tabla `e1_gn_modes.tex`) dependiente de ε.** `exp_01_gemelo.py:51` fija ε=2e-3 para las diferencias finitas centradas del gradiente; el error de truncamiento es O(ε²) y domina los autovalores pequeños. Mis cálculos con ε=5e-4, 2e-3, 8e-3 (`gn_sensibilidad_eps.txt`; reproduzco los valores del G1 a 4 cifras con su ε):

| k | G1 (2e-3) | mío 5e-4 | mío 2e-3 | mío 8e-3 | Richardson (5e-4, 2e-3) |
|---|---|---|---|---|---|
| 1 | 1.534e+2 | 1.534e+2 | 1.534e+2 | 1.534e+2 | 1.534e+2 |
| 2 | 2.412e-2 | 2.412e-2 | 2.412e-2 | 2.413e-2 | 2.412e-2 |
| 3 | 1.797e-4 | 1.796e-4 | 1.797e-4 | 1.812e-4 | 1.796e-4 |
| 4 | 4.223e-5 | 4.141e-5 | 4.223e-5 | 5.541e-5 | 4.135e-5 |
| 5 | 2.314e-7 | 1.998e-7 | 2.314e-7 | 8.04e-7 | 1.98e-7 |
| 6 | 1.285e-7 | 1.091e-7 | 1.285e-7 | 3.54e-7 | 1.08e-7 |
| 7 | 1.186e-8 | 2.77e-9 | 1.186e-8 | 1.54e-7 | 2.2e-9 |
| 10 | 1.834e-9 | 1.40e-10 | 1.834e-9 | 2.72e-8 | 2.7e-11 |
| 12 | 8.15e-10 | 5.7e-11 | 8.15e-10 | 1.23e-8 | 6.3e-12 |

Los autovalores k≤4 son fiables (≤2 %), k=5,6 al ~20 %; a partir de k=7 los valores publicados están sobreestimados en 1–2 órdenes (≈5× en k=7, ≈70× en k=10, ≈130× en k=12 respecto de Richardson). El conteo de modos «μ_k>2κ» (2 y 4) **no cambia** (depende solo de μ₁–μ₄); la conclusión cualitativa (decaimiento rapidísimo) tampoco, pero la figura muestra valores que son ruido de FD. *Corrección:* usar ε más chico + Richardson (o producto hessiano-vector exacto), o truncar la figura en k=6; indicar el ε en el pie. Nota adicional: para κ=1e-4, μ₃=1.8e-4 está a 0.9·(2κ): «dos direcciones» es un caso de frontera.

**C2 [MENOR] La evidencia de C¹ en los contactos y de ∫g=0 (Sec. 7.6, 07:137) es poco informativa tal como se presenta.** (a) La cota que se usa para «verificar» C¹ es |q̇| ≤ Δ|g| (en la tabla: 1.63 vs 16.85); un salto de q̇ de tamaño J ≈ 2–6 también la cumpliría en nc=100, y al refinar las pendientes (1.63→5.41→3.38; 2.67→6.49→0.62) no decrecen, como el propio texto reconoce. (b) ∫g=0.08 «con una incertidumbre de orden Δ|g|≈0.4» (07:137) es una prueba sin potencia (0.4 ≫ 0.08 y el 15 % de ∫|g|=2.63). *Evidencia que sí funciona (reproducida con mi solver, §5.2–5.3):* (a) cruce por cero del ajuste lineal de q̇ cerca del contacto, siempre a ≤ 0.5 celdas (−0.44…+0.38) en nc=100/200/400; (b) ∫g=+0.083, −0.100, −0.004 para nc=100/200/400 frente a las cotas 0.39, 0.20, 0.10. *Sugerencia:* incluir la tabla de refinamiento para el caso (b) y el ajuste de q̇ para el (a) (las pruebas están en `validar_optimizador.py`, `int_g_interior.py`); el código ya hace `assert slope ≤ Δ|g|` en `tablas_articulo.py:105`, que es esa misma prueba débil.

**C3 [MENOR] Condición natural del extremo libre (Sec. 7.7, Tabla `free_slope`) casi tautológica.** Ver §6(v). La concordancia al 1.3 % y el «se divide por 2 al duplicar nc» siguen directamente de la condición discreta −2b_nc+2κ(Kq)_nc=0. Es un chequeo de convergencia del optimizador, no del teorema. *Sugerencia:* reformular («consistente con») o comparar q̇ en un punto interior cercano a ζ (p. ej. ajuste lineal/cuadrático de q cerca de ζ y extrapolación de q̇(ζ)) con q̈=−g.

**C4 [MENOR] «L-BFGS-B attained the tolerance» en el caso (b) con ρ/ρ₀=8.8e-6 (07:137) frente al protocolo de 07:68 (parada en ρ ≤ 1e-6ρ₀).** En `solve_b_N128.json` L-BFGS-B terminó por `ftol` (`CONVERGENCE: RELATIVE REDUCTION OF F ≤ FACTR*EPSMCH`, 193 gradientes), no por el criterio común; lo mismo en E8 E1 libre (ρ/ρ₀=3.3e-5, reproducido). Es el piso esperable cuando el gradiente adjunto no es exactamente el de J_h (error relativo 1.3e-5 en régimen rugoso, §2) y `ftol=1e-16` corta primero. No afecta los resultados (mi solver independiente con KKT 1e-9 da el mismo control: ‖Δq‖_∞=2.9e-7) pero el texto debería decir «alcanzó ρ/ρ₀ = 8.8·10⁻⁶ y se detuvo por ftol» o declarar que el umbral de las marcas (1e-4) es el que se cumple.

**C5 [MENOR] Marcas y columna ρ/ρ₀ de las tablas `art_*`.** `tablas_articulo.py:45` toma el **mínimo** ρ/ρ₀ entre los solvers cuyo J está a 1e-6 del mejor, no el ρ del control que se reporta. En E2(b) κ=1e-5 la fila muestra ρ/ρ₀=3.6e-9 (de SPG) y J, T, q de L-BFGS-B (ρ/ρ₀=0.11 y 4.4e-3 de diferencia con SPG, bajo el umbral 1e-2): sin marca. El texto (07:114) afirma que las marcas indican mal condicionamiento «para κ≤1e-4», pero (a) κ=1e-4 y (b) κ=1e-5 no tienen marca. *Corrección:* reportar el ρ/ρ₀ del control mostrado, o describir la regla («mínimo entre los solvers con J equivalente») en el pie; ajustar la frase.

**C6 [MENOR] Algoritmo 1 (05_gradiente.tex:42-58) vs. `optim.fbsm_armijo`.** (a) Criterio de parada: el texto usa ‖d_k‖_a ≤ ε (absoluto); el código usa ρ=2κ‖d‖_K ≤ rtol·ρ(q_ini) (relativo, `optim.py:74-76`). (b) El texto escribe η_k=min{1, η_{k−1}/γ} con γ genérico; el código tiene γ=1/2 fijo (`optim.py:160`) y σ=1e-4 (`optim.py:133`); los valores no figuran en el artículo. (c) La Tabla «sweep» rotula la última columna «median η_k (Algorithm 1)», pero `exp_07_barrido.py:38` calcula esa mediana con Armijo **simple** (`warm_start=False`, retroceso desde η=1): no es el Algoritmo 1 con arranque en caliente (aunque la elección no cambia la monotonía). *Corrección:* decir en el pie «Armijo simple» o recalcular con `warm_start=True`; declarar α, γ y el criterio relativo.

**C7 [MENOR] Parámetros y versiones que faltan en el artículo para reproducir.** Constantes de SPG (memoria 10, γ=1e-4, τ∈[1e-10,1e10], paso inicial 1/(2κ)), de L-BFGS-B (`maxcor=20, ftol=1e-16, gtol=1e-14`, presupuestos 400/600/800/1500 por experimento) y versión de scipy no están en el texto (sí en `params.json`/README). Las versiones de numpy/scipy deberían estar en la sección de datos y código.

**C8 [MENOR] Huecos de los tests detectados por mutación (§2).** Sobreviven: (M7) factor del paso `1/(2κ)` de Φ, (M8) esquinas de la matriz de rigidez 1/Δ de `ControlMesh.stiffness_banded` (condición natural en extremo libre). Causas: `test_phi_is_descent_direction` con κ=1e-3 tiene el 100 % de los nodos libres en las cotas en sus 6 casos (`phi_test_activo.py`); `test_sobolev_gradient` solo con `bc="fixed"` (las esquinas no intervienen); hay **dos copias** de la rigidez (`grid.py:109-126` y `obstacle.py:25-39`) que ningún test acopla. *Tests sugeridos* (simples): (i) κ grande con cotas inactivas, comprobar que `Φ(q)` es la solución del problema lineal `K r = b/κ` (igualdad, no desigualdad); (ii) `sobolev_gradient` con `bc="free"` contra `solve(K_FF)` denso; (iii) un test de gradiente vs FD con q rugoso y tolerancia ~1e-4 que documente el error O(h⁴). Además el umbral 1e-6 de `test_gradient_vs_finite_differences` no está justificado en el código (hay 30× de margen). *Nota:* un test del adjunto contra mi implementación independiente de este informe (`contraste_G1_vs_indep.py`) podría incorporarse como test de regresión de valores.

**C9 [MENOR] Cifras del cuerpo del texto sin salida guardada.** `T(q≡5)=397.4` (blanco (a)) y `14.86` (blanco (b)) en 07:100 (Sec. 7.5) no aparecen en ninguna salida de `resultados/` (solo J₀=14.856 en el NPZ de E6); son correctas (397.38, 14.8563: `cifras_texto_sin_salida.py`). Agregar al `summary.json` de `exp_02_kappa` (el README afirma que todo número sale de un script y su salida).

**C10 [MENOR] Selección de los casos de la Sec. 7.6 (y de ν=20, a=1.9916 en 7.9).** El caso (a) (κ=3e-2) y el (b) ([4.7,5.3], κ=1e-4) salen de un barrido de candidatos por el criterio «capas ≥ 3 celdas / ambas cotas activas» (`exp_03_restricciones.py:121-141`; NOTAS_PROGRAMADOR §E3), y con la caja [4,8] ninguno de los 13 candidatos previos del grupo (b) activa las dos cotas (el elegido es el 14.º). El texto presenta los casos sin decirlo; basta una frase («chosen among candidates explored at N=64 ...»). Lo mismo con ν=20 (regla «≥1.5× de sensibilidad», documentada en `seleccion.json`).

**C11 [MENOR] «κ≳65» es una predicción, no una observación (07:229) y la generalización de las conclusiones (08:6).** Ver §6(ii). Redactar «the observed threshold lies between 30 and 100, in agreement with μ_max/2≈65 (μ_max=131 estimated from the contraction factor and, independently, from the Hessian)» y limitar la frase de las conclusiones a «for the problem considered». Mi chequeo independiente (§5.4) puede citarse.

**C12 [MENOR] Limitación de la caja periódica no figura en el Resumen/Conclusiones.** J* del vórtice cambia 4.3 % entre R=20 y R=40 (07:197). Una oración en las Conclusiones (y la aclaración de que el haz gaussiano de 7.9 es insensible a R: mi cálculo, 5 cifras) evita que un lector tome los valores absolutos como los del problema en ℝ².

**C13 [MENOR] E4: explicación sin evidencia (07:160).** «Two reasons explain this … the functional measures the L² distance … including its phase, and not the width»: el único diagnóstico disponible (fase libre vs. T_rel, ≤1.5 %) la desmiente para la fase global; reformular como hipótesis o quitarla (la razón de autoridad limitada q≡4.2/7 → −3.3 %/+6.6 % sí está medida y reproducida).

**C14 [MENOR] Los «dos métodos independientes» comparten el gradiente.** SPG-H¹ y L-BFGS-B usan el mismo estado/adjunto/discretización: su acuerdo valida optimizadores, no el gradiente. El gradiente está validado por Taylor/FD y ahora por mi código independiente a 1e-14 (esto puede mencionarse en la Sec. 7.3 para que el lector no sobrevalore el «cross-check»).

**C15 [MENOR] Modo `--quick` y tiempos.** El README no dice que `--quick` produce resultados no convergidos (E8: 0.55 vs 0.993) ni cuánto tarda (19 min con carga). Agregar «smoke test, no interpretar». Además el README dice «E0 completo (N=128), ~1 min» y E0 tarda 2 min 9 s (117.8 s en el `params.json` guardado, 127 s en mi corrida): actualizar.

**C16 [MENOR] Higiene del repositorio.** `articulo/resultados/verificacion_independiente/tangent_check.log` está versionado pese a `*.log` en `articulo/.gitignore` (¿intencional?); el PDF editorial de AMOP (`Paper AMOP publicado.pdf`, 308 KB) está en un repositorio público: revisar los derechos de redistribución; los cuadernos originales (4.5 MB con salidas) podrían moverse a un release.

**C17 [MENOR/INFO] Discretización temporal.** Con nz=400 el J del G1 tiene un error relativo de 3.4e-6 (q genérico) frente al límite convergido (verificado con RK4 más fino y con Strang, §3.3). Es consistente con la tabla de estado y se cancela cerca de q_ref por la «inverse crime» declarada; ninguna conclusión depende de ello. Útil como frase en la Sec. 7.9.

**C18 [INFO] Evidencia positiva de recuperación de q_ref con continuación en κ** (§5.1): e_rel=0.25→0.11→0.077 para κ=1e-5, 1e-6, 1e-7 con 733/1148/668 gradientes de L-BFGS-B. Puede reemplazar o complementar la frase «for κ=1e-5 neither method attained the tolerance within 1500 gradient evaluations» (07:91): con continuación sí se alcanza.

## 9. Qué quedó bien

* Estado, adjunto y gradiente: correctos y consistentes con la deducción del líder y con mi implementación independiente a 1e-14; el test de Taylor y los controles negativos de AMOP son sólidos y reproducen los valores de HALLAZGOS_INICIALES.
* Diseño del código: `ControlProblem` con caché y contadores, Simpson por celda alineado con los nodos de control, estado almacenado sin interpolaciones en z, PDAS exacto, protocolo de dos solvers + marcas de convergencia (es el que permitió detectar el estancamiento de SPG en el caso (b)), `Config` serializable, semillas fijas, `params.json` con versiones.
* Reproducibilidad (bit a bit, entre versiones de numpy), README con la tabla artículo↔script↔salida, `tablas_articulo.py` que construye las tablas desde las salidas.
* El texto es honesto sobre las limitaciones principales (R=20, κ pequeño, SPG estancado, autoridad limitada del control, Armijo lento); la regla de marcas está documentada; el «cruce con el Grupo 2» está bien hecho (y mejor de lo que dice).
* Los resultados de las Secs. 7.4–7.9 que pude reproducir/validar (gemelo, κ, caja activa (a) y (b), barrido puro, extremo libre) se sostienen.

## 10. Qué no pude verificar y por qué

* **E2 completo, E4 (N=128), E5 (i)–(v), E6 y E7 con κ ≤ 10, E8 con refinamientos** no se reprodujeron con el código (cada uno es de 30–100 núcleo-minutos; la campaña completa son ≈2 h 20 min con 4 procesos): solo verifiqué que corren (`--quick`), que sus tablas cortas salen de las salidas guardadas y que las cifras del texto que citan coinciden con ellas. Sí reproduje con mi propio código partes de su contenido: E7 (μ_max), E3 (a)/(b), gemelo, E4 (insensibilidad a R, q≡4.2/7).
* La **exploración** del caso (b) de E3 (14 candidatos) no se repitió: usé el `exploracion_b.json` guardado para la elección del caso; el caso (a) sí se reprodujo desde cero (`explore_a`).
* **No ejecuté `run_all.py` completo** (≈2 h 20 min) ni la compilación LaTeX; no revisé figuras ni el PDF.
* **Sec. 6/5 (teoría)**: fuera de mi alcance (la revisión matemática es del otro programador/matemático); verifiqué solo que Algoritmo 1, Φ y ρ del código corresponden a la Prop. 5.1 y al texto, con las diferencias de C6.
* **No implementé de forma independiente el Algoritmo 1 ni el PDAS**: validé su resultado (J*, q*, contactos con mi L-BFGS-B), la monotonía recalculada desde las historias, el factor de contracción teórico del barrido y los tests/mutaciones del G1; la implementación del paso Φ en sí solo se contrastó con sus tests (PDAS vs. SOR proyectado vs. DST vs. soluciones cerradas).
* No verifiqué independientemente el **esquema espacial**: mi implementación usa también FFT periódica; el acuerdo con el G1 a 1e-14 mide la implementación, no la elección del dominio periódico (cubierta por E5(iv), reproducida parcialmente por mí solo para E4).

## 11. Archivos (todos en `revision/revision_codigo_v1/`)

`pytest_g1.txt`; `contraste_G1_vs_indep.{py,json}`, `_salida.txt`, `contraste_tabla.md`; `cruce_analisis.py` + `_salida.txt`; `taylor_G1.py` + `_salida.txt`; `error_discretizacion_G1.py` + `_salida.txt`; `comparar_resultados.py` (+ `reproduccion_comparaciones.txt`); `validar_optimizador.py` + `val_gemelo_cont_salida.txt`, `val_caja_a_salida.txt`, `val_caja_b_N64_*salida.txt`, `q_indep_*.csv`; `int_g_interior.py` + `_salida.txt`; `comparacion_q_caja_salida.txt`; `mu_max_E7.py` + `_salida.txt`; `gn_indep_*`, `gn_sensibilidad_eps.txt`; `mutacion.py` + `mutacion_salida.txt`, `mutacion_resultados.json`; `phi_test_activo.py` + `_salida.txt`; `margen_tests_G1.py` + `_salida.txt`; `verificar_afirmaciones.py` + `_salida.txt`; `reproducir_E7_reducido.py` + `_salida.txt`; `ancho_vs_R.py` + `_salida.txt`; `cifras_texto_sin_salida.py` + `_salida.txt`.
Para repetir cualquiera: `python <script>` con el venv (numpy/scipy/matplotlib); los scripts importan `articulo/codigo` en modo solo lectura y `revision/herramientas/nematicon_ref.py`.
