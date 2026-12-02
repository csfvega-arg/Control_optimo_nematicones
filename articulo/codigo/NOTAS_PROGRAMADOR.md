# Notas del programador (Fase 1)

Desvíos respecto de `ESPECIFICACION.md`, dudas y hallazgos. Los números citados salen de
`articulo/resultados/exp_00_verificacion/log.txt` y `articulo/resultados/piloto/log.txt`.

## Desvíos / correcciones de la especificación

1. **Factor exponencial del RK4 con factor integrante (§2.3).** La especificación decía `E = exp(−iσh/2)`; el
   propagador libre da `E = exp(−iσh/4)` para medio paso (`E² = exp(−iσh/2)` para el paso completo). Lo detecté al
   comparar mi estado con el de `gradcheck.py` (diferencia O(1)) *antes* de generar cualquier resultado; el código
   siempre usó `exp(−iσh/4)` en `state.py` y, hacia atrás con paso `H = 2h`, `exp(+iσh/2)` en `adjoint.py`. El
   coordinador ya corrigió la especificación. Se agregaron dos tests contra la solución exacta de la propagación libre
   (gaussiana, `tests/test_state.py`): estado hacia adelante y adjunto hacia atrás con acoplamiento apagado, error
   relativo `< 1e-10` (con `R=30`, `N=96`: con `R=20` las imágenes periódicas dan ~1e-9 y el test fallaría por la
   caja, no por el integrador).
2. **Restricción `nz` múltiplo de `4·nc`** (cada celda de control con un número par de intervalos `H = 2h`, necesario
   para Simpson). Consecuencia para E5(iii): de la grilla `nz ∈ {100,200,400,800} × nc ∈ {25,50,100,200}` solo son
   válidas las combinaciones con `4·nc | nz` (p. ej. `nz=100 ⇒ nc=25`; `nz=400 ⇒ nc ≤ 100`; `nz=800 ⇒ nc ≤ 200`).
   Para barrer `nc` hay que subir `nz` (cuesta lo que cuesta) o aceptar la grilla triangular. Si se quiere relajar,
   habría que cambiar la cuadratura de `b_j` (p. ej. Simpson sobre pares de celdas), no lo hice.
3. **PDAS: nº de iteraciones.** Crece como ~0.28·nc cuando el contacto es de tamaño macroscópico (independiente de `c`
   y del arranque); cada iteración es un tridiagonal, así que el costo es O(nc²) y despreciable (nc=800: 0.1 s). El
   `max_iter` por defecto es `2n+50` (con 200 la corrida nc=800 no convergía; lo vi en la primera versión de E0).
4. **L-BFGS-B como comparador del QP:** solo llega a ~4e-8 respecto de PDAS/SOR (mal condicionamiento de `K`); el
   criterio 1e-8 de la especificación se cumple con el **SOR proyectado** (tolerancia 1e-14 en la actualización); con
   L-BFGS-B el test exige 1e-6.
5. **Residuo KKT** reportado como `‖p − clip(p + (Δ/2)λ, m, M)‖_∞` (independiente del parámetro `c` de PDAS, en
   unidades de `p`). Con la versión `c·λ` el redondeo da ~1e-12·(nc/100)² y el criterio `<1e-12` no es robusto.
6. **Error contra soluciones cerradas, caso sin contacto:** con la carga consistente (`b_j = ∫ c φ_j`) la solución P1
   es exacta en los nodos (la solución es cuadrática), así que el error es de redondeo (~1e-13), no `O(Δ²)`. La
   fórmula del borrador (DST con autovalores continuos `(kπ/ζ)²`, `solve_poisson_dst_spectral`) sí da error `O(Δ²)`
   (orden 2.00 observado) y difiere de la discreta; la discreta coincide con el tridiagonal a ~1e-13.
7. **Con contacto** el orden observado ajustado es 1.9–2.3, con oscilaciones por la posición del punto de contacto
   respecto de la malla (el error no baja monótonamente de un `nc` al siguiente; ver `e0_arrow4_closed_form.tex`).
8. **Armijo (`fbsm_armijo`) y κ chico:** con `κ = 1e-3` el paso completo `η = 1` casi nunca es aceptado y la
   búsqueda lineal necesita ~10 resoluciones de estado por iteración (el piloto cuenta 223 estados vs 21 adjuntos
   en 20 iteraciones). Agregué `warm_start=True` (primer ensayo `min(1, 2η_prev)`), por defecto apagado para
   respetar la especificación. Para E6 conviene decidir si se compara con o sin él.
9. **Caché de estado:** `ControlProblem.value(q)` guarda los campos `u_n, θ_n` en buffers internos (se sobreescriben
   en cada solve almacenado) y el estado resuelto queda cacheado por hash de `q`; `value_and_grad` en el mismo `q`
   solo resuelve el adjunto. Los contadores cuentan resoluciones reales. `ControlProblem.U/TH` son vistas del buffer.
10. **`workers` de `scipy.fft`:** no ayuda a estos tamaños (N=64–256, ver `piloto/timings.csv`); lo dejé configurable
    con default 1.
11. Las líneas `'created' timestamp seems very low` que aparecen al guardar PDFs son un aviso inocuo de matplotlib/
    fontTools (fuente cmr10); no afectan los resultados.

## Hallazgos que conviene conocer (detalle en los logs)

- Gradiente: error relativo adjunto corregido vs FD ≈ 1.5–2·10⁻⁸ con los parámetros por defecto (N=128, nz=400,
  nc=100, κ=0, bc libre), a ε_FD = 1e-4 (las FD con ε=1e-3 difieren ~1e-7 entre sí: la FD domina el error medido).
- Test de Taylor: pendiente 2.000 para ε ∈ [1e-6, 1e-2]; meseta de redondeo ~2e-13 desde ε ≲ 1e-7. La variante
  AMOP (44d,f) da pendiente 0.999.
- Masa: deriva `|‖u(ζ)‖²/‖u0‖²−1| = 2.4·10⁻¹⁰` con nz=400 (orden 4 en h); residuo elíptico ~2.5·10⁻¹³ (N=128).
- Lie–Trotter del borrador: el criterio `max|q_{n+1}−q_n| < tol` deja un residuo `max|−q″−g|` igual a `tol/dt`
  (0.05, 0.1, 0.2 para dt = 0.002, 0.001, 0.0005 con tol = 1e-4), reproduciendo HALLAZGOS §3; con `diff/dt < tol`
  el residuo es ~tol. Con penalización, el error respecto de PDAS no tiende a 0 con dt → 0 a β fijo: está dominado
  por la violación de la cota, O(1/β) (ver `tablas/e0_lie_trotter_error.tex`).

# Fase 2 (experimentos E0-ampliado, E1-E8): desvíos y hallazgos

(Los números concretos están en `articulo/resultados/RESUMEN_RESULTADOS.md`.)

## Cambios en el código respecto de la Fase 1
- `fbsm_armijo`: `warm_start=True` por defecto (decisión del matemático); `rtol` (criterio común `ρ ≤ rtol·ρ(q_ini)`,
  `ρ = 2κ‖Φ(q)−q‖_K`) en todos los optimizadores; `ρ` se guarda en las historias (`history["rho"]`). L-BFGS-B corta
  por el mismo criterio mediante `StopIteration` en el callback (además del presupuesto de evaluaciones) y usa
  `ftol=1e-16, gtol=1e-14`.
- `optim.production_solve`: protocolo de producción (SPG-H1 + L-BFGS-B desde `q ≡ 5`, óptimo = el de menor `J`).
- `problems.dilate`: objetivo `s·u(s x)` por interpolación espectral (probado: exacto para gaussianas, conserva la masa a 1e-12).
- `gradient.cell_integrals`: integral de `G` por celda (Simpson), usada en E3.
- `io_utils.set_quick`: las corridas `--quick` van a `resultados/_quick` y `figuras/_quick`.

## Desvíos de lo pedido (todos documentados también en los `params.json` / logs)
1. **Presupuestos.** Para que el conjunto completo entre en el tiempo disponible: E2 usa presupuesto 400 gradientes
   por método (no 1500) y E8 400; E4 400 (N=128); E3 800 (N=128); E6 600; E5(iii) 800, (iv) 400, (v) 300. Todos los casos de E1 usan 1500 (N=64) y 800 (N=128) y, salvo
   κ=1e-5, terminan por el criterio `ρ ≤ 1e-6 ρ0` mucho antes (ver tablas).
2. **E3.** (a) con κ=1e-3 (y 1e-2, 1e-4) el contacto con M=8 abarca casi todo [0,ζ] y las capas de transición ocupan 1-2 celdas
   (|q̇| en el borde no es pequeña, no hay nada que verificar); elegí el primer κ del grupo {1e-3,1e-2,1e-4,3e-2,1e-1,...} con capas
   de ≥3 celdas (κ=3e-2). (b) Ninguno de los casos sugeridos activa las dos cotas: `q_osc` con A=3,4 y κ=1e-3,1e-2,1e-1 solo
   activa la cota inferior m (A=5 queda excluido a priori: `q_osc(3ζ/4)=0` hace singular el modo cero de `−νΔ+q`); la caja [4.5,5.5]
   con q_ref y κ=1e-3,1e-2,1e-1 tampoco (solo m, o ninguna). Lo que sí da ambas: caja [4.7,5.3] con el q_ref de E1 y κ=1e-4. Exploración
   (N=64) registrada en `exp_03_restricciones/exploracion*.json`. La exploración del grupo (b) usa L-BFGS-B porque
   **SPG-H1 se estanca con restricciones activas** (ρ/ρ0 queda en 0.2-0.7 tras 500 gradientes; ver `exploracion_b_spg_not_converged.json`).
   Las refinaciones nc=200,400 de (a) se hacen a N=64 (nz=4nc) con SPG-H1, y se agrega κ=1e-2 (capas más gruesas).
3. **E4.** Selección de ν por regla explícita (el de mayor sensibilidad de w(ζ) a q con resolución verificada; ν<200 solo si
   gana ≥1.5×): resultó ν=20, a*=1.9916 (ver `exp_04_fisico/seleccion.json`), no ν=200.
4. **E7s.** La grilla pedida (κ ≤ 10) no contiene ningún valor para el que el barrido puro converja: el umbral es κ ≈ μ_max/2 ≈ 77
   (μ_max ≈ 153 es el mayor autovalor del hessiano de T en la métrica K, E1). Agregué κ ∈ {30, 100, 300, 1000} para mostrar la transición.
5. **E5(iii).** El "más fino" es (N,nz,nc)=(64,800,200) (mayor nc); la corrida (128,400,100) no es más fina en nc. Resolvedor: SPG-H1 (el mismo para
   los siete).
6. **E6/E5(v).** `pg_L2_armijo` no alcanza `ρ ≤ 1e-3 ρ0` en el presupuesto en la mayoría de los casos (se marca con `*`).

## Hallazgos de la Fase 2 que conviene conocer (detalle y números en `articulo/resultados/RESUMEN_RESULTADOS.md`)
- **SPG-H1 falla donde hay cotas activas o κ muy chico** (se estanca; el criterio `ρ ≤ rtol·ρ0` no se alcanza). L-BFGS-B sí converge. Con κ moderado y sin
  cotas activas ambos dan el mismo control a ~1e-6. Hipótesis (no verificada): el paso de Barzilai-Borwein en la métrica K con proyección se vuelve
  muy conservador cuando el hessiano reducido tiene un espectro que decae súper-exponencialmente. No lo investigué más.
- **Mal condicionamiento del problema inverso** (E1): hessiano de T en q_ref con autovalores 153.4, 2.4e-2, 1.8e-4, 4.2e-5, 2.3e-7, ... (métrica K).
- **El barrido FBSM puro** equivale a una iteración de Richardson con paso 1/(2κ) en la métrica K: converge sii κ > μ_max/2 (≈ 65 aquí); se midió el factor
  de contracción y coincide con μ_max/(2κ) (E7s).
- **Tamaño de la caja:** con R=20 el resultado difiere del de R=40 a nivel porcentual (u(ζ): 2.5 %, T(q≡5): 12 %, J* de E1: 4.3 %); con R=30 quedan décimas de %.
  Todos los experimentos usan R=20 (valor de los cuadernos); si se quiere reportar valores absolutos habría que correr con R=40 (el costo por gradiente a N=128 es ~1.3 s).
- **E3:** el contacto con M en el caso (a) es casi todo el intervalo y las capas de transición tienen ≤ 3 celdas a nc=100; el refinamiento no muestra |q̇| → 0 de
  forma monótona (valores cuantizados por la posición del punto de contacto dentro de la celda; sí cumplen la cota O(Δ)). Para ver la anulación de q̇ haría falta
  una malla de control adaptada (o un caso con capas más gruesas: κ mayor, p. ej. 1).
- **E5(v):** salvo L-BFGS-B, ningún método llega al criterio en un número de gradientes independiente de nc dentro del presupuesto de 300.
- Las corridas `--quick` guardan en `resultados/_quick/` y `figuras/_quick/` (se pueden borrar).

# Fase 3 (ronda 2 de revisión)
- Nuevos: `exp_09_regularidad.py`, `exp_10_continuacion.py`, `parametros_optimizadores.py`, `tests/test_stiffness_phi.py`; modificados `exp_01_gemelo.py` (espectro GN con Richardson y máscara de fiables),
  `exp_07_barrido.py` (κ=50,65,80 con 400 iteraciones; mediana de η con Armijo simple y en caliente), `exp_00_verificacion.py` (error de J_h vs nz), `exp_02_kappa.py` (T0), `exp_05_convergencia.py` (parte vi),
  `run_all.py` (`exp_09`/`exp_10` con dependencias; escribe `parametros_optimizadores.json`), `README.md` (humo `--quick`, tiempos, parámetros). `summary.json` existentes: solo se agregaron claves
  (`exp_02_kappa`: `T0`, `T0_rel` por fila; `exp_07_barrido`: `n_iterations`, `eta_median_plain`, `eta_median_warm`, ...; el orden de las filas de E7 ahora es por κ decreciente). `gn_spectrum.json`: `mu` pasó a ser la estimación Richardson R2 (antes ε=2e-3, guardada en `mu_old_eps2e-3`).
- El `ρ/ρ0` de las corridas con arranque en caliente (E9(b), E10) es relativo al arranque, no a q≡5; por eso se guarda también el ρ absoluto y la norma del gradiente nodal proyectado.
- L-BFGS-B en E9(b) nc=400 terminó con `ABNORMAL` (búsqueda lineal) con ρ absoluto 4e-9; en E10 κ=1e-5 y 1e-6 por `ftol`.
- Los valores de μ_k son Ritz de los primeros 30 modos seno (ver RESUMEN, F3.2).

# Fase 4 (cierre)
- Nuevos: `exp_07b_mumax.py` (se descubre solo por `run_all.py`, depende de `exp_07_barrido.py`; en `--quick` hace una sola iteración corta con κ=300), `tiempos.py` (solo con `run_all.py --pilot`, al final y sin otros procesos).
- `exp_09_regularidad.py`: `part_a_windows` (ventanas 3–6 celdas, gΔ/2) → `part_a_ventanas.json`. `exp_03_restricciones.py`: rótulo ϑ/Δ.
- El tiempo de `--quick` con `--jobs 4` fue 394 s; la medición de tiempos sin carga de `tiempos.py` varía hasta ±10 % entre repeticiones a N=128.
