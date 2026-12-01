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
