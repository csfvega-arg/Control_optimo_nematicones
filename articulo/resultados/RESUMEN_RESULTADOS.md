# Resumen de resultados (Fase 2)

Todo número de este documento sale de un script de `articulo/codigo/experiments/` y está guardado en
`articulo/resultados/<carpeta>/` (el archivo exacto se indica entre paréntesis; `log.txt` de cada carpeta tiene las líneas
originales). Las tablas LaTeX están en `articulo/resultados/tablas/` y las figuras en `articulo/figuras/`.
Salvo indicación contraria: vórtice `u0 = 2.5 (x+iy) exp(-r²/3.5²)`, `ν=200`, `R=20`, `ζ=5`, `nz=400`, `nc=100`, caja `[4,8]`,
`bc` fijo con `q(0)=q(ζ)=5`, arranque `q ≡ 5`. **Protocolo de resolución**: dos métodos independientes (`spg_H1` y
`lbfgsb`), parada común `ρ = 2κ‖Φ(q)−q‖_K ≤ rtol·ρ(q_ini)` (rtol = 1e-6 salvo E5(v): 1e-3) o presupuesto de gradientes;
el "óptimo calculado" es el de menor `J` y se reporta la discrepancia entre ambos. `ρ/ρ0` en las tablas es el del método elegido.

## 0. Advertencias generales (leer antes de redactar)

1. **SPG-H1 se estanca con restricciones activas** y/o κ muy chico (E1 κ=1e-5: ρ/ρ0=1.2e-2 en 1500 gradientes; E2(a) κ=1e-5: 0.71;
   E3(b): 1.16 en 800 gradientes; exploración E3(b) con SPG: ρ/ρ0 de 0.2 a 0.7 tras 500 gradientes). L-BFGS-B converge en esos casos.
   En los problemas sin cota activa y κ moderado ambos coinciden a ~1e-6 en norma sup. Por eso el protocolo de dos métodos es
   necesario y la tabla de cada experimento indica cuál ganó.
2. **El problema inverso es mal condicionado** (E1): `T → 0` pero `q` no se recupera punto a punto, ver §2.
3. **El tamaño de la caja importa** (E5(iv)): con `R=20` (el valor de los cuadernos y de todos los experimentos) `u(ζ)` difiere un 2.5 % y
   `T(q≡5)` un 12 % del valor con `R=40`; `J*` de E1 difiere 4.3 %. Las conclusiones cualitativas no dependen de esto, los valores
   absolutos de las tablas sí (son los del problema periódico con `R=20`).
4. **El barrido puro (FBSM η=1) solo converge si κ > μ_max/2 ≈ 65** (E7s); con la grilla de κ de E1–E3 (κ ≤ 1e-1) no converge nunca.
5. Los presupuestos de gradientes fueron: E1 1500 (N=64) y 800 (N=128); E2 400; E3 800 (N=128); E4 400; E8 400; E6 600; E5 ver §6.
   (E2/E4/E8 más bajos que lo pedido para entrar en el tiempo; los casos que no llegaron a `ρ ≤ 1e-6 ρ0` están marcados abajo.)

## 1. E0 Verificación (`exp_00_verificacion/`, `exp_00_verificacion.py`)

* **Derivada direccional** (`exp_00_verificacion/directional_derivative.csv`, `tablas/e0_directional_derivative.tex`). FD centrada, ε=1e-4.
  Par 1 (κ=0, extremo libre, N=128, nz=400, nc=100, `q=5+0.8 sin(2πz/ζ)`, objetivo `u[q_ref]`):

  | δq | FD | adjunto corregido (err. rel.) | AMOP (44d,f) (err. rel.) | AMOP (38a,c) (err. rel.) |
  |---|---|---|---|---|
  | sin(πz/ζ) | +26.4376660 | +26.4376664 (1.5e-8) | +64.910 (1.46) | +1.135 (0.96) |
  | (z/ζ)² | +15.0635929 | +15.0635932 (2.0e-8) | +19.999 (0.33) | +1.543 (0.90) |
  | aleatoria suave | +5.5182902 | +5.5182903 (1.8e-8) | +9.050 (0.64) | +0.390 (0.93) |

  Par 2 (κ=1e-2, `bc` fijo, `q = clip(5+1.5 s(1−s)·4 cos(3πs), 4, 8)`, `u1 = 0.9 u_sc(0.9 x)`): δq=sin(πz/ζ): FD +7.13866665,
  corregido +7.13866670 (6.4e-9), AMOP(44) err. 4.57, AMOP(38) 0.94; δq=z(1−z/ζ)cos(2πz/ζ): FD −0.55624136, corregido −0.55624135
  (1.9e-8), AMOP(44) 4.54, AMOP(38) 0.77.
* **Taylor** (`taylor.csv`, `taylor_pair2.csv`; `figuras/e0_taylor.pdf`, `figuras/e0_taylor_kappa.pdf`): pendiente **2.000** (adjunto corregido,
  ε ∈ [1e-6,1e-2]) y **0.999** (AMOP 44d,f), en los dos pares; piso de redondeo ~2e-13.
* **Cruce con el Grupo 2** (`cruce_grupo2.{json,txt}`): mismo caso (N=32, L=14 ⇒ R=7, ν=0.8, ζ=2, u0/u1 gaussianas con fase, q y δq dados).
  Su valor κ=0: −1.776337930; el nuestro (adjunto, control P1 en nc celdas, nz=4nc): nc=100: −1.7761143 (dif. rel. 1.3e-4), 200: −1.7762820 (3.2e-5),
  400: −1.7763240 (7.9e-6), 800: −1.7763344 (2.0e-6) — convergencia de orden 2 en Δ (error de interpolación P1 de q y δq); extrapolación de
  Richardson (nc=400,800): −1.7763379311 → diferencia relativa **6.4e-10**. κ=0.05: su −1.754059631; Richardson −1.7540596316 → **3.5e-10**.
  La FD (Richardson) del J_h propio coincide con nuestro adjunto a 1e-10…1e-13 en todos los nc. Es decir: coinciden a ~1e-9 una vez eliminado el
  error de representación del control.
* **Estado vs nz** (`state_vs_nz.csv`, `tablas/e0_mass_residual.tex`, `figuras/e0_state_order.pdf`; N=128, nc=25, referencia nz=3200): órdenes 3.99, 4.00, 4.00, 4.09;
  deriva de masa en ζ 6.9e-8 (nz=100), 4.0e-9 (200), 2.4e-10 (400), 1.5e-11 (800), 9.0e-13 (1600); residuo elíptico ~2.5e-13.
* **Flecha 4 vs soluciones cerradas** (`tablas/e0_arrow4_closed_form.tex`, `figuras/e0_arrow4_order.pdf`): sin contacto, error de redondeo (≤ 2e-11);
  con contacto, orden ajustado 2.33 (cota M) y 1.92 (cota m), con oscilaciones por la posición del contacto; residuo KKT ≤ 1.8e-15;
  iteraciones de PDAS ∝ nc (7…167 para nc=25…800). DST discreta = tridiagonal (≤1.3e-13); DST con autovalores continuos (fórmula del borrador): orden 2.00.
* **Lie–Trotter del borrador vs PDAS** (`tablas/e0_lie_trotter_{stop,error}.tex`, `figuras/e0_lie_trotter_{stop,error}.pdf`): con el criterio
  `max|q_{n+1}−q_n| < tol` (tol=1e-4) el residuo final es tol/dt: 0.05, 0.1, 0.2 para dt = 0.002, 0.001, 0.0005 (con `diff/dt<tol`: 1e-4). Con penalización
  y contacto (nc=256) el error contra PDAS no tiende a 0 con dt a β fijo: β=200: 6.5e-3…9.5e-3; β=1000: 1.2e-3…2.7e-3; β=5000: 2.5e-4 (dt=5e-4)…2.6e-3 (dt=4e-3);
  PDAS (vs solución cerrada): 3.8e-5.

## 2. E1 Experimento gemelo (`exp_01_gemelo/`, `exp_01_gemelo.py`)

Tabla (`summary_main.json`, `tablas/e1_recovery.tex`; N=64 salvo última fila; `J(q≡5)=4.2198`; `‖q_ref−5‖` y `κ‖q̇_ref‖²` en el archivo):

| κ | J | T | κ‖q̇‖² | J(q_ref)=κ‖q̇_ref‖² | ρ/ρ0 | ‖q−q_ref‖_L²/‖q_ref−5‖_L² | ‖q−q_ref‖_∞ | coherente |
|---|---|---|---|---|---|---|---|---|
| 1e-2 | 5.56e-3 | 2.37e-3 | 3.19e-3 | 2.81e-2 | 7.7e-8 | 0.678 | 0.627 | sí |
| 1e-3 | 9.51e-4 | 1.09e-4 | 8.43e-4 | 2.81e-3 | 8.7e-7 | 0.537 | 0.471 | sí |
| 1e-4 | 1.32e-4 | 2.80e-5 | 1.04e-4 | 2.81e-4 | 9.8e-7 | 0.514 | 0.470 | sí |
| 1e-5 | 2.32e-5 | 3.59e-6 | 1.96e-5 | 2.81e-5 | **3.6e-3** (no alcanzó 1e-6) | 0.246 | 0.237 | sí |
| 1e-3 (N=128) | 9.51e-4 | 1.09e-4 | 8.43e-4 | 2.81e-3 | 9.0e-7 | 0.537 | 0.471 | sí |

* "Coherente" = `T ≤ κ‖q̇_ref‖²` y `‖q̇_κ‖ ≤ ‖q̇_ref‖` (‖q̇_ref‖=1.675; ‖q̇_κ‖ = 0.565, 0.918, 1.018, 1.399): **se cumple en todos los casos**.
* Los dos solvers coinciden (`summary_solvers.json`, `tablas/e1_solvers.tex`): ‖Δq‖_∞ = 1.7e-6, 1.1e-6, 2.8e-6 (κ=1e-2,1e-3,1e-4), 1.3e-6 (N=128); **κ=1e-5: 1.2e-2** (ninguno llegó a 1e-6;
  SPG 1500 gradientes con ρ/ρ0=1.2e-2, L-BFGS-B 1077 gradientes con 3.6e-3). Recursos (estado+adjunto, solver ganador): 113, 455, 1371, 2153 (N=64), 427 (N=128).
* N=64 y N=128 dan el mismo control (‖Δq‖_∞ = 9.8e-7 L-BFGS-B, 7.0e-7 SPG) y el mismo J (κ=1e-3).
* **T → 0 pero q no se recupera**: T/‖u1‖² ≈ 5e-9…3e-6 (masa 736.6); error relativo en L² de q de 0.68 (κ=1e-2) a 0.25 (κ=1e-5); el máximo de q recuperado es 5.10, 5.27, 5.28 (κ=1e-2…1e-4) frente a 5.645 de q_ref (mínimos 4.58, 4.40, 4.32 vs 4.04).
* **Diagnóstico espectral** (`gn_spectrum.{csv,json}`, `tablas/e1_gn_modes.tex`, `figuras/e1_gn_spectrum.pdf`): hessiano de T en q_ref en la métrica K (primeros 30 modos seno K-ortonormales, 60 gradientes; N=64):
  μ_1=153.4, μ_2=2.41e-2, μ_3=1.80e-4, μ_4=4.22e-5, μ_5=2.31e-7, μ_6=1.29e-7, … hasta 1.3e-11 (k=30). Número de modos con μ_k > 2κ: 2 (κ=1e-2, 1e-3, 1e-4; μ_3=1.8e-4 queda apenas debajo de 2κ=2e-4), 4 (κ=1e-5).
  Es decir: el dato fija esencialmente 1–2 modos de q (el primero, el "promedio" con peso, con una constante 6 órdenes mayor que el resto); el decaimiento es súper-exponencial.
  La mejora del error de recuperación solo aparece cuando κ baja a 1e-5 (4 modos resueltos).
* Figuras: `figuras/e1_controls.pdf` (q óptimo por κ vs q_ref, N=64), `figuras/e1_history.pdf` (J, T, ρ vs resoluciones, κ=1e-3, ambos solvers).

## 3. E2 Objetivos no alcanzables y κ (`exp_02_kappa/`, `exp_02_kappa.py`; N=64, presupuesto 400)

(a) `u1 = u[q≡7](ζ)` (`tablas/e2_a.tex`, `summary.json`): T/‖u1‖² decrece de 1.19e-5 (κ=0.1) a 1.27e-7 (κ=1e-5); T de 8.75e-3 a 9.32e-5; ‖q̇‖² de 10.4 a 33.3; máx q = 8.00 (κ ≥ 1e-2; cota M activa),
7.95, 7.79, 7.52, 7.39, 7.49; q(0)=5 siempre (min q = 5.00). Se alcanzó ρ ≤ 1e-6ρ0 hasta κ=3e-4; κ=1e-4: ρ/ρ0=1.9e-5; κ=1e-5: 4.0e-4 y los solvers difieren 1.2 en sup
(SPG estancado, ρ/ρ0=0.71; L-BFGS-B J=4.26e-4 vs SPG 1.26e-3). Curva L: `figuras/e2_lcurve.pdf`; controles: `figuras/e2_controls_a.pdf`.
(b) `u1 = 0.9 u_sc(0.9 x)` (`tablas/e2_b.tex`): **T satura**: 12.3 (κ=0.1, T/‖u1‖²=1.67e-2), 11.6, 11.1, 11.0, 10.9, 10.8 (κ=3e-4…), hasta 10.78 (κ=1e-5, 1.46e-2) mientras ‖q̇‖² crece de 6.95 a 502: el objetivo no es alcanzable
con q ∈ [4,8] (el control termina bang-bang entre las cotas: máx q = 8.00 y mín q = 4.00 desde κ=1e-2; `figuras/e2_controls_b.pdf`). Solvers coinciden a ≤ 1.4e-6 hasta κ=1e-3; κ=3e-4: 9.4e-4, 1e-4: 0.24 (ρ/ρ0=2.6e-3),
1e-5: 4.4e-3 (ρ/ρ0=0.11).

## 4. E3 Restricciones activas (`exp_03_restricciones/`, `exp_03_restricciones.py`)

* **Exploración** (`exploracion.json`, `exploracion_a.json`, `exploracion_b.json`, `exploracion_b_spg_not_converged.json`; N=64). (a) q≡9, caja [4,8]: con κ=1e-3, 1e-2, 1e-4 el contacto con M ocupa [0.05,4.95], [0.1,4.9], [0.05,4.95] (capas de 1–2 celdas, no resueltas);
  se eligió κ=3e-2 (primer valor con capas ≥ 3 celdas): contacto [0.15,4.85]. (b) Ninguno de los casos sugeridos activa las dos cotas: `q_osc` con A=3,4 y κ=1e-3,1e-2,1e-1 solo activa la cota inferior m
  (A=5 excluido: `q_osc(3ζ/4)=0`); caja [4.5,5.5] con q_ref y κ=1e-3,1e-2,1e-1: solo m (17 nodos) o ninguna; cajas [4.7,5.3] y [4.8,5.2] con κ=1e-3: solo m; q_ref con excursión doble `5+2(q_ref−5)` en [4.5,5.5]: solo m.
  **Sí da ambas: caja [4.7,5.3], objetivo `u[q_ref]`, κ=1e-4** (M: [0.2,0.9]; m: [1.55,4.9]). La exploración del grupo (b) usa L-BFGS-B porque SPG-H1 se estanca.
* **Caso (a)** (N=128, κ=3e-2; `solve_a_N128.*`, `summary.json`, `tablas/e3_contact.tex`, `figuras/e3_case_a.pdf`): J=52.935, T=47.297, ρ=6.7e-7; solvers difieren 2.2e-6; contacto con M en [0.150,4.850] (95 nodos); multiplicador λ ≥ 0 en el contacto (λ ∈ [12.9,16.6]), sin violaciones de signo (0.0);
  g = G/κ ∈ [310, 332] ≥ 0 en el contacto; PDAS en Φ(q*): 3 iteraciones. |q̇| de la celda justo fuera del contacto: 1.63 (izq), 2.67 (der); cota teórica ‖g‖_∞,inactivo·Δ = 19.7 (cociente 0.08, 0.14).
* **Caso (b)** (N=128, caja [4.7,5.3], κ=1e-4, objetivo q_ref; `solve_b_N128.*`, `tablas/e3_contact.tex`, `tablas/e3_interior_integral.tex`, `figuras/e3_case_b.pdf`): J=1.7784e-3, T=1.529e-3, ρ=3.3e-9 (L-BFGS-B, 193 gradientes; SPG no convergió: ρ/ρ0=1.16 tras 800, J=2.33e-3;
  ‖q_SPG−q_LBFGSB‖_∞=0.34). Contactos: M en [0.20,0.90] (15 nodos, g ∈ [7.1,14.8] ≥ 0, λ ∈ [0.16,0.71]) y m en [1.55,4.90] (68 nodos, g ∈ [−75,−7.7] ≤ 0, λ ∈ [−3.69,−0.095]); signos correctos (violación 0.0).
  |q̇| justo fuera del contacto: M: 0.37 (izq), 0.19 (der); m: 0.29, 1.14. Intervalo interior inactivo [0.90,1.55] (entre M y m): ∫g dz = **0.0837** (∫|g| = 2.63, es decir 3.2 %): "se anula" solo aproximadamente (error discreto/de convergencia, no se comprobó su decrecimiento con Δ en (b)). PDAS: 8 iteraciones.
* **Refinamiento del caso (a)** (N=64, SPG-H1, nz=4nc; `tablas/e3_refinement.tex`, `summary.json`): |q̇| una celda fuera del contacto (izq/der) — κ=3e-2: nc=100: 1.63/2.67; 200: 5.41/6.49; 400: 3.38/0.62 (cota ‖g‖Δ: 19.7, 11.6, 6.5);
  κ=1e-2: 2.79/4.32; 12.3/13.9; 6.31/8.29 (cota 49.9, 30.1, 17.4). **No decrece monótonamente**: está cuantizado por la posición del punto de contacto dentro de la celda y es consistente con la cota O(Δ) (cociente 0.06–0.56), pero no se observa convergencia a 0 con esta resolución (|q̇|_max en la capa: 39–48 (κ=3e-2) y 57–78 (κ=1e-2)).
  El intervalo de contacto converge: [0.150,4.850] → [0.125,4.875] → [0.125,4.863] (κ=3e-2). J_h: 52.935, 52.734, 52.688. No hay intervalos inactivos interiores en (a), por lo que ∫g sobre intervalos interiores no aplica.

## 5. E4 Haz gaussiano (`exp_04_fisico/`, `exp_04_fisico.py`)

* **Exploración** (`exploracion.json`, `exploracion_nu*.csv`, `seleccion.json`; N=64, resolución verificada a N=128 con N×2 y nz×2): primera raíz de `w(ζ)=w(0)` con q≡5 y sensibilidad `(w(ζ;q=7)−w(ζ;q=4.2))/w(0)`:
  ν=200: a*=4.858, w(ζ)=2.1027/2.1213/2.1630 (q=4.2/5/7), sensibilidad 0.0284; ν=50: a*=2.733, 2.0775/2.1213/2.2130, 0.0639; **ν=20: a*=1.9916, 2.0509/2.1213/2.2609, 0.0990** (3.5× la de ν=200).
  Resolución en N=128, nz=400 (ν=200/50/20): dN = 1.2e-15/8.5e-16/9.5e-16, dnz = 2.5e-9/6.9e-10/3.7e-10. Regla de selección (ν<200 solo si gana ≥1.5×): **ν=20, a=1.9916** (w0=3; ancho RMS inicial 2.1213, masa 56.1).
* **Resultados** (N=128, bc fijo, `summary.json`, `tablas/e4_targets.tex`; `T_rel = T/‖u1‖²`; "sin control" = q≡5; fase libre = `min_φ‖u−e^{iφ}u1‖²/‖u1‖²`):

  | objetivo | κ | w sin ctrl | w ctrl | w objetivo | pico sin ctrl / ctrl / objetivo | T_rel sin ctrl → ctrl | fase libre (ctrl) | L¹ intensidad (ctrl) | q ∈ |
  |---|---|---|---|---|---|---|---|---|---|
  | +3 % ancho | 1e-3 | 2.1213 | 2.1413 | 2.1850 | 5.176 / 5.109 / 4.879 | 7.31e-4 → 4.87e-4 | 4.82e-4 | 2.80e-2 | [4.00, 5.76] |
  | +3 % ancho | 1e-4 | 2.1213 | 2.1445 | 2.1850 | 5.176 / 5.071 / 4.879 | 7.31e-4 → 4.06e-4 | 4.03e-4 | 2.29e-2 | [4.00, 7.08] |
  | −3 % ancho | 1e-3 | 2.1213 | 2.1076 | 2.0577 | 5.176 / 5.216 / 5.501 | 7.76e-4 → 5.97e-4 | 5.90e-4 | 3.35e-2 | [4.51, 5.84] |
  | −3 % ancho | 1e-4 | 2.1213 | 2.1025 | 2.0577 | 5.176 / 5.251 / 5.501 | 7.76e-4 → 5.13e-4 | 5.08e-4 | 2.84e-2 | [4.06, 7.04] |
  | +10 % ancho | 1e-3 | 2.1213 | 2.1598 | 2.3335 | 5.176 / 5.061 / 4.277 | 7.52e-3 → 5.92e-3 | 5.84e-3 | 1.07e-1 | [4.00, 6.75] |
  | +10 % ancho | 1e-4 | 2.1213 | 2.1619 | 2.3335 | 5.176 / 5.026 / 4.277 | 7.52e-3 → 5.61e-3 | 5.53e-3 | 1.02e-1 | [4.00, 8.00] |

  (la medida de fase libre sin control es 7.30e-4, 7.75e-4, 7.51e-3 respectivamente.) El control mueve el ancho en la dirección correcta pero solo cubre ~18–36 % del cambio pedido (+0.9 %/+1.1 % de +3 %; −0.7 %/−0.9 % de −3 %; +1.8 %/+1.9 % de +10 %) y reduce T_rel un 20–45 %.
  **La medida insensible a la fase global es prácticamente igual a T_rel (diferencias ≤ 1.5 %)**: la fase global no explica el residuo (el desajuste es espacial: perfil/curvatura de fase); no respalda la sospecha de que el control actúe solo "sobre la fase" a ν=20.
  Para el +10 % el objetivo es claramente inalcanzable (w ctrl 2.16 vs 2.33). Solvers: coinciden (≤ 5e-6) salvo +3 %/κ=1e-4 (0.47; ganó L-BFGS-B). ρ/ρ0 ≤ 3.5e-6 en todos.
* Figuras: `figuras/e4_controls.pdf`, `figuras/e4_width.pdf` (w(z) con y sin control, objetivo marcado en z=ζ), `figuras/e4_profiles.pdf` (cortes y=0 de |u|² y diferencias con el objetivo).

## 6. E5 Convergencia (`exp_05_convergencia/`, `exp_05_convergencia.py`)

* (i) Estado vs N (`part_i.json`, `tablas/e5_state_N.tex`, `figuras/e5_state_N.pdf`; referencia N=256, nz=400, q_ref): vórtice (ν=200) N=32: 5.4e-4, N=64: 3.9e-9, N=128: 1.6e-14; gaussiano de E4 (ν=20, a=1.9916): 1.3e-3, 1.7e-8, 8.8e-16 (convergencia espectral). (La convergencia en nz está en §1, órdenes ≈4.)
* (ii) Consistencia del gradiente vs nz (`part_ii.json`, `tablas/e5_gradient_nz.tex`, `figuras/e5_gradient_nz.pdf`; N=64, nc=25, κ=0; FD = Richardson de diferencias centradas ε=1e-3, 2e-3): error relativo adjunto vs FD de J_h: 2.4e-7 (nz=100), 1.2e-7 (200), 1.1e-8 (400), 8.3e-10 (800);
  órdenes observados 1.08, 3.36, 3.77 (llega a ~4 en el régimen asintótico; nz=100 es preasintótico). La FD simple (ε=1e-3) difiere de la de Richardson en 1.3e-6, por eso se usó Richardson.
* (iii) Control óptimo vs (N,nz,nc) (`part_iii.json`, `tablas/e5_configs.tex`; problema E1 κ=1e-3, SPG-H1, ρ ≤ 1e-6ρ0 en todos; referencia = (64,800,200)):
  J* = 9.514160e-4 para (64,400,100), (128,400,100), (64,800,100) (idénticos a 9 cifras) y 9.514258e-4 para la referencia; ‖q*−q*_ref‖_∞ = 3.24e-4, 3.25e-4, 3.25e-4 (nc=100), 1.27e-3 (nc=50, nz=400 y 200), 4.89e-3 (nc=25); norma K: 1.65e-2 (nc=100), 3.69e-2 (50), 7.58e-2 (25).
  La diferencia en J*, 9.8e-9 a 7.2e-8 (≤ 7.6e-5 relativo), y en q* depende **solo de nc**; N y nz no influyen (≤1e-9 en J*). (El objetivo se genera con la misma discretización en cada caso.)
* (iv) Tamaño de la caja (`part_iv_state.json`, `iv_R*.json`, `tablas/e5_box.tex`; mismo Δx=0.625: N=64,96,128 para R=20,30,40; referencia R=40; u(ζ) comparada en [−20,20)²):
  dif. relativa de u(ζ) (q≡5): R=20: 2.46e-2, R=30: 7.9e-4; de T(q≡5): 1.21e-1 (R=20; T=4.2198), 6.6e-3 (R=30; 3.7897) vs 3.7647 (R=40); J* de E1: 9.5142e-4, 9.1508e-4, 9.1200e-4 (dif. relativa 4.3e-2, 3.4e-3); ‖q*−q*_R40‖_∞ = 9.2e-3, 7.7e-4. Es decir: el efecto de las imágenes periódicas es visible a R=20 (porcentual) y cae a décimas de % a R=30.
* (v) Independencia de malla (`part_v.json`, `tablas/e5_mesh_independence.tex`, `figuras/e5_mesh_independence.pdf`; E2(b) κ=1e-2, N=64, nz=800, objetivo ρ ≤ 1e-3ρ0, presupuesto 300 gradientes; gradientes necesarios para nc=25/50/100/200):
  L-BFGS-B: 48/49/52/89 (casi independiente de nc); SPG-H1: no llega (300, ρ/ρ0=0.64) / 222 / no llega (300, 4.6e-2) / 288; PG-L² Armijo: 262/286/300*/300* (*no llega: ρ/ρ0 = 2.8e-2 y 0.59);
  FBSM-Armijo: no llega en ningún nc (ρ/ρ0 = 1.3, 0.90, 0.46, 0.44 tras 300). Resoluciones de EDP totales: L-BFGS-B 95/97/103/177, SPG 710/520/702/656, PG-L² 786/857/898/898, FBSM-Armijo ~904. Solo L-BFGS-B muestra un comportamiento claramente (casi) independiente de malla;
  los demás no alcanzan el criterio o lo hacen cerca del presupuesto, por lo que esta tabla **no demuestra independencia de malla del método H¹** (el FBSM y el SPG son lentos por mal condicionamiento, no por la malla).

## 7. E6 Comparación de métodos (`exp_06_metodos/`, `exp_06_metodos.py`; N=64, presupuesto 600 gradientes)

`summary.json`, `tablas/e6_methods.tex`, `figuras/e6_J.pdf`, `figuras/e6_rho.pdf`. Problema A = E2(b) κ=1e-2; B = E1 κ=1e-3.

| Problema | método | J final | J−J_min | ρ/ρ0 | resoluciones (estado+adjunto) | subidas de J | |
|---|---|---|---|---|---|---|---|
| A | FBSM η=1 | 192.145 | 181 | 4.9 | 600+600 | 300 | diverge (2-ciclo) |
| A | FBSM η=0.1 | 16.188 | 4.6 | 1.05 | 600+600 | 299 | no monótono, no converge |
| A | FBSM-Armijo | 11.58902 | 3.0e-5 | 1.0e-2 | 1203+600 | 0 | monótono, lento |
| A | SPG-H¹ | 11.58899 | 0 | 3.4e-8 | 401+305 | 50 | converge, no monótono |
| A | L-BFGS-B | 11.58899 | 1.4e-14 | 1.6e-6 | 85+86 | 0 | converge |
| A | PG-L² Armijo | 11.58899 | 1.0e-9 | 6.5e-5 | 1198+600 | 0 | lento |
| B | FBSM η=1 | 152.74 | 153 | 4.0 | 600+600 | 300 | diverge |
| B | FBSM η=0.1 | 14.955 | 15.0 | 0.75 | 600+600 | 150 | no converge |
| B | FBSM-Armijo | 5.867e-3 | 4.9e-3 | 0.755 | 1209+600 | 0 | monótono, muy lento |
| B | SPG-H¹ | 9.514160e-4 | 2.1e-14 | 7.8e-7 | 265+175 | 43 | converge |
| B | L-BFGS-B | 9.514160e-4 | 0 | 8.7e-7 | 227+228 | 0 | converge |
| B | PG-L² Armijo | 2.815e-3 | 1.9e-3 | 0.76 | 1200+600 | 0 | muy lento |

* Los controles finales de SPG y L-BFGS-B coinciden (A: 1.4e-6 en sup; B: 1.1e-6); PG-L² en A: 5.4e-5; FBSM-Armijo en A: 4.4e-3; en B los demás difieren 0.33 (FBSM-Armijo) y 0.28 (PG-L²) del mejor.
* **Armijo con arranque en caliente vs simple** (problema B, 100 iteraciones; `summary.json: warm_vs_plain`): misma J (9.820052e-3) y 100 gradientes; simple: 1211 estados (12.1 por gradiente); en caliente: 209 estados (2.1 por gradiente).
* Monotonía: solo FBSM-Armijo, PG-L² y L-BFGS-B son monótonos; SPG-H¹ sube en 43–50 iteraciones (no monótono por diseño); FBSM con η fijo sube J en 25–50 % de las iteraciones.

## 8. E7s Barrido puro vs κ (`exp_07_barrido/`, `exp_07_barrido.py`; problema E2(b), N=64, 60 iteraciones de `fbsm_relajado(η=1)`)

`summary.json`, `tablas/e7_sweep.tex`, `figuras/e7_rho.pdf`. κ pedidos {10,…,1e-3} más {30,100,300,1000} agregados:

| κ | convergió (ρ ≤ 1e-6ρ0) | factor de contracción (últimas ≤10 its sobre el piso) | factor×2κ | subidas de J (de 59) | η Armijo mediano |
|---|---|---|---|---|---|
| 1000 | sí (6 it.) | 0.0642 | 128.5 | 0 | 1 |
| 300 | sí (10 it.) | 0.2158 | 129.5 | 0 | 1 |
| 100 | sí (33 it.) | 0.6567 | 131.3 | 1 | 1 |
| 30 | no | 1.000 (2-ciclo) | 60 | 31 | 0.5 |
| 10 | no | 1.000 | 20 | 30 | 0.25 |
| 3 | no | 1.000 | 6 | 30 | 0.0625 |
| 1 | no | 1.000 | 2 | 30 | 0.0312 |
| 0.3 | no | 1.000 | 0.6 | 30 | 0.0156 |
| 0.1 | no | 1.000 | 0.2 | 30 | 0.0156 |
| 0.03 | no | 1.000 | 0.06 | 30 | 0.0156 |
| 0.01 | no | 1.000 | 0.02 | 30 | 0.0312 |
| 0.001 | no | 1.000 | 0.002 | 30 | 0.0625 |

* El factor de contracción observado es ≈ μ_max/(2κ) con μ_max ≈ 129–131 (producto constante en los tres κ donde converge), consistente con la teoría lineal (el barrido es una iteración de Richardson con paso 1/(2κ) en la métrica K; converge si κ > μ_max/2 ≈ 65) y con μ_1=153 de E1 (otro problema). Por debajo del umbral ρ entra en un 2-ciclo (ρ_60/ρ_0 entre 4.0 y 20 según κ) y J sube la mitad de las iteraciones.
* El η mediano aceptado por Armijo simple (arranque en 1, retroceso por mitades) es 1 para κ ≥ 100 y baja a 1/64–1/32 (≈ 0.016–0.06) para κ ≤ 1 (los valores del η mediano se calculan solo con iteraciones con ρ > 1e-5ρ0).

## 9. E8 Extremo libre (`exp_08_libre/`, `exp_08_libre.py`; N=64, presupuesto 400)

`summary.json`, `tablas/e8_free_end.tex`, `tablas/e8_end_slope.tex`, `figuras/e8_controls.pdf`.

| problema | κ | extremo | J | T | q(ζ) | |q̇(ζ)| |
|---|---|---|---|---|---|---|
| E1 | 1e-3 | libre | 2.6765e-4 | 4.694e-5 | 4.387 | 7.42e-3 |
| E1 | 1e-3 | fijo | 9.5142e-4 | 1.0859e-4 | 5 | — |
| E2(a) | 1e-2 | libre | 4.9436e-2 | 9.910e-3 | 7.092 | 1.054e-2 |
| E2(a) | 1e-2 | fijo | 1.0868e-1 | 3.745e-3 | 5 | — |
| E2(a) | 1e-3 | libre | 7.0521e-3 | 1.043e-3 | 6.695 | 1.112e-2 |
| E2(a) | 1e-3 | fijo | 1.3486e-2 | 2.377e-3 | 5 | — |

* Liberar el extremo reduce J (E1 κ=1e-3: ×0.28; E2(a): ×0.45 para κ=1e-2 y ×0.52 para κ=1e-3). El seguimiento T también baja con extremo libre (E1: 4.69e-5 vs 1.09e-4; E2(a) κ=1e-3: 1.04e-3 vs 2.38e-3), salvo E2(a) κ=1e-2 donde es mayor (9.91e-3 libre vs 3.75e-3 fijo: el libre gasta menos en regularización). Valores fijos: de `exp_01_gemelo` y `exp_02_kappa`.
* Condición natural: |q̇(ζ)| (diferencia hacia atrás en la última celda) vs Δ|g(ζ)|/2 (`tablas/e8_end_slope.tex`): E1 κ=1e-3: nc=100: 7.416e-3 vs 7.469e-3 (cociente 0.993); nc=200: 3.723e-3 vs 3.736e-3 (0.996); E2(a) κ=1e-2: nc=100: 1.054e-2 vs 1.067e-2 (0.987); 200: 5.301e-3 vs 5.335e-3 (0.994); 400: 2.659e-3 vs 2.668e-3 (0.997).
  Decrece como Δ (se divide por 2 al duplicar nc) y coincide con Δ|g(ζ)|/2 a < 1.3 %. (nc>100 con SPG-H¹ y presupuesto 400.)

## 10. Tiempos reales y recursos

Máquina de 4 núcleos, 1 hilo por proceso, hasta 4 procesos en paralelo (con algo de sobresuscripción). Campaña completa (E0 ampliado + E1–E8, incluyendo exploraciones y re-corridas por correcciones): ≈ 2 h 20 min de reloj.
Suma de los tiempos de los solvers guardados (núcleo-minutos, con sobresuscripción de CPU; campo `wall_s`/`time_s` de los json): E1 59, E2 54, E3 34 (+exploración), E4 80, E5 101, E6 59, E7s 34, E8 17; E0 ≈ 2 min.
Coste por gradiente (nz=400): 0.41 s (N=64), 1.3 s (N=128), 7.4 s (N=256).

## 11. Qué no quedó como se pidió

* Presupuestos menores a los pedidos en E2, E4, E8 (ver §0). Varios casos no alcanzan `ρ ≤ 1e-6ρ0` (marcados).
* E3(b): el caso con ambas cotas es una caja angosta [4.7,5.3] (con q_ref, κ=1e-4); no hay caso con `q_osc` y caja [4,8]. La verificación de que `∫g → 0` con Δ (b) y de que |q̇| → 0 con Δ (a) **no se logró con claridad** (ver §4).
* E5(v) no muestra independencia de malla salvo para L-BFGS-B.
* E4: la hipótesis "el control actúa sobre todo sobre la fase" no se confirma con las medidas pedidas (fase libre ≈ T_rel).

---

# Fase 3 (ronda 2 de revisión)

Scripts nuevos o modificados: `exp_09_regularidad.py`, `exp_10_continuacion.py`, `exp_01_gemelo.py` (espectro GN), `exp_07_barrido.py`, `exp_00_verificacion.py`,
`exp_02_kappa.py`, `exp_05_convergencia.py` (parte vi), `parametros_optimizadores.py`, `tests/test_stiffness_phi.py`, `tests/test_gradient.py`. Todas las rutas relativas a `articulo/resultados/`.

## F3.1 E9 Evidencia de regularidad (`exp_09_regularidad/`; `tablas/e9_*.tex`; `figuras/e9_qdot_contacto.pdf`)

N=64, nz=4·nc, nc=100, 200, 400. Caso (a): `u1=u[q≡9]`, κ=3e-2, caja [4,8] (soluciones de `exp_03_restricciones/refine_a_k3e-02_nc*.npz`, SPG-H¹).
Caso (b): caja [4.7,5.3], objetivo q_ref, κ=1e-4, L-BFGS-B con arranque de la malla anterior interpolada (nc=100 arranca de la solución N=128 de E3), rtol 1e-9, presupuesto 800
(`b_nc*.{json,npz}`). Control de las soluciones (`solver_report.json`): caso (a) ρ (absoluto) = 7.6e-7, 8.5e-8, 2.8e-7 y ‖gradiente nodal proyectado‖_∞ = 3.3e-6, 4.5e-7, 1.4e-6 (nc=100,200,400);
caso (b) ρ = 3.3e-9, 1.6e-10, 4.2e-9 y ‖grad. proyectado‖_∞ = 2.3e-9, 3.5e-10, 2.6e-9; L-BFGS-B paró por `ftol` (nc=100, 13 gradientes: arrancó ya estacionario, ρ/ρ0=1; nc=200, 60 gradientes, ρ/ρ0=7.6e-7)
y por `ABNORMAL` de la búsqueda lineal en nc=400 (93 gradientes, ρ/ρ0=6.2e-5 respecto del arranque; absoluto 4.2e-9).

**(a) C¹ en el contacto** (`part_a.json`, `tablas/e9_contacto_C1.tex`): ajuste lineal por mínimos cuadrados de las pendientes por celda sobre las 3 celdas inactivas adyacentes a cada extremo;
(i) cruce por cero del ajuste en celdas respecto del nodo de contacto, (ii) |q̇| extrapolado al nodo de contacto (entre paréntesis: cociente con max|q̇|).

| caso | extremo | nc=100: x0 / \|q̇\| | nc=200: x0 / \|q̇\| | nc=400: x0 / \|q̇\| |
|---|---|---|---|---|
| (a) M izq. | z≈0.15 | −0.44 / 8.39 (0.21) | +0.11 / 0.934 (0.021) | +0.30 / 1.26 (0.026) |
| (a) M der. | z≈4.85 | +0.38 / 6.81 (0.17) | −0.28 / 2.28 (0.051) | +0.34 / 1.33 (0.028) |
| (b) M izq. | z=0.20 | −0.02 / 1.33e-2 | −0.006 / 2.16e-3 | +0.007 / 1.34e-3 |
| (b) M der. | z=0.90 | −0.17 / 5.00e-2 | −0.15 / 2.47e-2 | −0.25 / 2.13e-2 |
| (b) m izq. | z≈1.55 | +0.47 / 0.145 | −0.40 / 7.38e-2 | +0.19 / 1.79e-2 |
| (b) m der. | z≈4.9 | n/a (menos de 3 celdas hasta el borde de Dirichlet) | +0.39 / 0.720 | −0.19 / 0.175 |

* Los 17 extremos disponibles tienen cruce por cero en **[−0.44, +0.47] celdas** (≤ 0.5 en todos): el ajuste de q̇ se anula dentro de una celda del primer nodo de contacto, para las tres mallas y los dos casos.
* |q̇| extrapolado: caso (b) decrece con nc en 5 de 6 extremos (p. ej. M izq.: 1.3e-2 → 2.2e-3 → 1.3e-3; m izq.: 0.145 → 0.074 → 0.018; m der.: 0.72 → 0.175), el extremo M der. baja lento (5.0e-2 → 2.5e-2 → 2.1e-2).
  Caso (a): cae de 8.4/6.8 (nc=100) a 0.93/2.3 (nc=200) y 1.26/1.33 (nc=400): **no decrece monótonamente de 200 a 400** (0.93 → 1.26 izquierda). Como en la capa q̈ = −g ≈ −310 (‖g‖Δ = 15.5, 7.8, 3.9 para nc=100, 200, 400),
  un valor extrapolado ≈ |q̈|·|x0|·Δ es lo que da una q̇ continua con el punto de contacto continuo dentro de la celda; los valores observados (1.3 vs 3.9·0.3 = 1.2 en nc=400) son compatibles con eso, pero con tres mallas y capas de pocas celdas **no es una demostración de O(Δ)** en (a); en (b) la evidencia es más clara.
  El ajuste lineal tiene residuo grande en (a) a nc=100 (1.1: la capa tiene 3 celdas) y 2e-2 a nc=400.
* Figura `figuras/e9_qdot_contacto.pdf`: pendientes por celda en ±0.5 en z (±10 celdas de nc=100) alrededor del primer nodo de contacto: caso (a) (cota M, izquierda) y caso (b) (cota m, derecha), tres mallas y recta de ajuste.

**(b) ∫g en el intervalo inactivo interior del caso (b)** (M → m; `part_b.json`, `tablas/e9_int_g.tex`; Simpson por celda, la misma cuadratura que la carga):

| nc | intervalo | ∫g dz | ∫\|g\| dz | cota Δ(\|g_izq\|+\|g_der\|) | \|∫g\|/cota |
|---|---|---|---|---|---|
| 100 | [0.900, 1.550] | +0.0837 | 2.634 | 0.741 | 0.11 |
| 200 | [0.900, 1.575] | −0.1000 | 2.816 | 0.378 | 0.27 |
| 400 | [0.900, 1.562] | −0.0038 | 2.715 | 0.186 | 0.020 |

  (g en los extremos: +7.08/−7.74, +7.05/−8.06, +7.05/−7.87.) |∫g| queda por debajo de la cota de resolución en las tres mallas, pero cambia de signo y no decrece monótonamente (0.084, 0.100, 0.004); con nc=400 es el 0.14 % de ∫|g|.
  La cota que uso es la suma Δ(|g_l|+|g_r|), el doble de lo que sería con un solo extremo: por eso el cociente 0.27 de nc=200 no es "ruido de resolución" estricto; con el criterio de un solo extremo (Δ|g|≈0.20) el cociente sería 0.5.

**(c) Condición natural con extremo libre** (`part_c.json`, `tablas/e9_extremo_libre.tex`): q̇(ζ) extrapolado con SOLO las 4 celdas anteriores a la última (celdas nc−5…nc−2; ajuste lineal y cuadrático; sin usar g ni la última celda).
Soluciones de E8 (nc=100, 200; SPG-H¹/producción) y, nuevas, nc=400 libre del gemelo y las soluciones con extremo fijo en nc=200, 400 (L-BFGS-B con arranque interpolado; `c1_*`, `c2_*`):

| problema | extremo | nc=100 lin / cuad | nc=200 lin / cuad | nc=400 lin / cuad | max\|q̇\| |
|---|---|---|---|---|---|
| gemelo κ=1e-3 | libre | −1.27e-3 / +3.5e-5 | −3.13e-4 / +6.0e-6 | −7.75e-5 / +1.2e-6 | 0.32–0.33 |
| gemelo κ=1e-3 | fijo | +1.083 / +1.084 | +1.084 / +1.084 | +1.084 / +1.084 | 1.06–1.08 |
| objetivo (a) κ=1e-2 | libre | −3.18e-3 / +5.5e-5 | −7.89e-4 / +1.1e-5 | −1.96e-4 / +2.5e-6 | 2.50–2.54 |
| objetivo (a) κ=1e-2 | fijo | −2.973 / −2.990 | −2.985 / −2.990 | −2.989 / −2.990 | 2.93–2.98 |

  Libre: el valor extrapolado cae con razón ≈ 4.0 (lineal) y ≈ 5–6 (cuadrático) al duplicar nc, es 0.4–0.001 % de max|q̇|. Fijo: tiende a una constante no nula (+1.084 y −2.990), del orden de max|q̇|: **el test discrimina**.
  (La concordancia 0.99 de E8 con Δ|g(ζ)|/2 queda como verificación de la condición discreta; esta es la evidencia independiente.)

## F3.2 Espectro de Gauss–Newton del gemelo (`exp_01_gemelo/gn_spectrum.{json,csv}`, `tablas/e1_gn_modes.tex`, `figuras/e1_gn_spectrum.pdf`)

Hessiano de T en q_ref, métrica K, restringido a los 30 primeros modos seno (K-ortonormales; por lo tanto son valores de Ritz de esa base, cotas inferiores de los autovalores del operador completo salvo los primeros).
Productos hessiano-vector por diferencias centradas del gradiente adjunto con ε = 1e-3, 5e-4, 2.5e-4 (todas las estimaciones en `mu_by_eps`); Richardson R1 (1e-3, 5e-4) y R2 (5e-4, 2.5e-4); **fiable** = R1 y R2 coinciden dentro del 10 % para todo k' ≤ k;
piso de redondeo estimado (discrepancia R1–R2 en la cola) 3.1e-16. Resultado: **15 autovalores fiables** (k=1…15; R1 y R2 coinciden a 3e-11 (k=1) … 1e-2 (k=15); k ≥ 16 discrepan 22–240 %).
μ (R2): 153.39, 2.412e-2, 1.796e-4, 4.135e-5, 1.978e-7, 1.077e-7, 2.182e-9, 4.548e-10, 1.389e-10, 5.40e-12, 3.24e-12, 4.79e-13, 8.3e-14, 3.8e-14, 6.2e-15.
Comparación con ε=2e-3 sin Richardson (publicado en v1; `mu_old_eps2e-3`): μ₁…μ₃ iguales, μ₄ 4.22e-5 vs 4.14e-5, μ₅ 2.31e-7 vs 1.98e-7, μ₇ 1.19e-8 vs 2.18e-9, μ₁₀ 1.83e-9 vs 5.4e-12: la cola publicada estaba sobreestimada 1–3 órdenes, como señaló la revisión.
Conteo de modos con μ_k > 2κ (fiables): 2 para κ=1e-2, 1e-3, 1e-4 y 4 para κ=1e-5 (sin cambios). **μ_k/(2κ)**: κ=1e-4: 7.7e5, 120.6, **0.898**, 0.207 (caso frontera: μ₃ = 0.90·2κ); κ=1e-5: 7.7e6, 1206, 8.98, 2.07; κ=1e-3: 7.7e4, 12.06, 0.090, 0.021; κ=1e-2: 7.7e3, 1.206, 0.0090, 0.0020.

## F3.3 E7s Barrido puro, umbral (`exp_07_barrido/summary.json`, `tablas/e7_sweep.tex`)

κ = 80, 65, 50 con hasta 400 iteraciones (y Armijo simple y con arranque en caliente, 60 iteraciones cada uno). Claves nuevas en `summary.json`: `n_iterations`, `eta_median_plain`, `eta_median_warm`, `eta_min_warm`, `J_warm_last`, `warm_n_state`, `plain_n_state`.
* κ=80: **converge** (ρ ≤ 1e-6ρ0 en 72 iteraciones; ρ final 9e-12; 1 subida de J en 399 actualizaciones); factor de contracción observado 0.8239, factor×2κ = 131.8.
* κ=65: **no converge** en 400 iteraciones (2-ciclo: ρ_400/ρ_0 = 13.1; 213 subidas de J en 399); factor×2κ = 130.0 (contracción ≈ 1.000).
* κ=50: no converge (ρ_400/ρ_0 = 22.1; 205 subidas); contracción 1.000.
* Umbral observado: **entre 65 y 80**, coherente con μ_max/2 ≈ 65.9 (μ_max ≈ 131.8 del producto factor×2κ en κ=80, 100, 300, 1000: 131.8, 131.3, 129.5, 128.5).
* Mediana de η aceptado (iteraciones con ρ > 1e-5ρ0): Armijo simple y con arranque en caliente **coinciden en todos los κ** (κ=1000…100: 1; κ=80: 1; κ=65: 0.75; κ=50: 0.5; κ=30: 0.5; κ=10: 0.25; κ=3: 0.0625; κ=1: 0.03125; κ=0.3: 0.0156); la diferencia entre variantes está solo en el costo (estados por gradiente: p. ej. κ=100: 109 estados en 60 gradientes con arranque en caliente).

## F3.4 E10 Continuación en κ del gemelo (`exp_10_continuacion/summary.json`, `tablas/e10_continuacion.tex`, `figuras/e10_controles.pdf`)

N=64, nz=400, nc=100, bc fijo, L-BFGS-B; κ=1e-4 es la solución guardada de E1 (SPG, 512 gradientes), cada κ posterior arranca del anterior (hasta 1500 gradientes):

| κ | J | T | T/‖u1‖² | ‖q̇‖ (q_ref: 1.675) | e_rel | ‖q−q_ref‖_∞ | ρ/ρ0 (vs arranque) | ‖grad proy.‖_∞ | gradientes | parada |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e-4 | 1.317e-4 | 2.80e-5 | 3.8e-8 | 1.018 | 0.514 | 0.470 | 9.8e-7 | 1.4e-10 | 512 | (E1) |
| 1e-5 | 2.316e-5 | 3.59e-6 | 4.9e-9 | 1.399 | 0.246 | 0.237 | 2.2e-3 | 3.8e-9 | 1035 | ftol |
| 1e-6 | 2.662e-6 | 4.37e-8 | 5.9e-11 | 1.618 | 0.112 | 0.108 | 4.8e-3 | 1.8e-9 | 1461 | ftol |
| 1e-7 | 2.720e-7 | 1.65e-9 | 2.3e-12 | 1.644 | 0.074 | 0.081 | 0.24 | 1.4e-8 | 1502 | presupuesto (1500) |

El error relativo baja 0.51 → 0.25 → 0.11 → 0.074 con T → 1.7e-9 y ‖q̇‖ → 1.64 (cerca de ‖q̇_ref‖=1.675): el dato sí contiene la información a costa de κ→0. κ=1e-5 y 1e-6 pararon por `ftol` de L-BFGS-B (no por el criterio ρ; ρ/ρ0 relativo al arranque 2e-3 y 5e-3);
κ=1e-7 agotó el presupuesto y no está converged (la norma del gradiente proyectado, 1.4e-8, es absoluta; J ya casi estacionaria). Los números de κ=1e-5 coinciden con los de E1 (J=2.3163e-5, e_rel=0.246).

## F3.5 Tests nuevos (`tests/test_stiffness_phi.py`, `tests/test_gradient.py`): **54 passed en 33 s**

(i) `Φ(q)` = solución lineal `K_FF p = b/κ − K_FD q_D` (carga `b` del código, rigidez ensamblada elemento a elemento), κ=1e4, cotas inactivas, ambos `bc`, tolerancia 1e-12; (ii) `sobolev_gradient` contra `solve` denso, ambos `bc`;
(iii) las dos copias de la rigidez (`grid.py`, `obstacle.py`: matvec, banda completa, banda de los nodos libres por `bc`, seminorma) contra el ensamblado denso; (iv) en `test_gradient_vs_finite_differences` el umbral 1e-6 está justificado en el docstring (error medido 3.3e-8 para todas las combinaciones, margen ~30×) y se agregó
`test_gradient_rough_control` (q rugoso, saltos ~0.5 entre nodos): error medido 2.2e-4 (fijo) y 3.1e-4 (libre), tolerancia documentada 1e-3. **Comprobé que las dos mutaciones matan a los tests nuevos**: paso `1/κ` en `phi_step` → fallan los 2 tests de (i); esquina de rigidez 1/Δ → 2/Δ en `grid.py` → fallan (ii) free y (iii) free y fixed.

## F3.6 Salidas chicas

* **T0** (`exp_02_kappa/summary.json` (clave nueva `T0`, `T0_rel` en cada fila), `T0.json`, `log.txt`): T(q≡5) = **397.37999** (objetivo (a), T0/‖u1‖² = 0.5395) y **14.85626** (objetivo (b), 0.020168); ‖u1‖² = 736.6176.
* **Error de J_h vs nz** (`exp_00_verificacion/J_vs_nz.json`, log): q = interpolante P1 de q_ref en nc=25, objetivo u[q≡5](ζ) a nz=3200, κ=0, N=128; error relativo de J_h respecto de nz=3200: nz=100: 1.28e-4; 200: 8.0e-6; 400: **5.0e-7**; 800: 3.1e-8; 1600: 1.9e-9 (orden 4).
  (Es otro control y otro objetivo que los de la observación del revisor: nz=400 da 5e-7 aquí.)
* **Ancho RMS del haz gaussiano de E4 (ν=20, a=1.9916) vs R** (`exp_05_convergencia/part_vi.json`, log; N=64, 96, 128 con Δx=0.625): w_RMS(ζ) = 2.0508629 (q=4.2), 2.1213221 (q=5), 2.2609319 (q=7), **idénticos a ≤ 2.2e-8 relativo entre R=20, 30, 40** (picos: 5.563132, 5.175775, 4.485847, diferencias ≤ 5e-8).
* **Parámetros de los optimizadores**: `resultados/parametros_optimizadores.json` y apartado en el README.

## F3.7 Lo que no quedó / reservas

* E9(a): la evidencia de O(Δ) del extrapolado en el caso (a) no es concluyente (ver arriba); en (b) sí es consistente con C¹. No se probó con mallas más finas que nc=400 ni con capas más gruesas (κ mayor).
* E9(b): ∫g cambia de signo; solo se puede afirmar |∫g| < cota de resolución en las tres mallas.
* E10: κ=1e-7 no terminó por criterio de convergencia (presupuesto); κ=1e-5, 1e-6 pararon por `ftol` de L-BFGS-B, con ρ/ρ0 relativo al arranque de 2e-3 y 5e-3.
* P2: los autovalores son valores de Ritz en 30 modos seno; la regla de fiabilidad pedida (acuerdo R1–R2) controla la truncación de las diferencias finitas y el redondeo, no la truncación de la base.
* No se repitieron E1–E8 con R=40 (no pedido).

---

# Fase 4 (cierre)

* **μ_max directo** (`exp_07_barrido/mu_max.json`, `exp_07b_mumax.py`): iteración de potencias sobre `K_FF⁻¹[∇T(q+εv)−∇T(q−εv)]/(2ε)` (ε=1e-3, v normalizado en K) en el control al que converge el barrido (problema A, N=64):
  κ=80: **μ_max = 131.81** (4 iteraciones, cambio relativo final 4.4e-10), umbral μ_max/2 = 65.90, producto observado 2κc = 131.82, contracción predicha μ_max/(2κ) = 0.8238 (observada 0.8239);
  κ=100: **μ_max = 131.34** (4 it., 6.3e-10), μ_max/2 = 65.67, 2κc observado = 131.34, predicha 0.6567 (observada 0.6567). Es decir, el hessiano de T da el mismo valor que la contracción observada y el umbral lineal 65.7–65.9 queda entre los κ=65 (no converge) y 80 (converge) de F3.3.
* **Ventanas de ajuste** (`exp_09_regularidad/part_a_ventanas.json`; máx |cruce por cero| en celdas sobre los extremos que entran; n = extremos disponibles; “—” = ninguno disponible):

  | ventana | caso (a) nc=100 / 200 / 400 | caso (b) nc=100 / 200 / 400 |
  |---|---|---|
  | 3 celdas | 0.44 (2) / 0.28 (2) / 0.34 (2) | 0.47 (3) / 0.40 (4) / 0.25 (4) |
  | 4 celdas | — / 0.21 (2) / 0.35 (2) | 0.64 (3) / 0.38 (4) / 0.27 (4) |
  | 5 celdas | — / 0.11 (2) / 0.36 (2) | 0.92 (2) / 0.33 (3) / 0.29 (4) |
  | 6 celdas | — / — / 0.38 (2) | 1.34 (2) / 0.32 (3) / 0.32 (4) |

  (se excluyen las ventanas que llegan al borde de Dirichlet o a otro conjunto de contacto). En nc=200 y 400 el cruce queda ≤ 0.40 celdas en todas las ventanas y casos; en (b) nc=100 se supera 0.5 con ventanas de 4–6 celdas (0.64, 0.92, 1.34: la capa tiene pocas celdas y la ventana incluye el tramo curvo).
  Sensibilidad de la prueba en el caso (a), gΔ/2 en el nodo inactivo vecino al contacto (izq./der.): nc=100: 8.43/7.94; nc=200: 4.24/3.98; nc=400: 2.09/1.94. Comparado con el |q̇| extrapolado de F3.1 (8.39/6.81; 0.93/2.28; 1.26/1.33):
  a nc=100 el valor extrapolado es ≈ gΔ/2 (la prueba no distingue una q̇ continua de un salto de ese tamaño) y a nc=200 y 400 queda por debajo de gΔ/2 (0.2–0.6 veces).
* **Tiempos sin carga** (`resultados/tiempos_sin_carga.json`; Xeon 2.10 GHz, 4 núcleos lógicos, python 3.13.18, numpy 2.5.3, scipy 1.18.1; 1 hilo; mediana de 5 tras 1 de calentamiento; carga al empezar 0.64): costo+gradiente N=64: **0.390 s**
  (estado solo 0.236 s); N=128: **1.524 s** (estado solo 0.906 s; las 5 repeticiones van de 1.43 a 1.74 s).
* **Símbolo del multiplicador**: el eje de las figuras `e3_case_{a,b}.pdf` ahora dice ϑ/Δ; `tablas/e3_*.tex` y `exp_03_restricciones/summary.json` no cambiaron (verificado con md5).
* **Verificación final**: pytest 54 passed (34.7 s); `run_all.py --quick --skip-tests --jobs 4`: 12/12 OK, 394 s.
