# Especificación del código (la escribe el matemático del Grupo 1)

> **Nota (versión final).** Este documento es la especificación de diseño *inicial* que se entregó al programador
> antes de escribir el código. Algunos parámetros que menciona (por ejemplo cajas, resoluciones `N = 256` o
> listas de experimentos) cambiaron después. Lo vigente es lo que hace el código y lo que documentan
> `README.md`, `NOTAS_PROGRAMADOR.md`, `../resultados/RESUMEN_RESULTADOS.md` y los `params.json` de cada
> experimento.


Este documento fija **qué** tiene que calcular el paquete de `articulo/codigo/` y **cómo** se discretiza.
Es la referencia para el programador y para quien revise el código. Si algo de aquí resulta
impracticable, se anota en `articulo/codigo/NOTAS_PROGRAMADOR.md` y se avisa; no se cambia en silencio.

## 1. Problema continuo

Notación: `⟨f,g⟩ = Re ∫ conj(f) g dx` (producto interno real de L²). Dominio transversal: caja periódica
`[-R,R)²`. Variable de evolución `z ∈ [0,ζ]`.

**Estado** (`u` complejo, `θ` real):

    i u_z + ½ Δu + 2 u θ = 0          ⇔   u_z = (i/2) Δu + 2i θ u
    (−ν Δ + q(z)) θ = |u|²
    u(0) = u0

**Funcional**: `J(q) = ‖u(ζ) − u1‖²_{L²} + κ ∫₀^ζ q̇(z)² dz`.

**Controles admisibles**: `q ∈ H¹(0,ζ)`, `q(0) = q0`, `m ≤ q ≤ M`. Dos variantes de borde en `z = ζ`:
- `bc = "free"`  (la de AMOP 2024; es la variante principal del artículo): `q(ζ)` libre;
- `bc = "fixed"` (la del borrador): `q(ζ) = qζ` dado.

**Adjunto corregido** (¡no usar el de AMOP 2024 ni el de los notebooks!), `p` complejo, `y` real:

    p_z = (i/2) Δp + 2i θ p − 2 u y        ⇔   i p_z + ½ Δp + 2 θ p = −2i u y
    (−ν Δ + q(z)) y = 2 Im( conj(u) p )
    p(ζ) = u(ζ) − u1

**Derivada**: con `G(z) := ⟨y(z), θ(z)⟩ = ∫ y θ dx`,

    J'(q)[δq] = −2 ∫₀^ζ G(z) δq(z) dz + 2κ ∫₀^ζ q̇ δq̇ dz ,     δq(0) = 0  (y δq(ζ) = 0 si bc = "fixed").

La función del borrador es `g = G/κ`.

**Flecha 4 = proyección H¹.** Sea `a(p,r) = ∫ ṗ ṙ dz`. El paso "flecha 4" del borrador,
`Φ(q) = argmin_{p ∈ Q_ad} ∫ (½ ṗ² − g p) dz`, coincide con

    Φ(q) = P_{Q_ad}^{H¹}( q − (1/(2κ)) ∇_{H¹} J(q) ),

donde `∇_{H¹}J(q)` es el gradiente de Sobolev (`a(∇_{H¹}J, δq) = J'(q)[δq]`, nulo en los nodos de Dirichlet)
y `P^{H¹}` es la proyección sobre `Q_ad` en la seminorma `a(·,·)^{1/2}`. La iteración relajada del notebook,
`q ← q + η (Φ(q) − q)`, es entonces un método de gradiente proyectado en la métrica H¹, y
`d = Φ(q) − q` es dirección de descenso: `J'(q)[d] ≤ −2κ a(d,d)`.

## 2. Discretización

### 2.1 Transversal
Malla `N×N`, `x_j = −R + j·(2R/N)`, `j = 0..N−1` (periódica, sin repetir el extremo). FFT 2D.
Símbolo de `−Δ`: `σ = kx² + ky²`, `k = 2π·fftfreq(N, d=2R/N)`.
Integrales transversales: regla del rectángulo `dx² Σ` (es la consistente con la malla periódica; **no** usar
`np.trapezoid` sobre la malla sin extremo como hacía el notebook).
Elíptica: `θ̂ = F(|u|²)/(ν σ + q)`; tomar parte real al volver.

### 2.2 En z: tres mallas anidadas
- paso fino `h = ζ/nz` (avance del estado);
- paso `H = 2h` (retroceso del adjunto y nodos de cuadratura de `G`);
- malla de control: `nc` celdas de ancho `Δ = ζ/nc`, con `nz = 4·r·nc`, `r ≥ 1` entero. Nodos `Z_j = jΔ`, `j = 0..nc`.

El control discreto es **lineal a trozos (P1)** sobre la malla de control, con valores nodales `q_0..q_nc`
(`q_0 = q0` fijo; `q_nc = qζ` fijo si `bc="fixed"`). Como `q` es P1, las cotas nodales `m ≤ q_j ≤ M` equivalen
a las cotas puntuales. Los quiebres de `q` caen siempre en bordes de paso, nunca dentro de un paso RK4.

### 2.3 Estado: RK4 con factor integrante (paso fijo h)
Con `N(û, z) = F( 2i · u · θ[u, q(z)] )`, `u = F⁻¹û`, y el propagador libre de MEDIO paso `E = exp(−i σ h/4)` precalculado
(el propagador libre es `û(z+s) = exp(−i σ s/2) û(z)`; `E²` es el de paso completo):

    k1 = N(û_n, z_n)
    k2 = N(E·(û_n + (h/2) k1), z_n + h/2)
    k3 = N(E·û_n + (h/2) k2,   z_n + h/2)
    k4 = N(E²·û_n + h·E·k3,    z_n + h)
    û_{n+1} = E²·û_n + (h/6)·(E²·k1 + 2E·(k2 + k3) + k4)

Se guardan `u_n` (o `û_n`) y `θ_n` en todos los nodos finos `n = 0..nz` (hacen falta para el adjunto).
Se reemplaza el `solve_ivp` adaptativo del notebook por paso fijo a propósito: así `J_h` es una función
suave y reproducible de los valores nodales de `q`, y el adjunto no necesita interpolar en z.

### 2.4 Adjunto: RK4 con factor integrante hacia atrás (paso H = 2h)
Se integra de `z_n` a `z_{n−2}`; las etapas usan `u, θ, q` **almacenados** en `n`, `n−1`, `n−1`, `n−2`
(sin interpolación). En cada etapa `y = A_q⁻¹(2 Im(conj(u) p))` se resuelve en Fourier con el `q` de ese nodo.
El término no lineal es `M(p̂, n) = F( 2i θ_n p − 2 u_n y )`. Condición final `p(ζ) = u_nz − u1`.
En cada nodo H (`n` par) se registra `G_n = dx² Σ y θ_n`.

### 2.5 Gradiente discreto
`φ_j` = funciones sombrero de la malla de control. Se calcula
`b_j = ∫ G φ_j dz` con **Simpson compuesto por celda de control** sobre los nodos H (cada celda tiene `2r`
subintervalos H; `G φ_j` es suave dentro de cada celda). Para `r = 1`:
`b_j = (Δ/3)(G_{j−½} + G_j + G_{j+½})` en nodos interiores y `b_nc = (Δ/6)(2 G_{nc−½} + G_nc)` en el último.

`K` = matriz de rigidez P1 completa, `(nc+1)×(nc+1)`: `(1/Δ)·tridiag(−1, 2, −1)` con `1/Δ` en las dos esquinas.

    J_h(q)      = dx² Σ |u_nz − u1|² + κ · qᵀ K q
    grad_j      = ∂J_h/∂q_j ≈ −2 b_j + 2κ (K q)_j        (j en los nodos libres F)

El gradiente es "optimizar y luego discretizar": coincide con la derivada exacta de `J_h` salvo `O(h⁴)`.
Eso es lo que tiene que mostrar el test de Taylor (pendiente 2 hasta una meseta chica).

Gradiente de Sobolev: `K_FF s_F = grad_F`, `s = 0` en los nodos fijos.

### 2.6 Proyección H¹ sobre la caja (flecha 4)
Primitiva única: `project_H1(w)` = `argmin ½ (p − w)ᵀ K (p − w)` sujeto a `m ≤ p_j ≤ M` en los nodos libres y
`p = ` valores prescritos en los nodos fijos. Es un problema de obstáculo 1D (QP con matriz tridiagonal `K_FF`,
que es M-matriz).

- **Sin restricciones activas**: sistema tridiagonal (`scipy.linalg.solve_banded` / Thomas). Para `bc="fixed"`
  debe coincidir, a precisión de máquina, con la solución por DST-I usando los autovalores **discretos**
  `(4/Δ²) sin²(kπ/(2 nc))`; implementar las dos y testear que coinciden. (La fórmula del borrador usa los
  autovalores continuos `(kπ/ζ)²`: implementarla también como `solve_poisson_dst_spectral` para compararla.)
- **Con restricciones**: conjunto activo primal-dual (PDAS, Hintermüller–Ito–Kunisch 2002). Con
  `λ = f − K_FF p` (multiplicador), iterar
  `A⁺ = {λ + c (p − M) > 0}`, `A⁻ = {λ + c (p − m) < 0}`, `I` = resto; fijar `p = M` en `A⁺`, `p = m` en `A⁻`,
  resolver el tridiagonal reducido en `I`, recalcular `λ` (cero en `I`); parar cuando los conjuntos no cambian.
  Devolver también `λ`, los conjuntos activos y el número de iteraciones.
- **Comparadores para validar** (no para producción): (i) SOR proyectado o `scipy.optimize.minimize(L-BFGS-B)`
  sobre el mismo QP; (ii) el esquema del borrador: flujo de gradiente con splitting de Lie–Trotter
  (paso lineal exacto por DST + paso de penalización `β`), con criterio de parada `diff/dt < tol`.

`Φ(q) = project_H1(q − s/(2κ))`.

Soluciones cerradas del problema continuo para validar (con `g ≡ c` constante, `q0 = qζ` en el caso fijo):
- sin contacto, fijo: `q = q0 + c z (ζ − z)/2`; sin contacto, libre: `q = q0 + c (ζ z − z²/2)`;
- con contacto en `M` (c > 0 grande), fijo: `a = sqrt(2 (M − q0)/c) < ζ/2`, `q = M − c (z − a)²/2` en `[0,a]`,
  `q = M` en `[a, ζ−a]`, simétrica en `[ζ−a, ζ]`; libre: igual en `[0,a]` y `q = M` en `[a, ζ]`.
  (Análogo con `m` y `c < 0`.) En el punto de contacto `q̇ = 0` (la solución es C¹, no C²).

## 3. Optimizadores (todos sobre el mismo `J_h` y el mismo gradiente)

Todos cuentan y registran: nº de resoluciones del estado, nº de resoluciones del adjunto, historia de
`J`, del término de seguimiento, de `κ‖q̇‖²`, del residuo de estacionariedad `‖Φ(q) − q‖_K = sqrt(dᵀKd)` y de
los pasos aceptados.

1. `fbsm_relajado(q_ini, eta, n_iter)`: `q ← q + η (Φ(q) − q)` con `η` fijo. Reproduce el lazo exterior del
   notebook (`η = 0.1`) y el barrido puro (`η = 1`). Sin búsqueda lineal; registrar si `J` sube.
2. `fbsm_armijo(q_ini, sigma=1e-4, ...)`: misma dirección `d = Φ(q) − q`, con retroceso
   `η ∈ {1, ½, ¼, …}` hasta que `J(q + ηd) ≤ J(q) + σ η J'(q)[d]` (`J'(q)[d] = gradᵀd`). Descenso monótono
   garantizado. Parada: `‖d‖_K ≤ tol` o nº máximo de iteraciones.
3. `spg_H1(q_ini, ...)`: gradiente proyectado espectral (Birgin–Martínez–Raydan 2000) en la métrica K:
   `d = project_H1(q − τ s) − q`, con `τ` de Barzilai–Borwein
   `τ = (ΔqᵀKΔq)/(ΔqᵀΔgrad)` acotado en `[τ_min, τ_max]` (primer paso `τ = 1/(2κ)`), y búsqueda lineal no
   monótona (memoria 5–10).
4. `lbfgsb(q_ini, ...)`: `scipy.optimize.minimize(method="L-BFGS-B", jac=True, bounds=...)` sobre los valores
   nodales libres con el gradiente euclídeo `grad_F`.
5. (opcional) `pg_L2_armijo`: gradiente proyectado euclídeo (`P` = recorte nodal a `[m,M]`), para mostrar la
   dependencia con la malla frente a la métrica H¹.

## 4. Tests (`articulo/codigo/tests/`, ejecutables con `pytest` y también desde `run_all.py`)

| Test | Criterio |
|---|---|
| propagación libre | con el término no lineal apagado, `u0 = exp(−r²/w0²)` reproduce la solución exacta `u = (1+2iz/w0²)⁻¹ exp(−r²/(w0²(1+2iz/w0²)))` con error relativo `< 1e-10` |
| conservación de masa | `|‖u(ζ)‖²/‖u0‖² − 1| < 1e-9` con los parámetros por defecto |
| residuo elíptico | `‖(−νΔ+q)θ − |u|²‖ / ‖|u|²‖ < 1e-12` |
| orden del integrador | error de `u(ζ)` vs `nz` con pendiente ≈ 4 |
| gradiente (adjunto vs diferencias centradas de `J_h`) | error relativo `< 1e-6` en ≥ 3 direcciones aleatorias, `bc` libre y fijo, `κ = 0` y `κ > 0` |
| test de Taylor | `|J(q+εδq) − J(q) − ε grad·δq|` con pendiente en `[1.9, 2.1]` en un rango de ε |
| variantes de AMOP | el adjunto como está impreso en (44d,f) y en (38a,c) da error relativo `O(1)` (se reporta; es la tabla de la observación del artículo) |
| flecha 4, sin contacto | tridiagonal = DST discreta a `1e-12`; error contra la solución cerrada `O(Δ²)` |
| flecha 4, con contacto | residuo KKT discreto `< 1e-12`; PDAS = comparador (SOR proyectado / L-BFGS-B) a `1e-8`; error contra la solución cerrada con orden ≈ 2 |
| proyección | `project_H1` es idempotente y no expansiva en la norma K (chequeo aleatorio) |
| descenso | `fbsm_armijo` y `spg_H1` no aumentan `J` (en sentido monótono / no monótono acotado) en un problema chico |

## 5. Experimentos

Cada experimento es un script `experiments/exp_XX_nombre.py` que escribe en `articulo/resultados/exp_XX_nombre/`:
`params.json` (todos los parámetros, versión de numpy/scipy, semilla, tiempos), `log.txt`, datos en `.npz`/`.csv`,
y las tablas LaTeX que el artículo incluye con `\input` en `articulo/resultados/tablas/*.tex`.
Las figuras van en `articulo/figuras/*.pdf` (vectoriales). `run_all.py` corre tests + experimentos + figuras;
`run_all.py --quick` hace lo mismo en baja resolución (N = 64) para revisión rápida.

Parámetros físicos por defecto (los de los notebooks): `R = 20`, `ν = 200`, `ζ = 5`, `q0 = 5`, `m = 4`, `M = 8`,
`u0 = a1 (x + i y) exp(−(x²+y²)/β1²)` con `a1 = 2.5`, `β1 = 3.5` (haz con vórtice). `nz = 400`, `nc = 100`.
`N = 128` para exploración, `N = 256` para los resultados finales (si el tiempo lo permite; si no, justificar con E5).

- **E0 Verificación.** Tabla diferencias finitas vs adjunto corregido vs AMOP (44d,f) vs AMOP (38a,c);
  figura del test de Taylor; tabla de masa/residuo; validación de la flecha 4 contra las soluciones cerradas.
- **E1 Recuperación de un control conocido.** `u1 = u[q_ref](ζ)` con
  `q_ref(z) = 5 + 1.8·s(1−s)·(1.8 e^{−((s−0.28)/0.16)²} − 2.4 e^{−((s−0.68)/0.20)²})`, `s = z/ζ`
  (el `q_target` del notebook base). Arranque `q ≡ 5`, `bc = "free"` (y repetir con `bc = "fixed"`, `qζ = 5`).
  `κ ∈ {1e-2, 1e-3, 1e-4, 1e-5}`. Reportar seguimiento final, `‖q − q_ref‖_{L²}`, `‖q − q_ref‖_∞`, `J`.
- **E2 Barrido en κ.** Objetivo no alcanzable exactamente: `u1 = u[q ≡ 7](ζ)` (obliga a un salto en `z=0` que
  `q(0) = 5` prohíbe). `κ` en una grilla logarítmica (≥ 7 valores). Curva L: seguimiento vs `‖q̇‖²`; controles.
- **E3 Restricción activa.** (a) `u1 = u[q ≡ 9](ζ)` con `M = 8` (cota superior activa);
  (b) caja angosta `[4.6, 5.6]` con el `q_ref` de E1 (ambas cotas activas). Figuras: `q`, `q̇` (continuidad y
  anulación en el conjunto de contacto), multiplicador `λ` y su signo, conjuntos activos.
- **E4 Objetivos con sentido físico.** Haz gaussiano `u0 = a exp(−r²/w0²)` (parámetros a fijar tras el piloto).
  Objetivos: salida de una celda con polarización uniforme mayor (`q ≡ 7`, haz más ancho) y menor (`q ≡ 4.2`,
  haz más angosto). Reportar ancho RMS `w = (∫|x|²|u|²/∫|u|²)^{1/2}` e intensidad pico: inicial, sin control
  (`q ≡ 5`), con el control óptimo y objetivo; perfiles de `|u|²`.
- **E5 Convergencia.** (i) estado: error de `u(ζ)` vs `nz` (orden 4) y vs `N`; (ii) consistencia del gradiente
  vs `nz`; (iii) control óptimo y `J*` para `N ∈ {64,128,256}`, `nz ∈ {100,200,400,800}`, `nc ∈ {25,50,100,200}`
  contra la corrida más fina; (iv) nº de iteraciones de cada método vs `nc` (independencia de malla en H¹).
- **E6 Comparación de métodos.** En dos problemas (κ moderado y κ chico): `J − J_min` y residuo de
  estacionariedad vs nº de resoluciones de EDP para `fbsm_relajado(η=1)`, `fbsm_relajado(η=0.1)`,
  `fbsm_armijo`, `spg_H1`, `lbfgsb` (y `pg_L2_armijo` si está). Verificar el descenso monótono.
- **E7 Flecha 4 del borrador vs PDAS.** En el problema con solución cerrada: error del esquema Lie–Trotter con
  penalización en función de `dt` y `β`, nº de iteraciones, y efecto del criterio de parada original.

## 6. Estilo de las figuras
PDF vectorial, una figura por archivo, sin título dentro de la figura (el epígrafe va en LaTeX), ejes con
nombre y unidades adimensionales, tipografía serif tipo LaTeX (`mathtext.fontset = "cm"`), tamaño pensado
para `\textwidth ≈ 12 cm` (fuente ≥ 8 pt al tamaño final), paleta apta para daltónicos y **además** estilos de
línea/marcadores distintos (tiene que leerse en escala de grises). Mapas de `|u|²` con el mismo rango de color
cuando se comparan.
