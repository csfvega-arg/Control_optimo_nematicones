# Herramientas independientes del Grupo 2 (programador revisor)

Implementación PROPIA del estado, del adjunto y del test de Taylor para el sistema
Schrödinger–elíptico de nematicones, escrita sin consultar `articulo/` (ni `codigo/` ni
`codigo_original/`). Solo usa las ecuaciones del brief y numpy/scipy/matplotlib. Sirve para
contrastar los números (J, q, gradiente) que publique el Grupo 1.

Convenciones: ⟨f,g⟩ = Re ∫ conj(f) g.
Estado: `i u_z + ½∇²u + 2uθ = 0`, `(−ν∇² + q(z))θ = |u|²`, `u(0)=u₀`.
J(q) = ‖u(ζ)−u₁‖² + κ∫q̇², con q(0), q(ζ) fijos y m ≤ q ≤ M.
Adjunto: `p_z = (i/2)∇²p + 2iθp − 2uy`, `(−ν∇²+q)y = 2 Im(conj(u)p)`, `p(ζ)=u(ζ)−u₁`;
`D[‖u(ζ)−u₁‖²](δq) = −2∫⟨y,θ⟩δq dz`; gradiente L² = `−2⟨y,θ⟩ − 2κq̈`.

## Archivos

| archivo | qué hace |
|---|---|
| `nematicon_ref.py` | Módulo: pseudoespectral 2D periódico, estado, adjunto, `J`, `grad_J_nodal`, `grad_J_L2`, controles (función / nodal lineal o spline cúbico / pares `(z,q)` arbitrarios), presets gaussianos. Dos integradores (ver abajo). |
| `test_taylor.py` | Batería de verificación (28 comprobaciones). `python3 test_taylor.py` (≈18 s) o `pytest -q test_taylor.py` (también corre bajo pytest vía `test_all`). |
| `solver_independiente.py` | L-BFGS-B sobre q nodal con el gradiente discreto. Casos `checkgrad`, `recuperacion`, `caja`. |
| `contrastar.py` | CLI: evalúa J(q) para un `q(z)` externo (csv/npy) y devuelve J, término terminal, penalización, masas. |
| `salidas/` | Salidas de todo lo anterior (txt, csv, png, `u1_recuperacion.npy`). |

## Discretización (documentada también en la cabecera de `nematicon_ref.py`)

* Espacial: FFT en N×N, dominio periódico `[−L/2, L/2)²`; integrales = suma·dx·dy. Elíptico: `θ̂ = ρ̂/(νσ+q)`.
* Longitudinal, dos esquemas (`Cfg.scheme`):
  * `rk4`: Runge–Kutta 4 con factor integrante (orden 4). El adjunto avanza con paso `h/sub` y el estado con `h/(2·sub)` (se guarda en todos los pasos; así el adjunto tiene el estado en los puntos medios de RK4 sin interpolar). `h = ζ/nz`.
  * `strang`: split-step de Strang (orden 2) con flujo no lineal exacto (`u→u·e^{2iθh}`, θ con q en el punto medio) y **flujo no lineal adjunto exacto** (con `r = e^{−2iθs}p` resulta `y` constante y `r(s)=r(0)−2s·v·y`). Conserva ∫|u|² a precisión de máquina. Paso estado = paso adjunto = `h/sub`.
  Los dos esquemas comparten solo la FFT y la malla; son independientes entre sí.
* Control `q`: nodal con `nz+1` valores; interpolación `linear` (la que usa el optimizador; penalización κΣΔq²/h **exacta**) o `cubic` (spline not-a-knot; q̇ por Simpson fino). También `callable` o pares `(z,q)` arbitrarios (para `contrastar.py`).
* `grad_J_nodal` = derivada del J **discreto** respecto de los valores nodales: `−2Φᵀ(w∘G)` (Simpson + cadena exacta de la interpolación) + derivada exacta de la penalización. Es el adjunto *continuo* discretizado, no el adjunto discreto exacto del integrador: difiere del gradiente del J discreto en O((h/sub)^p), p=4 (rk4), p=2 (strang). `grad_J_L2` = gradiente nodal / pesos trapezoidales ≈ `−2G − 2κq̈` en nodos interiores.

## Resultados verificados (`python3 test_taylor.py`: 28/28 PASS, 17 s; salida completa en `salidas/test_taylor_salida.txt`)

Problema de prueba: N=32, L=14, ν=0.8, ζ=2, nz=100, sub=2, q(z)=1.2+0.4cos(1.7z)+0.15sin(0.9z+0.3), δq(z)=sin(πz/ζ)(1+0.5cos2.3z), u₀ y u₁ gaussianos asimétricos con fase (`u0_ref`, `u1_ref`), κ=0.05.

**Gradiente (adjunto de la derivación del líder) vs. diferencias finitas centradas (5 puntos, e=1e-3):**

| esquema | κ | dJ dif. fin. | dJ adjunto | err. rel. |
|---|---|---|---|---|
| rk4 | 0 | −1.776337930 | −1.776337932 | 1.3e-09 |
| rk4 | 0.05 | −1.754059631 | −1.754059633 | 1.4e-09 |
| strang (sub=8) | 0 | −1.776337153 | −1.776336579 | 3.2e-07 |
| strang (sub=8) | 0.05 | −1.754058853 | −1.754058280 | 3.3e-07 |

Con control nodal (gradiente del J discreto · δq nodal vs. dif. fin. del J discreto): rk4/lineal 1.4e-10, rk4/cúbica 3.2e-10, strang/lineal 6.4e-07, strang/cúbica 3.3e-07.
`grad_L2` (lineal) vs `−2G−2κq̈` analítica en nodos interiores: 1.0e-04 relativo (O(h²) por q afín a trozos).

**Test de Taylor** (rk4, ε=2^−k; residuo |J(q+εδq)−J(q)−εJ'(q)[δq]|):

```
 kappa=0                         kappa=0.05
 eps        resid     orden      eps        resid     orden
 0.500000  2.204e-01    -        0.500000  2.491e-01    -
 0.250000  6.097e-02   1.85      0.250000  6.814e-02   1.87
 0.125000  1.608e-02   1.92      0.125000  1.788e-02   1.93
 0.062500  4.134e-03   1.96      0.062500  4.583e-03   1.96
 0.031250  1.048e-03   1.98      0.031250  1.160e-03   1.98
 0.015625  2.639e-04   1.99      0.015625  2.919e-04   1.99
 0.007812  6.621e-05   1.99      0.007812  7.322e-05   2.00
 0.003906  1.658e-05   2.00      0.003906  1.833e-05   2.00
 0.001953  4.150e-06   2.00      0.001953  4.587e-06   2.00
 0.000977  1.038e-06   2.00      0.000977  1.147e-06   2.00
```

**Controles negativos (κ=0): FALLAN como debe ser** (error relativo O(1), residuo de Taylor de orden 1):

| variante | dJ adjunto | err. rel. vs FD | orden Taylor |
|---|---|---|---|
| correcta (derivación del líder) | −1.776337932 | 1.3e-09 | 2.00 |
| `re` (Re en vez de Im) | −37.898404111 | 2.0e+01 | 1.00 |
| AMOP 38 (`2θp−2uy`, `y=−2Re`) | +0.377782493 | 1.2e+00 | 1.00 |
| AMOP 43 (`2θp+2uy`, `y=−2Re`) | +6.481865894 | 4.7e+00 | 1.00 |

Figura log-log: `salidas/taylor_loglog.png`.

**Conclusión sobre la derivación del líder: mi implementación independiente la CONFIRMA** (no hay contradicción), con dos integradores distintos y 2D (el chequeo previo era 1D).

**Convergencia temporal** (N=32, sub=2, vs. referencia rk4 nz=320; nz = intervalos de control):

```
rk4     nz   h      |u-uref|_L2  |J-Jref|   |dJ-dJref|        strang  |u-uref|_L2  |J-Jref|   |dJ-dJref|
        10  0.200   4.73e-06    6.20e-06    1.10e-05                  2.94e-03    3.88e-03    2.14e-03
        20  0.100   2.98e-07    3.90e-07    7.66e-07                  7.35e-04    9.71e-04    5.39e-04
        40  0.050   1.87e-08    2.44e-08    5.09e-08                  1.84e-04    2.43e-04    1.35e-04
        80  0.025   1.16e-09    1.52e-09    3.27e-09                  4.59e-05    6.07e-05    3.38e-05
orden:  u: 3.99, 4.00, 4.00 ; dJ: 3.84, 3.91, 3.96             u: 2.00 ; dJ: 1.99, 2.00, 2.00
```
Solución exacta (u₀ constante en x, `u=u₀exp(2i|u₀|²∫dz/q)`): rk4 errores 3.4e-04, 2.2e-05, 1.4e-06 (orden 3.99); strang 3.3e-05, 8.1e-06, 2.0e-06 (orden 2.00).

**Convergencia espacial** (L=14, nz=40, rk4, vs. N=128): N=16: |u−u_ref| 3.9e-02; N=32: 4.1e-06 (error en J 1.8e-07, en dJ 2.2e-07); N=64: 1.8e-10 (J 6.7e-12, dJ 3.2e-13). Convergencia espectral. Nota: con N=32 el error espacial absoluto en J/dJ es ~1e-7; los tests adjunto-vs-FD usan la misma malla y no dependen de él.

**Conservación de ∫|u|²:** deriva relativa máxima 5.1e-12 (rk4), 8.4e-15 (strang).

**Coincidencia RK4-IF vs Strang** (nz=100; rk4 sub=2 como referencia; error en G(z) relativo a max|G|):

| strang sub | \|J−J_rk4\| | max\|G−G_rk4\|/max\|G\| | \|dJ−dJ_rk4\|/\|dJ\| |
|---|---|---|---|
| 2 | 3.9e-05 | 1.3e-05 | 1.2e-05 |
| 4 | 9.7e-06 | 3.3e-06 | 3.1e-06 |
| 8 | 2.4e-06 | 8.3e-07 | 7.7e-07 |
| 16 | 6.1e-07 | 2.1e-07 | 1.9e-07 |

Las diferencias caen ×4 al duplicar `sub` (orden 2 de Strang). Con el q recuperado (caso `recuperacion`, N=48, nz=200) `contrastar.py --esquema ambos` da |J_rk4−J_strang| = 3.8e-11 (strang con sub=8).

### `solver_independiente.py` (N=48, L=14, ζ=2, nz=200, sub=2, rk4, interpolación lineal)

* **`checkgrad`** (scipy `check_grad`, nz=12, N=16, κ=0.05, q rugoso con semilla fija; `salidas/solver_salida_checkgrad.txt`): el error relativo gradiente-adjunto vs FD del J discreto baja al subir `sub`: rk4/cúbica 2.8e-3 → 2.3e-4 → 1.5e-5 (sub=2,4,8: orden ~4); rk4/lineal 7.1e-5 → 5.1e-6 → 2.6e-6 (piso = error de la FD adelantada ε=1e-6); strang/lineal 2.0e-4 → 5.1e-5 → 1.3e-5 (sub=8,16,32: orden 2). Es decir, el gradiente discreto coincide con el del J discreto salvo el error de truncamiento temporal esperado; con control suave (tests de arriba) 1e-10…1e-9.
* **`recuperacion`**: q_target = recta (1.0027→1.4027) + bulto gaussiano (A=0.7, z₀=1, w=0.3), máx 1.9025; u₁ generado con malla temporal doble y q_target exacto. Arranque: recta, J_term = 0.349, ‖q−q_t‖_L2 = 0.508. Continuación en κ:

```
 kappa   iter  J_ini      J_fin      term_fin   pen        ||q-qt||_L2  max|q-qt|
 1e-02   300   3.5007e-01 4.5852e-03 4.9250e-04 4.093e-03  2.2899e-01   3.388e-01   (tocó maxiter)
 1e-03   202   9.0177e-04 6.8973e-04 1.6140e-04 5.283e-04  1.7566e-01   2.623e-01
 1e-04   156   2.1423e-04 1.0661e-04 1.2708e-05 9.391e-05  9.7502e-02   1.494e-01
 1e-05   136   2.2098e-05 1.2904e-05 7.9248e-07 1.211e-05  5.6639e-02   8.212e-02
```
  El término terminal → ~0 al bajar κ (3.5e-1 → 7.9e-7), y ‖q−q_target‖ decrece (0.51 → 0.057), pero q NO se recupera exactamente: el problema inverso es mal condicionado (q_t da J_term=1.2e-10, es un error de discretización del objetivo; el máximo recuperado es 1.82 vs. 1.90). ~8 min en 1 hilo (4 valores de κ; con N=32, nz=100 ~1.5 min).
* **`caja` (cota ACTIVA)**: mismo objetivo, M=1.45 < máx q_target=1.90, m=0.5, κ=0.02. L-BFGS-B, malla nz=100 y nz=200:

```
 nz   J*            terminal     penal.      contacto (q=M)      violación KKT   g en contacto
 100  1.24119664e-02 3.181493e-03 9.2305e-03  59/101 nodos, z∈[0.60,1.76] (medida ~1.18)  6.6e-08   en [-1.9e-3, -3.3e-4]
 200  1.24095942e-02 3.180274e-03 9.2293e-03  116/201 nodos, z∈[0.61,1.76] (medida ~1.16) 8.4e-08   en [-9.5e-4, -6.1e-4]
```
  q* alcanza exactamente M=1.45 en un intervalo de medida ~1.16–1.18; min q*=1.0027 (= q(0), no activa m). Gradiente ≤0 en el contacto (multiplicador ≥0, es decir J querría subir q) y ≈0 (<1e-7) fuera: KKT satisfecho. **q̇ en el borde del contacto ≈ 0**: perfil de q̇ antes del contacto (nz=200) +0.121, +0.098, +0.074, +0.051, +0.027, +0.004, 0.000 (q̈≈−2.3 finito: q* es C¹ con q̈ con salto, como dicta la teoría); la pendiente del último intervalo libre es 3.9e-2 → 3.8e-3 (izq) y 1.1e-2 → 2.3e-3 (der) al duplicar la malla, siempre menor que |q̈|h (cocientes 0.83/0.31 y 0.16/0.13). Frente a max|q̇|=1.55, es 2.5e-3 / 1.5e-3. (La pendiente discreta es cuantizada por dónde cae el borde en la malla: solo se puede afirmar |q̇_borde| ≲ |q̈|h.) Salidas: `salidas/q_caja.csv`, `solver_salida_caja.txt`.

### `contrastar.py`

Ejemplo (`salidas/contrastar_ejemplo_salida.txt`): con el q recuperado y el u₁ guardado reproduce los valores del solver: término terminal 7.92476e-07 (solver 7.9248e-07), penalización 1.2111e-05, ∫|u(ζ)|²=7.0685834706=∫|u₀|².
Salidas: J, término terminal, κ∫q̇² con la regla elegida y con las dos alternativas (lineal exacta / spline Simpson) para detectar diferencias de convención, masa, aviso de cotas violadas, `--refinar` (nz×2, N×2) y `--json`.

## Limitaciones

* Dominio **periódico**: el código del artículo debe usar la misma convención (o L suficientemente grande para que el campo decaiga) para que los números sean comparables; las gaussianas de los presets decaen a ~1e-9 en el borde con L=14.
* Resolución: N=32 da errores ~1e-7 en J; para contrastar a 1e-9 usar N≥64. Con campos más estrechos o más intensos (autoenfoque) hay que subir N y bajar `h`; mirar la «cola espectral» de T4.
* RK4-IF: el paso interno h/(2·sub) debe resolver la fase no lineal (h_int·2‖θ‖_∞ ≲ 2.5 por estabilidad de RK4); Strang es orden 2 (usar `sub≥8`).
* El estado se almacena completo (2·sub·nz+1 campos complejos): N=64, nz=400, sub=2 ≈ 160 MB; N=128 ≈ 630 MB. Para mallas mayores habría que usar checkpointing (no implementado).
* El gradiente es el del adjunto continuo discretizado, no el adjunto discreto exacto: no es exactamente el gradiente del J discreto (error O((h/sub)^p)); L-BFGS-B lo tolera (terminó en todos los casos, el de κ=1e-2 en `recuperacion` por `maxiter`).
* Los controles negativos solo existen con `scheme='rk4'`.
* El caso de borde libre (q(ζ) libre, término 2κq̇(ζ)δq(ζ)) NO está implementado; solo q(0), q(ζ) fijos.
* `recuperacion` es un problema inverso mal condicionado: no esperar recuperar q_target punto a punto.

## Qué contrastar cuando llegue `articulo/codigo`

1. **Mismas convenciones**: signo y factor de la ecuación (`½∇²`, `2uθ`), `ν`, dominio periódico/L, definición de J (¿‖·‖² sin ½?, κ∫q̇² con regla de integración), q(0), q(ζ) fijos.
2. **Estado**: con q(z) y u₀ dados (`contrastar.py`), comparar J, ‖u(ζ)−u₁‖² y ∫|u(ζ)|² (conservación). Discrepancias ~1e-7 pueden ser solo resolución: usar `--refinar`.
3. **Adjunto/gradiente**: correr su gradiente sobre el q de `test_taylor.py` (q_fun, δq) y comparar la derivada direccional con −1.754059631 (κ=0.05) y −1.776337930 (κ=0) para N=32, nz=100 (dif. finitas de 5 puntos); verificar orden de Taylor ≈ 2. Si su gradiente coincide con AMOP 38/43 o con la variante `re` (valores en la tabla de controles negativos), el adjunto está mal.
4. **J reportado y q reportado**: `contrastar.py q.csv ...` y comparar el J publicado con los tres valores (regla propia / lineal exacta / spline).
5. **Cotas activas**: comprobar si su q* satisface KKT (g≤0 en M, g≥0 en m, ≈0 fuera) y q̇≈0 en el borde del contacto; contrastar con el caso `caja` de `solver_independiente.py` (mismos parámetros).
6. **κ→0**: J_term → ~0 y ‖q−q_target‖ decreciente, como en `recuperacion`; ver si sus tablas muestran el mismo comportamiento (y qué hacen con la mala condición).
7. **Convergencia**: sus órdenes en h y N frente a los de este README (4 y espectral para rk4-IF; 2 para Strang).
