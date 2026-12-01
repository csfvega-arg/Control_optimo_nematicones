# Hallazgos iniciales (revisión previa al inicio del trabajo de los grupos)

Estos son los resultados de una revisión preliminar del paper publicado en AMOP, del borrador y de los notebooks de Colab. **Hay que verificarlos de manera independiente; no se dan por ciertos.**

Notación: ⟨f,g⟩ = Re ∫ f̄ g (producto interno real de L²(ℝ²)). El estado satisface
`i u_z + ½∇²u + 2uθ = 0`, `(−ν∇² + q)θ = |u|²`, `u(0) = u₀`.
El funcional es `J(q) = ‖u(ζ) − u₁‖² + κ‖q̇‖²`.

## 1. El sistema adjunto de AMOP 2024 (Prop. 4 y Teo. 4) está mal

**De dónde viene el error.** En la ecuación (39a) sobra una `i`. Como B̃ en (32) ya incluye el factor `2i`, lo correcto es `∂_z v = (i/2)∇²v + B̃(v) + h`, que es coherente con (31) y (33). Las ecuaciones (40) y (41), y por lo tanto (38a), (38c), (43a), (44d) y (44f), se dedujeron a partir de (39a) tal como está escrita. Además hay una inconsistencia interna: (38a) tiene `−2uy` y (43a) tiene `+2uy`.

**Deducción.** La ecuación linealizada es `v_z = (i/2)∇²v + 2iθv + 2iuw`, con `(−ν∇²+q)w = 2Re(ūv) − θδq`. Para un operador L real y autoadjunto vale `⟨p, iLv⟩ = ⟨−iLp, v⟩`. Además `⟨p, 2iuw⟩ = ∫ w · 2Im(ūp)`. Con estas dos identidades se obtiene:

```
i p_z + ½∇²p + 2θp = −2i u y          (⇔ p_z = (i/2)∇²p + 2iθp − 2uy)
−ν∇²y + q y = 2 Im(ū p)
p(ζ) = u(ζ) − u₁
J'(q)[δq] = −2 ∫₀^ζ (⟨y,θ⟩ + κ q̈) δq dz     (con δq(0)=0; si q(ζ) es libre aparece el término de borde 2κ q̇(ζ) δq(ζ))
```

El operador que actúa sobre p es el mismo que el del estado, como corresponde a un Schrödinger conservativo con potencial real. En cambio, el término `2iθp` del paper introduce ganancia o pérdida. La condición de optimalidad conserva su forma, con `g = ⟨y,θ⟩/κ`; lo que cambia es el sistema que define a y.

**Verificación numérica.** Se comparó la derivada direccional de J calculada con el adjunto contra diferencias finitas centradas, con κ=0, en una malla 2D de 64×64 y RK4 con factor integrante. Los scripts están en `codigo_original/verificacion_gradiente/gradcheck.py`.

| Versión | J'(q)[δq] | Error relativo |
|---|---|---|
| Diferencias finitas | −6.31349534 | — |
| Adjunto corregido | −6.31349531 | 4·10⁻⁹ |
| Paper (44d)/(44f) | +7.50812050 | 2.2 |
| Paper (38a)/(38c) | +0.62957950 | 1.1 |

**Hay que avisarlo en el artículo nuevo:** una observación que diga qué ecuaciones de [AMOP 2024] deben leerse corregidas y por qué. Los resultados de existencia y regularidad no se ven afectados.

## 2. Notebooks, flecha 2 (cálculo del coestado)

`solve_p_y_from_u_theta` implementa el adjunto del paper, que es incorrecto. Además tiene un error de conjugado: como `p̃ = conj(p)`, la línea `omega_2 = 2*Re(u*conj(p̃))` calcula `2Re(u p)` y no `2Re(ū p)`. Las celdas de diagnóstico lo muestran: con `Re(u p)` el residuo es 10⁻¹², con `Re(ū p)` es 3.0.

Corrección, usando la convención del código (`i p̃_s + ½∇²p̃ = Γ̃`, `ν∇²ỹ − q̃ ỹ = Ω̃`):

```python
def omega_2(s, p_tilde):            # ν∇²y − q y = −2 Im(ū p)  →  2 Im(u p̃)
    return 2 * np.imag(u_interp(cfg.zeta - s) * p_tilde)

def gamma_2(s, p_tilde, y_tilde):   # i p_z + ½∇²p = −2θp − 2i u y  →  −2θ p̃ + 2i ū ỹ
    return (-2 * theta_interp(cfg.zeta - s) * p_tilde
            + 2j * np.conj(u_interp(cfg.zeta - s)) * y_tilde)
```

Resultado del chequeo con esta convención (`gradcheck_code_convention.py`): el código actual tiene un error relativo de 36%; la versión corregida, de 4·10⁻⁹.

Otra mejora posible: en la flecha 2, u y θ se interpolan linealmente en z entre pasos de `solve_ivp` de hasta 0.1. Usar `dense_output` o una malla común sería más preciso.

## 3. Notebooks, flecha 4 (cálculo de q): el criterio de parada corta antes de tiempo

El criterio `max|q_{n+1} − q_n| < tol`, con paso `dt`, se cumple cuando el residuo de −q″ = g ronda `tol/dt`. En el barrido del experimento 3 (tol = 10⁻⁴) el residuo final coincide con `tol/dt`:

| dt | Residuo final |
|---|---|
| 0.002 | 0.05 |
| 0.001 | 0.1 |
| 0.0005 | 0.2 |

En el baseline, la primera llamada a la flecha 4 se detiene después de una sola iteración y q casi no cambia.

**Arreglo:**
- Si la caja [m, M] no está activa, la solución exacta es `q = lift + DST(ĝ/λ²)`. El notebook ya la calcula como `q_linear_direct`.
- Si la caja está activa, usar el criterio `diff/dt < tol`, o un método exacto para el problema de obstáculo (conjunto activo primal-dual, o SOR proyectado sobre la matriz tridiagonal de diferencias finitas).

El código sí tiene bien dos cosas que en el borrador (sección Algoritmos) están mal: el factor λ_k⁻² y la cota `m` en la rama `q<m`.

## 4. Los experimentos actuales no permiten saber si el gradiente está bien

- **Experimento 1:** `u₁ = u[q≡5](ζ)` (en la celda 26 sale g≡0 exactamente). Con q(0) = q(ζ) = 5, la flecha 4 con g chico devuelve la interpolación lineal, que es 5. La convergencia hacia 5 se explica por las condiciones de borde, no por el gradiente.
- **Experimento 3:** `u₁ = u[q_recta_sen](ζ)` con q(ζ) = 7 y κ = 0.1. Al final J = 0.108, menor que J(q_recta_sen) = 0.475. Pero esa diferencia viene casi toda del término κ‖q̇‖²: una recta de 5 a 7 sola ya da 0.08.
- **Origen de `solufinal.npy`:** lo genera el notebook `evolucion_u_con_q_dado_arreglado.ipynb`, que hoy usa `q_recta_sen` con q(ζ) = 7. Hay que cuidar que el objetivo sea compatible con la condición de borde q(ζ) del experimento.

**Recomendaciones:** incluir el test de Taylor en el código y en el artículo; usar κ chico; usar objetivos generados con controles no triviales; probar casos con la caja activa; comparar con otro método (por ejemplo gradiente proyectado o L-BFGS-B sobre el funcional reducido).

## 5. Erratas del borrador (`Control_Optimo_borrador.tex`)

- **Algoritmo del problema (B):** en la rama `q[k] < m` dice `(1−α)*M`; debe ser `m`.
- **Algoritmo del problema (A):** falta el factor `λ_k⁻²` delante de `g_hat[k]`.
- **DST inversa:** la suma tiene que ser sobre `k`.
- **Lema de q̇*(b_i⁻) = 0:** al final dice `< ½ q*(b_i)`; debe ser `½ q̇*(b_i⁻)`.
- **Lema siguiente:** en la cota de Taylor, `(z'−a_i)²` debe ser `(z−a_i)²`.
- **Sección 1:** dice `g(t)`; debe ser `g(z)`.
- **Teorema 1 del borrador:** reproduce el adjunto incorrecto de AMOP; hay que corregirlo según el punto 1.
- **Nombre del método:** lo que se llama "barrier method" es en realidad una penalización cuadrática exterior. Con β·dt → ∞, el paso (B) se reduce a proyectar sobre [m, M].
- **Condiciones de borde de q:** el borrador fija q(ζ) = q_ζ, mientras que en AMOP el extremo era libre. Con el extremo libre aparece la condición natural q̇(ζ) = 0, y habría que usar una transformada coseno (DCT). Hay que decidir cuál se usa y justificarlo.
- **Notas pendientes:** quedan notas en rojo del borrador por resolver (cita para Lie-Trotter, el q(z,0) inicial, la utilidad del ítem (iv) del Teorema C1+C2, entre otras).
