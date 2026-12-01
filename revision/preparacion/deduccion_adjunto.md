# Deducción independiente del sistema adjunto y de la condición de optimalidad

Autor: matemático revisor (Grupo 2). Hecha **sin apoyarme en `HALLAZGOS_INICIALES.md`** y contrastada después con él y con una verificación numérica propia (`chequeo_adjunto_1D.py`).

## 0. Convenciones

- Producto interno **real** de L²(ℝ²;ℂ): ⟨f,g⟩ = Re ∫ f̄ g. Con él ℂ-valuado L² es un espacio de Hilbert real. Todas las adjunciones se hacen respecto de este producto: el operador δq ↦ v(ζ) es solo ℝ-lineal (w depende de Re(ūv)), por eso el adjunto **no** es el ℂ-adjunto y aparece Im(ūp).
- Estado: `i u_z + ½∇²u + 2uθ = 0`, `(−ν∇² + q)θ = |u|²`, `u(0)=u₀`, θ real. Equivalentemente `u_z = (i/2)∇²u + 2iθu`.
- L := ½∇² (real, autoadjunto). Para f,g ∈ H²: ⟨f, iLg⟩ = Re ∫ f̄ iLg = Re ∫ conj(−iLf) g = ⟨−iLf, g⟩. Del mismo modo, para φ real, ⟨f, iφg⟩ = ⟨−iφf, g⟩.

## 1. Linealización

Con δq (δq(0)=0), v = δu, w = δθ:

- `v_z = (i/2)∇²v + 2iθ v + 2i u w`, `v(0)=0`
- `(−ν∇² + q) w = 2Re(ū v) − θ δq`   (w real)

(Derivar |u|² da 2Re(ūv); derivar (−ν∇²+q)θ da (−ν∇²+q)w + δq θ.)

## 2. Adjunto

Sea p con p(ζ)=u(ζ)−u₁. Calculo d/dz ⟨p,v⟩ = ⟨p_z,v⟩ + ⟨p,v_z⟩.

1. ⟨p, (i/2)∇²v⟩ = ⟨−(i/2)∇²p, v⟩.
2. ⟨p, 2iθ v⟩ = ⟨−2iθ p, v⟩.
3. ⟨p, 2i u w⟩ = Re ∫ p̄·2iu·w = ∫ w·Re(2i p̄ u) = ∫ w·2 Im(ū p), porque Re(i a) = −Im a y Im(p̄u) = −Im(ūp).
4. Defino y por `(−ν∇²+q) y = 2 Im(ū p)`. Por autoadjunción de (−ν∇²+q) y realidad de w,y:
   ∫ w·2Im(ūp) = ∫ y (−ν∇²+q)w = ∫ y(2Re(ūv) − θδq) = ⟨2uy, v⟩ − δq ⟨y,θ⟩,
   (usé ∫ y·2Re(ūv) = Re ∫ conj(2uy) v = ⟨2uy, v⟩, pues y es real).

Sumando 1–4:

  d/dz⟨p,v⟩ = ⟨ p_z − (i/2)∇²p − 2iθ p + 2uy , v ⟩ − δq⟨y,θ⟩.

Elijo **p_z = (i/2)∇²p + 2iθ p − 2uy** (retrógrada, p(ζ)=u(ζ)−u₁). Con eso el primer término se anula y, como v(0)=0,

  ⟨u(ζ)−u₁, v(ζ)⟩ = ⟨p(ζ), v(ζ)⟩ = −∫₀^ζ ⟨y,θ⟩ δq dz.

Sistema adjunto completo:

```
i p_z + ½∇²p + 2θ p = −2i u y        (el mismo operador que el del estado)
(−ν∇² + q) y = 2 Im(ū p)
p(ζ) = u(ζ) − u₁
```

## 3. Derivada de J y condición de optimalidad

J(q) = ‖u(ζ)−u₁‖² + κ∫q̇². Entonces

  J'(q)[δq] = 2⟨u(ζ)−u₁, v(ζ)⟩ + 2κ∫q̇ δq̇ = −2∫⟨y,θ⟩δq dz + 2κ∫q̇ δq̇.

Integrando por partes: 2κ∫q̇δq̇ = 2κ[q̇ δq]₀^ζ − 2κ∫q̈ δq. Con δq(0)=0:

  J'(q)[δq] = −2∫(⟨y,θ⟩ + κ q̈) δq dz + 2κ q̇(ζ) δq(ζ).

- **Extremo fijo** q(ζ)=q_ζ (δq(ζ)=0): el término de borde desaparece. Condición necesaria (Fermat sobre el convexo cerrado Q_ad): J'(q*)[q−q*] ≥ 0 ⇔ ∫(g + q̈*)(q−q*) ≤ 0 con g := ⟨y,θ⟩/κ. Coincide con la forma (q*_optimo) del borrador.
- **Extremo libre** (como en AMOP): aparece la condición natural q̇*(ζ)=0 en la parte no activa, y la discretización adecuada es coseno (DCT), no seno.

Caso sin restricciones activas: −q̈ = g, q(0)=q₀, q(ζ)=q_ζ ⇒ coincide con el Teorema C1+C2 (i) del borrador (q̈ + g = 0).

## 4. Qué dice esto sobre AMOP 2024 (Prop. 4, Teo. 4)

Verifiqué en la imagen del PDF (p. 16) que la ecuación (39a) dice `∂z v = i( ½∇²v + B̃(v) + h )`, con **i delante de todo el paréntesis**, pero B̃ y h (ec. (32)) ya contienen el factor 2i, y (31),(33) dan `∂z v = (i/2)∇²v + B̃(v) + h`. Con la (39a) escrita, (40) sale con `−2θv` (en vez de `+2iθv`) y (41) con `−2u w`, que dan `(−ν∇²+q)y = −2Re(ūp)` y `∂z p = (i/2)∇²p + 2θp − 2uy` = (38a),(38c). Todo lo que sigue (43a,c; 44d,f) hereda el error. Además (38a) tiene `−2uy` y (43a) `+2uy` (inconsistencia interna), y (43)⇔(44) sí son coherentes entre sí.

Lo que **no** cambia: la fórmula T*(p_ζ) = −2⟨y,θ⟩ (solo cambia el sistema que define y) y la estructura de la condición de optimalidad (44g). Los argumentos de existencia/regularidad del adjunto (Schrödinger lineal retrógrado con potencial real acotado + término de acople de la misma regularidad que el del estado) se transportan al sistema correcto, pero **hay que decirlo y justificarlo brevemente** (el sistema es ahora conservativo en el término 2iθp; el acople −2uy con y=(−ν∇²+q)⁻¹(2Im(ūp)) es una perturbación de la misma clase H¹→H¹).

## 5. Consecuencias estructurales útiles para evaluar el artículo

1. **Conservación de masa**: ∫|u|² es constante en z (potencial real). Por lo tanto, para κ=0, J* ≥ (‖u₁‖ − ‖u₀‖)². Un objetivo con ‖u₁‖ ≠ ‖u₀‖ no se puede alcanzar nunca; los experimentos deben usar u₁ con la misma masa (por ejemplo u₁ = u[q_obj](ζ)) y el artículo debe decirlo.
2. **Escasa controlabilidad**: q es una función escalar de z; el objetivo vive en L²(ℝ²). En general J*>0 salvo objetivos generados por algún control. Un test de “recuperación” tiene sentido para u₁ = u[q_obj](ζ), con κ pequeño; pero q_obj puede no ser identificable (valle plano del funcional): hay que juzgar por J y ‖∇J‖, no solo por ‖q−q_obj‖.
3. **El esquema "cuatro flechas" es un gradiente preconditionado con paso fijo**. Con q_new = S(g), g = ⟨y,θ⟩/κ, y S(g) la solución de −q̈ = g con las condiciones de borde (o su proyección sobre [m,M] en la métrica H¹ si hay caja), vale
   `q_new = q − (1/(2κ)) ∇_{H¹₀} J(q)`  (extremos fijos, sin caja).
   Es decir, un paso de gradiente en la métrica H¹₀ con **paso fijo 1/(2κ)** y no hay globalización. La iteración de punto fijo q ← S(g[q]) converge solo si el paso es chico respecto de la curvatura del término terminal (κ grande), y puede divergir u oscilar para κ chico. Los experimentos con κ pequeño (los que sí son informativos) pueden requerir subrelajación q ← q + α(q_new − q) o búsqueda lineal (Armijo) sobre J. Hay que ver si el artículo (a) lo reconoce, (b) prueba o al menos observa descenso de J y (c) no afirma convergencia que no tiene.
4. **Con la caja [m,M] activa**, el punto fijo de `q ← P_box(H_dt(q))` (paso (A) con semigrupo del calor y luego proyección) **no** es la solución de la desigualdad variacional: su punto fijo depende de dt (sesgo O(dt) cerca del contacto). El paso (A)+(B) por Lie–Trotter solo es consistente cuando dt→0; la solución exacta del problema de obstáculo discreto (activo primal-dual, SOR proyectado, o proyección del H¹) no tiene ese sesgo. Cualquier tabla con caja activa debería compararse contra una solución de referencia exacta.
5. **Optimizar-luego-discretizar** (adjunto continuo discretizado) da un gradiente que difiere del gradiente exacto del J discreto en O(h^p). El test de Taylor muestra orden 2 hasta que el error de discretización lo domina; con tolerancias muy exigentes (o líneas de búsqueda muy finas) el descenso puede fallar. El artículo debe reportar el test de Taylor a la resolución usada y no solo a una resolución cómoda.

## 6. Cambio de variable para el adjunto (borrador, sec. “Coupled systems”)

Con P(z) = conj(p)(ζ−z), ỹ(z) = y(ζ−z):

```
i P_z + ½∇²P = −2θ̃ P + 2i ū ỹ      (θ̃(z) = θ(ζ−z), ũ(z)=u(ζ−z))
ν∇²ỹ − q̃ ỹ  = 2 Im(ũ P)
P(0) = conj(u(ζ)−u₁)
```
(cuenta: P_z = −conj(p_z)(ζ−z) = (i/2)∇²P + 2iθ̃P + 2 conj(ũ) ỹ.) Coincide con `HALLAZGOS §2` (Γ̃ = −2θ̃P + 2iūỹ, Ω̃ = 2Im(uP)). El borrador tal como está (Γ = 2i(θp + uy), Ω = 2Re(ūp)) es incorrecto en los dos.

## 7. Verificación numérica propia

`chequeo_adjunto_1D.py` (1D transversal, factor integrante + RK4, paso de estado h/2, adjunto h, N=256, κ=0): error relativo del adjunto derivado respecto de diferencias finitas centradas 6·10⁻⁹; AMOP (38) 1.2; AMOP (43) 14; variante con Re en lugar de Im 186. Ver `chequeo_adjunto_1D_salida.txt`. **Conclusión: la deducción de HALLAZGOS §1 queda verificada de forma independiente.**

## 8. Comparación con HALLAZGOS §1 y con la publicación (a pedido del Coordinador)

Coincidencias: mismo adjunto, mismo gradiente −2⟨y,θ⟩ (+ término de κ), mismo origen del error ((39a)), misma inconsistencia (38a) `−2uy` vs (43a) `+2uy`. Diferencias/precisiones propias:

1. **Factor κ en (44g) de AMOP.** En la p. 18, `D_qJ(q)(δq) = −2(⟨y,θ⟩ + κ d/dz q̇)(δq)` (con κ), pero la desigualdad (44g) está escrita `(⟨y,θ⟩ + d/dz q̇)(q−q*) ≤ 0`, **sin κ**. Correcto: `(⟨y,θ⟩ + κ q̈*)(q−q*) ≤ 0` (⇔ `(g + q̈*)(q−q*) ≤ 0` con g=⟨y,θ⟩/κ, que es lo que usa el borrador en (q*_optimo)). Confirmado en el PDF.
2. **Término de borde con q(ζ) libre.** J'(q)[δq] = −2∫(⟨y,θ⟩ + κq̈)δq + 2κ q̇(ζ)δq(ζ) (δq(0)=0). AMOP trabaja con q(ζ) libre y omite el término (la fórmula con `⟨q̇,δq̇⟩` sí lo contiene, pero al integrar por partes en sentido distribucional en H⁻¹×H¹ se pierde el valor de borde). Con q(ζ) fijo no aparece.
3. El adjunto es el del producto interno **real**: explica por qué aparece Im(ūp) y no Re(ūp) ni un conjugado complejo del operador; la variante con Re falla con error O(10²) (ver salida 1D).

## 9. Verificación de 1.5.1 del plan (barrido = gradiente proyectado en H¹₀ con paso 1/(2κ))

Extremos fijos. Sea q̃ := lift + (−∂²)⁻¹ g (g = ⟨y,θ⟩/κ), es decir −q̃̈ = g, q̃(0)=q₀, q̃(ζ)=q_ζ. Para δq ∈ H¹₀: ∫q̃̇ δq̇ = ∫ g δq. Luego

 J'(q)[δq] = −2κ∫gδq + 2κ∫q̇δq̇ = 2κ∫(q̇ − q̃̇)δq̇ = ⟨2κ(q − q̃), δq⟩_{H¹₀},

con ⟨a,b⟩_{H¹₀} = ∫ȧḃ. El gradiente de Riesz es G = 2κ(q−q̃) y q − G/(2κ) = q̃ (la “flecha 4” sin caja). Con caja: la solución de la VI de V(q)=∫(½q̇²−gq) en K=Q_ad es argmin_{K} ½‖q̇−q̃̇‖²_{L²} (pues ∫½q̇² − q̇q̃̇ = ∫½q̇² − gq + cte), o sea la **proyección H¹₀ de q̃ sobre K**. Por lo tanto la iteración q_{n+1} = S(g[q_n]) = P_K^{H¹}(q_n − G(q_n)/(2κ)): gradiente proyectado con paso fijo 1/(2κ). ✔ **El enunciado del plan 1.5.1 es correcto.** Observación adicional: dado que el Hessiano del término terminal en la dirección δq es de orden ‖∂_q u(ζ)‖² (no pequeño), el paso fijo 1/(2κ) es “seguro” solo si 2κ ≳ L (L= constante de Lipschitz del gradiente del término terminal en H¹₀); para κ pequeño se espera oscilación/divergencia → globalización (Armijo o subrelajación). Esto debe verse en S7.

## 10. Ítem (iv) del Teorema C¹+C² (plan 1.5.5)

Para (a_i,b_i) con a_i>0 y b_i<ζ: q̇(a_i⁺)=q̇(b_i⁻)=0 (ítem ii) y q̈=−g ⇒ ∫_{a_i}^{b_i} g = 0. Si g≡0 en el intervalo, q lineal con q̇=0 en los bordes ⇒ q constante = cota (contradice q∈(m,M) adentro). Luego g ≢ 0, con integral nula ⇒ g cambia de signo (en el sentido: toma valores >0 y <0). Para intervalos con a_i=0 (o b_i=ζ) falla: contraejemplo, g≡1, q₀∈(m,M), q_ζ = M con ζ chico: q(z)=q₀+... la solución sin contacto tiene q̇(0)≠0 y g no cambia de signo. ✔ coincide con el plan.
