# Notas de lectura crítica independiente del borrador (más allá de HALLAZGOS §5)

Lectura de `Control_Optimo_borrador.tex` por el matemático revisor, antes de v1. Son cosas a **mirar** en v1 (no son todavía observaciones formales).

## Sección 2 (caracterización)

1. **Q_ad cambia de definición** entre la introducción (q(ζ) libre) y la sección 2 (q(ζ)=q_ζ), “que seguimos llamando Q_ad”. Teorema 1 (condiciones necesarias) vale para el conjunto que corresponda; con extremo libre la VI contiene el término de borde 2κq̇(ζ)(q−q*)(ζ) y la formulación (q*_optimo) “en sentido distribucional” no lo captura. Hay que decidir y ser consistente (ver `deduccion_adjunto.md` §3).
2. **Proposición 1** (existencia/unicidad de la VI para g dado): sirve para g fijo. En la demostración se cita “lema de Fatou” para la semicontinuidad inferior débil de ∫q̇²; lo correcto es s.c.i. débil de la norma. El conjunto Q_ad es no vacío solo si m ≤ q₀,q_ζ ≤ M (hipótesis no enunciada).
3. **Corolario**: g depende de q* a través de (y,θ); la unicidad “de q* satisfaciendo (Tq≤0)” vale para g fijo. No es una existencia/unicidad para el sistema acoplado de optimalidad.
4. **Teorema C1+C2 (ii),(iv)**: la afirmación q̇(a_i⁺)=0, q̇(b_i⁻)=0 vale solo para extremos de contacto a_i>0, b_i<ζ (si a_i=0, q(0)=q₀ puede estar en (m,M) con q̇(0)≠0). El ítem (iv) (“g cambia de signo en (a_i,b_i)”) se deduce de ∫_{a_i}^{b_i} g = −[q̇] = 0, así que también requiere a_i>0 y b_i<ζ (si no, falso). Además, (iv) es de utilidad dudosa (nota roja del borrador): usarlo o eliminarlo.
5. **Lema q̇(b_i⁻)=0**: se necesita un intervalo (a₊,b₊)⊂(b_i,b_i+δ) con q̇≤0 **en todo** el intervalo. Si q no es ≡M a la derecha de b_i, aparece una componente (a_j,b_j) con q(a_j)=M y q̇(a_j⁺)≤0, pero que q̇≤0 en un entorno de a_j⁺ no está justificado si g(a_j)=0 (q̇(z) = −∫_{a_j}^z g puede cambiar de signo); además se invoca “los otros casos son similares”, lo cual es circular para q̇(a_j⁺)=0. Sugerencia: regularidad estándar del problema de obstáculo 1D (Lewy–Stampacchia / penalización: q*∈W^{2,∞}, q̈* = −g 1_{q*∈(m,M)} c.t.p.), o demostrar con la desigualdad de energía del problema penalizado.
6. Lema de η: el soporte de η debe estar contenido en el abierto (0,ζ) incluso si a₋=0 o b₊=ζ (se logra porque φ∈C_c^∞(0,1); ok); verificar que q*∓εη ∈ Q_ad exige δ chico para que m < q < M−… en todo el soporte (no está dicho).

## Sección 3 (métodos numéricos)

1. Ecuación de la sección “Coupled systems”: la reversión V(z)=conj(v)(ζ−z) está bien planteada, pero Γ y Ω que se dan en “Casos particulares” usan el adjunto de AMOP (incorrecto). Con el adjunto correcto: Γ̃ = −2θ̃P + 2iũ̄ỹ, Ω̃ = 2Im(ũP).
2. Ec. (RK) `i w_z = e^{iσz/2} f̂` ✓ (verificado) y Algoritmo R: el R del texto (`iw_z=R`) y el R del algoritmo (`−i·mu·T_gamma`, que es lo que recibe solve_ivp como `w_z`) difieren por el factor −i: mismo objeto con dos nombres; unificar notación.
3. “Barrier method” ≠ lo que se hace (penalización cuadrática exterior). Con β·dt→∞ el paso (B) es proyección; con β finito y t→∞ se obtiene la solución de V_β, no de la VI (sesgo O(1/β)).
4. Lie–Trotter: orden 1 en dt, **y el punto fijo del splitting con caja activa tiene sesgo O(dt)**.
5. La solución exacta del paso (A) y la fórmula de Duhamel: `û_k(t)=e^{−λ²t}û_k(0)+λ⁻²(1−e^{−λ²t})ĝ_k` ✓ (verificado). Notar que como t→∞ da û_k=ĝ_k/λ²: DST exacta del problema lineal.
6. Algoritmo (B): la rama q<m tiene `M` en lugar de `m` (HALLAZGOS §5, confirmado). La DST inversa tiene “j” como índice de suma (debe ser k).

## Para chequear en v1 (si no aparece, es observación)
- Test de Taylor en el artículo; objetivo no trivial; κ pequeño; caja activa; mismas condiciones de borde en u₁ y en el experimento; masa conservada.
- Corrección de AMOP: lista exacta de ecuaciones.
