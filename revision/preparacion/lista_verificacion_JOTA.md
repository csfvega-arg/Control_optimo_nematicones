# Lista de verificación de revisión (referí de JOTA)

**Etiquetas (indicación del Coordinador): [BLOQUEANTE] (=crítico), [MAYOR] (=importante), [MENOR].** Más abajo, 'crítico/importante' se leen así.

Cada punto se marca en el informe como OK / [CRÍTICO] / [IMPORTANTE] / [MENOR]. Criterio de severidad:
- **[CRÍTICO]**: error matemático o numérico que invalida un teorema, un algoritmo, un resultado o una conclusión; resultados no reproducibles; bibliografía inventada; cambio de sentido sin marcar.
- **[IMPORTANTE]**: laguna de demostración, hipótesis faltante, experimento que no permite distinguir si el método funciona, afirmación no respaldada, inconsistencia entre teorema y algoritmo.
- **[MENOR]**: erratas, notación, redacción, formato, preferencias de estilo (se separan explícitamente de los errores).

## A. Corrección matemática
1. Cada enunciado tiene hipótesis completas (u₀, u₁, q₀, q_ζ, m, M, κ, ν, ζ; m ≤ q₀,q_ζ ≤ M para que Q_ad ≠ ∅).
2. Signos, conjugados y factores i en el estado, el adjunto, la reversión de z y el gradiente. Rehacer la deducción (ver `deduccion_adjunto.md`): adjunto `p_z = (i/2)∇²p + 2iθp − 2uy`, `(−ν∇²+q)y = 2Im(ūp)`, `J' = −2⟨y,θ⟩ − 2κq̈`.
3. Producto interno real vs. complejo; adjunto respecto del real.
4. Extremo fijo vs. libre: el teorema de condiciones necesarias, la sección de caracterización y el algoritmo usan el **mismo** conjunto Q_ad (y la misma transformada: seno ↔ extremo fijo, coseno ↔ extremo libre).
5. Constantes y desigualdades de las demostraciones (p. ej. 2δ‖g‖ < ½q̇, uso de (z−a_i)², Taylor integral).
6. Demostraciones de regularidad (Teorema C1+C2): ver `notas_borrador.md` (huecos detectados: casos de extremos 0/ζ; elección de (a₊,b₊) con q̇≤0; uso de “casos similares”).
7. g = ⟨y,θ⟩/κ depende de q*: el Corolario sobre la VI con g dado **no** da existencia/unicidad para el problema acoplado; solo caracteriza q* como punto fijo q* = S(g[q*]). El texto no debe sugerir lo contrario.
8. Condiciones necesarias vs. suficientes: J no es convexo; los puntos que encuentra el algoritmo son estacionarios, no necesariamente mínimos globales.

## B. Hipótesis y espacios funcionales
1. u₀, u₁ ∈ H¹(ℝ²) (u₀ ∈ H² para la demostración con derivadas fuertes); θ ∈ C([0,ζ];H²), y ∈ C([0,ζ];H²), p ∈ C([0,ζ];H¹)∩C¹([0,ζ];H⁻¹).
2. g ∈ C([0,ζ]) (continuidad de z ↦ ⟨y,θ⟩) y regularidad de q* (C¹, q̈ ∈ L^∞).
3. Cota inferior m>0 (invertibilidad de −ν∇²+q).
4. La corrección a AMOP 2024 dice **qué ecuaciones** hay que leer corregidas ((38a),(38c),(39a),(40),(41),(43a),(43c),(44d),(44f)), por qué, y qué resultados no se afectan; verificar contra el PDF original que la cita de ecuaciones es exacta.
5. Dominio numérico: aproximar ℝ² por un toro periódico requiere decaimiento de u (y p) en el borde; se justifica o se verifica numéricamente.

## C. Coherencia entre teoremas y algoritmo
1. El algoritmo implementa exactamente el adjunto y el g del teorema (probar con el test de Taylor).
2. Paso (4): qué problema resuelve (A) y (B); “barrier” vs. penalización exterior; punto fijo de Lie–Trotter con caja activa ≠ solución de la VI (sesgo O(dt)); criterio de parada coherente (`diff/dt`).
3. La iteración de cuatro flechas es un paso de gradiente en H¹₀ con paso fijo 1/(2κ): ¿hay descenso garantizado u observado? ¿subrelajación/línea de búsqueda? ¿criterio de parada sobre ‖J'‖ o sobre el residuo de la VI, no solo sobre ‖q_{n+1}−q_n‖?
4. Interpolación en z entre estado y adjunto (error de orden bajo si se interpola linealmente).
5. DST sobre nodos interiores y levantamiento lineal con los valores de borde; factor λ_k⁻².
6. Consistencia entre el J del artículo y el discretizado (regla de cuadratura de κ∫q̇²).

## D. Experimentos: ¿permiten distinguir si el método funciona?
1. **Test de Taylor / chequeo de gradiente** en el artículo y en el código, con tabla ε, residuo, orden (≈2).
2. Objetivos u₁ = u[q_obj](ζ) con q_obj **no trivial** (no constante, no una recta que coincida con el arranque), con ‖u₁‖ = ‖u₀‖ (conservación de masa).
3. Que el éxito no se explique por las condiciones de borde ni por el término κ‖q̇‖²: comparar J(q_final) con J(q_obj), J(q_inicial) y con el valor de la regularización sola; reportar los dos sumandos por separado.
4. κ pequeño (≪1) además de κ moderado; barrido de κ.
5. Casos con la caja activa (m, M contactados) comparados con una solución de referencia exacta del problema de obstáculo.
6. Comparación con un método independiente (L-BFGS-B / gradiente proyectado sobre el funcional reducido) — el programador revisor tiene `revision/herramientas/solver_independiente.py`.
7. Historia de J (monótona decreciente?), norma del gradiente, número de iteraciones, tiempo.
8. Convergencia en malla (N, dz, tolerancia) con tablas; estudio de sensibilidad a Lx.
9. Resultados negativos reportados con honestidad (p. ej. no convergencia con κ chico).

## E. Reproducibilidad (integridad, regla del PROTOCOLO)
1. Cada número/figura/tabla del artículo sale de un script en `articulo/codigo/` con salida guardada en `articulo/resultados/`; correr todo desde cero en un entorno limpio (versiones de numpy/scipy declaradas).
2. Semillas, parámetros completos (N, Lx, ν, ζ, nz, κ, m, M, q₀, q_ζ, u₀, u₁), tiempos.
3. Tolerancias de integradores (`rtol`, `atol`) y pasos fijados; documentación de cómo se generan u₁ y las condiciones iniciales.
4. Las cifras del texto coinciden con las salidas guardadas (copiar/pegar, redondeos).
5. Los tests existentes pasan y realmente prueban lo que dicen (no solo humo).

## F. Bibliografía (real y verificada)
1. Toda cita existe (autores, revista, volumen, páginas, año); sin referencias inventadas. Verificar por búsqueda cada entrada nueva.
2. Citas que el borrador dejó vacías: Lie–Trotter (Trotter 1959, Proc. AMS 10; Strang 1968, SIAM J. Numer. Anal. 5) — verificar.
3. Candidatos razonables a verificar (no asumir): Snyder–Mitchell, *Science* 276 (1997) 1538 (“accessible solitons”); Conti–Peccianti–Assanto, *Phys. Rev. Lett.* 91 (2003) 073901; McAsey–Mou–Han, *Comput. Optim. Appl.* 53 (2012) 207–226 (convergencia del método forward–backward sweep); Hintermüller–Ito–Kunisch, *SIAM J. Optim.* 13 (2002) 865–888 (activo primal-dual); Hinze–Pinnau–Ulbrich–Ulbrich, *Optimization with PDE Constraints* (Springer 2009); Tröltzsch, *Optimal Control of PDEs* (AMS 2010).
4. Autocitas de AMOP 2024 con los datos exactos (Appl. Math. Optim. 90:31).

## G. Convención de azul (PROTOCOLO)
1. Todo texto nuevo, corregido, demostraciones/pasos nuevos, secciones, figuras y tablas nuevas y toda redacción cambiada están en `\nuevo{}` / `nuevobloque`.
2. El texto negro es traducción **fiel** del borrador/AMOP y está registrado en `articulo/CAMBIOS.md`. Procedimiento: `extraer_negro.py` (en esta carpeta) saca el texto negro de un `.tex`; compararlo con el borrador y con CAMBIOS.md.
3. Compilar con y sin `\ifmarcas`: la versión limpia no pierde ni duplica contenido; PDF marcado y limpio son coherentes.
4. Pasajes del borrador que se cambian pero quedan en negro = [IMPORTANTE].
5. El artículo está en inglés; el bloque de autores es provisorio con `% TODO: confirmar autores y afiliaciones`; no hay datos personales ni IDs de sesión en el repo.

## H. Claridad y estructura (JOTA)
1. Resumen, palabras clave, MSC 2020 (49K20, 49M05/49M41, 35Q55, 78A60…), contribución clara frente a AMOP 2024, estructura estándar (modelo → existencia → condiciones → método numérico → experimentos → conclusiones).
2. Notaciones consistentes (u/θ/q, p/y; `\theta` usado también como función lineal de levantamiento en el borrador; `u` usado como q−θ: renombrar).
3. Figuras legibles (ejes rotulados, unidades, leyendas), tablas con encabezados.
4. Notas rojas del borrador (“poner cita”, “ver si dejamos el duhamel”, “seguir desde acá”) resueltas.
5. Separar errores reales de preferencias de estilo en el informe.

## I. Criterios de aceptación de ESTADO_PROYECTO.md §2 (checklist final)
1. Matemática: demostración completa o cita verificada para cada enunciado; adjunto/gradiente = verificación independiente; sin notas rojas ni TODO (salvo autoría).
2. Corrección de AMOP: ecuaciones (38a),(38c),(43a),(43c),(44d),(44f) (+(39a) origen, (40),(41)); no afecta buena postura/diferenciabilidad/existencia ni forma de (44g); factor κ faltante en (44g); tono sobrio, 'we'.
3. Reproducibilidad: re-ejecutar S1, S3 y un caso de caja activa; mismos números (tolerancia declarada).
4. S1–S7 presentes con análisis (S8 opcional); S1 con dos direcciones, dos pares (q,u₁), κ>0 y comparación con las variantes de AMOP.
5. Bibliografía: cada entrada verificada (DOI/fuente) en `articulo/BIBLIOGRAFIA_VERIFICADA.md`; incluye control bilineal de Schrödinger/NLS/GPE; ninguna de relleno.
6. Formato: NORMAS_JOTA.md con fuente; dos PDFs (marcado y limpio) que compilan sin errores ni refs rotas.
7. Trazabilidad: CAMBIOS.md y RESPUESTA_REVISION_vN.md.
8. Autoría provisoria con TODO.
9. Verificar D2 (extremos fijos) explícita en §2 y la proposición 1.5.1 (gradiente proyectado) enunciada y demostrada; g continua (1.5.2); buena postura del adjunto (1.5.3); (iv) con hipótesis a_i>0,b_i<ζ (1.5.5).
