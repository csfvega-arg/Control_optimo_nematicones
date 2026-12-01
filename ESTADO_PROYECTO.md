# Estado del proyecto (lo mantiene el Coordinador)

ronda_de_revision: 0 de 3
fase: RONDA_1_REDACCION (el Grupo 1 prepara v1; el Grupo 2 prepara sus herramientas de revisión)
actualizado: 2026-12-01T18:45Z

Lectura obligatoria para ambos grupos: `PROTOCOLO.md`, este archivo y `articulo/HALLAZGOS_INICIALES.md`.

---

## 1. Plan de alto nivel

### 1.1 Qué aporta el artículo (mensaje central)

Continuación de AMOP 2024 (existencia y condiciones necesarias). El artículo nuevo aporta:

1. El **sistema adjunto correcto** y la fórmula del gradiente de J, con deducción completa y validación numérica (test de Taylor).
2. La **caracterización de la condición de optimalidad** en q: equivalencia con un problema de obstáculo 1D estrictamente convexo, existencia y unicidad, y regularidad C¹ global / C² en la región inactiva (material del borrador, hoy en castellano).
3. Un **algoritmo** para calcular el control óptimo (barrido adelante-atrás con resolución exacta del paso en q), su interpretación como método de gradiente proyectado y una versión globalizada.
4. **Experimentos numéricos** reproducibles que muestran que el algoritmo funciona y qué hace el control óptimo físicamente.

### 1.2 Estructura tentativa (formato JOTA, en inglés)

| § | Sección | Contenido | Origen |
|---|---|---|---|
| — | Abstract, keywords, MSC | 150–250 palabras; MSC tentativas 49K20, 49M05, 35Q55, 65K10, 78A60 | nuevo |
| 1 | Introduction | Motivación física (nematicones, campo de polarización variable), estado del arte de control óptimo bilineal de ecuaciones tipo Schrödinger y de sus métodos numéricos, contribuciones, organización | AMOP §1 + nuevo |
| 2 | Problem setting and preliminaries | Sistema de estado, Q_ad, funcional, resultados de AMOP que se usan (buena postura, diferenciabilidad Fréchet, existencia de mínimo). Dejar claro qué conjunto admisible se usa (ver decisión D2) y que los resultados de AMOP valen para él | AMOP + borrador §1 |
| 3 | Adjoint system and first-order conditions | Deducción completa del adjunto corregido; gradiente de J; teorema de condiciones necesarias; **Remark** con la corrección de AMOP (ver 1.4); condición natural de borde si q(ζ) es libre | nuevo (corrige borrador Teo. 1) |
| 4 | Characterization of the optimal control | Problema variacional V(q), existencia/unicidad, equivalencia con la desigualdad variacional, regularidad (Teo. C¹+C²), con las erratas de HALLAZGOS §5 corregidas | borrador §2 (traducción fiel en negro; correcciones en azul) |
| 5 | Numerical method | Discretización espectral + factor integrante para estado y coestado; elíptica en Fourier; paso en q: solución exacta por DST sin caja y método exacto de obstáculo con caja; interpretación del barrido como gradiente proyectado en H¹₀ con paso 1/(2κ) (ver 1.5); globalización (relajación / búsqueda lineal); criterio de parada basado en el residuo de optimalidad. Algoritmos en pseudocódigo compacto (no los 6 listados del borrador) | borrador §3–§5 + nuevo |
| 6 | Numerical experiments | Ver 1.3 | nuevo |
| 7 | Conclusions | Resumen, limitaciones, trabajo futuro | nuevo |
| — | Declarations, Data/code availability, References | Según exige la revista | nuevo |
| A | Appendix (si hace falta) | Demostraciones técnicas largas o detalles de discretización | — |

El agente de estilo debe **verificar las normas vigentes de JOTA** (plantilla Springer Nature, estilo de citas, límite de páginas, secciones obligatorias) en la página de la revista y dejarlas anotadas con su fuente en `articulo/NORMAS_JOTA.md`. No dar por cierta ninguna norma de memoria.

### 1.3 Simulaciones mínimas esperadas

Todas con script en `articulo/codigo/`, salida en `articulo/resultados/`, semilla y parámetros fijos, y un `README` con el comando exacto para regenerar cada tabla y figura. Una corrida completa debe ser factible en una máquina de 4 núcleos (horas, no días).

| # | Experimento | Qué debe mostrar |
|---|---|---|
| S1 | **Test de Taylor del gradiente** | Resto de primer orden O(ε²) con el adjunto corregido, para al menos dos direcciones δq y dos pares (q, u₁); comparación con las dos variantes impresas en AMOP (no convergen). Incluir κ > 0 |
| S2 | **Convergencia de la discretización** | Orden en z del integrador de estado y coestado; convergencia espectral en x; independencia del resultado (J, q*) respecto de la malla y del tamaño del dominio |
| S3 | **Control conocido (twin experiment)** | u₁ = u[q_ref](ζ) con q_ref no trivial, compatible con q(0) y q(ζ), κ chico: el algoritmo recupera q_ref cuando κ → 0; mostrar J, residuo de optimalidad y ‖q−q_ref‖ por iteración |
| S4 | **Objetivo no alcanzable + papel de κ** | u₁ que no es imagen de ningún control (p. ej. nematicón desplazado, ensanchado o con otra fase); barrido en κ (curva tracking vs. costo de variación) |
| S5 | **Caja activa** | Caso donde m o M se alcanzan en un conjunto de medida positiva; verificar numéricamente q̇* = 0 en el borde de contacto y el signo del multiplicador (ilustra el Teo. C¹+C²) |
| S6 | **Validación cruzada del optimizador** | Mismo problema resuelto con un método independiente (gradiente proyectado con Armijo y/o L-BFGS-B sobre el funcional reducido); comparar q*, J* y costo computacional |
| S7 | **Comportamiento del barrido según κ** | Para qué κ converge la iteración de punto fijo sin relajar y cuándo hace falta globalizar (respalda la discusión de 1.5) |
| S8 (opcional) | Extremo libre q(ζ) | Si se decide incluirlo (D2): un caso con condición natural q̇(ζ)=0 |

Los experimentos 1 y 3 de los notebooks originales **no** se incluyen como evidencia (HALLAZGOS §4): no discriminan si el gradiente es correcto.

### 1.4 Corrección del adjunto de AMOP 2024 (obligatoria, tono cuidado)

- Va como un *Remark* (o subsección corta) en §3, mencionado también en una frase de la Introducción y en el abstract solo si queda natural.
- Debe decir con precisión: qué ecuaciones de AMOP 2024 deben leerse corregidas ((38a), (38c), (43a), (43c), (44d), (44f)), cuál es el origen (el factor `i` de más en (39a), que se propaga por (40)–(41)), y que **no** afecta a los resultados de buena postura, diferenciabilidad y existencia de óptimo (§2–§4 de AMOP), ni a la forma de la condición de optimalidad.
- Revisar también y, si se confirma, mencionar: en (44g) de AMOP falta el factor κ delante de q̈ (o, equivalentemente, 1/κ en ⟨y,θ⟩) respecto de la fórmula de D_qJ que está tres líneas antes.
- Tono: sobrio, en primera persona del plural ("we take the opportunity to correct…"), sin adjetivos. La validación numérica (S1) se cita como respaldo.
- El Grupo 2 verifica la deducción **desde cero** (sin mirar la de HALLAZGOS) y con código propio.

### 1.5 Puntos matemáticos que el Grupo 1 debe resolver y el Grupo 2 verificar

1. **Interpretación del barrido.** Con extremos fijos, J'(q)[δq] = −2∫(⟨y,θ⟩ + κq̈)δq. El gradiente de Riesz en H¹₀ (producto ∫δq̇ η̇) es G = 2κ(q − q̃), con q̃ = lift + (−∂_zz)⁻¹g y g = ⟨y,θ⟩/κ. Entonces la flecha 4 sin caja es q − G/(2κ), y con caja es la proyección H¹₀ sobre Q_ad de ese punto: el barrido es un **gradiente proyectado con paso fijo 1/(2κ)**. Verificar esto, enunciarlo como proposición y usarlo para (a) explicar la convergencia para κ grande y la posible divergencia para κ chico, (b) justificar la globalización, (c) definir el residuo de optimalidad ‖q − P(q − G/(2κ))‖_{H¹₀} como criterio de parada.
2. **Regularidad de g.** El Teo. C¹+C² pide g ∈ C([0,ζ]). Justificar que g(z) = ⟨y(z),θ(z)⟩/κ es continua con la regularidad de AMOP (y, θ ∈ C([0,ζ],H²)).
3. **Buena postura del adjunto corregido.** El sistema para (p, y) es lineal en p con el mismo operador conservativo del estado; indicar por qué existe solución en C([0,ζ],H¹)∩C¹([0,ζ],H⁻¹) (referir al argumento de AMOP Prop. 3/4, adaptado).
4. **Paso en q con caja.** Reemplazar la penalización + splitting del borrador por un método exacto para el problema de obstáculo discreto (conjunto activo primal-dual o equivalente) con criterio de parada correcto (HALLAZGOS §3). La penalización puede quedar mencionada como alternativa, con su nombre correcto (penalización exterior cuadrática, no "barrier").
5. **Ítem (iv) del Teo. C¹+C²** ("g cambia de signo en cada (a_i,b_i)"): vale para los intervalos interiores (a_i > 0 y b_i < ζ): allí q̇* se anula en ambos bordes por el ítem (ii), luego ∫g = 0 sobre (a_i,b_i) y g no puede ser idénticamente nula (q* sería constante e igual a la cota). No vale en general para los intervalos que tocan z = 0 o z = ζ. Enunciarlo con esa hipótesis y demostrarlo, o quitarlo.
6. **Consistencia discreta del gradiente.** Aclarar si se usa "optimizar y luego discretizar" y cuantificar el desajuste con el gradiente discreto (lo muestra S1 al refinar).

---

## 2. Criterios de aceptación de la versión final

1. **Matemática:** todo enunciado tiene demostración completa o cita verificada; el adjunto y el gradiente coinciden con la verificación independiente del Grupo 2; sin notas en rojo ni TODO, salvo el de autoría.
2. **Corrección de AMOP:** explícita, precisa y con buen tono (1.4).
3. **Reproducibilidad:** cada número, tabla y figura sale de `articulo/codigo/` con salida guardada en `articulo/resultados/`; el Grupo 2 pudo re-ejecutar al menos S1, S3 y un caso con caja y obtuvo los mismos números (tolerancia declarada).
4. **Simulaciones:** S1–S7 presentes (S8 opcional), con análisis, no solo figuras.
5. **Bibliografía:** todas las entradas existen y fueron verificadas (DOI o fuente comprobable anotada en `articulo/BIBLIOGRAFIA_VERIFICADA.md`); ninguna cita de relleno; el estado del arte incluye trabajos de control óptimo bilineal de Schrödinger/NLS/Gross–Pitaevskii y de métodos numéricos relacionados que **se hayan podido comprobar**. Si no hay acceso a la red para verificar una referencia, no se incluye y se anota en pendientes.
6. **Formato:** normas de JOTA verificadas; inglés revisado; dos PDFs: `articulo/articulo_vN.pdf` (marcado en azul) y `articulo/articulo_vN_limpio.pdf`; ambos compilan desde cero sin errores ni referencias rotas.
7. **Trazabilidad:** `articulo/CAMBIOS.md` (qué es traducción fiel y qué es nuevo) y `articulo/RESPUESTA_REVISION_vN.md` por cada ronda.
8. **Autoría:** bloque provisorio con `% TODO: confirmar autores y afiliaciones`.

---

## 3. Decisiones

| Id | Fecha | Decisión | Justificación |
|---|---|---|---|
| D1 | 2026-12-01 | El adjunto corregido de HALLAZGOS §1 se adopta como hipótesis de trabajo; el Grupo 2 debe re-derivarlo y verificarlo con código propio antes de aprobar | Rehice la cuenta a mano (⟨p,iLv⟩ = ⟨−iLp,v⟩; ⟨p,2iuw⟩ = ∫w·2Im(ūp)) y re-ejecuté `gradcheck.py`: derivado 4·10⁻⁹ de error relativo, variantes del paper 2.2 y 1.1. Aun así se exige verificación independiente |
| D2 | 2026-12-01 | Caso principal: **extremos fijos** q(0)=q₀, q(ζ)=q_ζ, como en el borrador. El extremo libre (marco de AMOP) se trata en un Remark con su condición natural q̇(ζ)=0 y, si el tiempo alcanza, el experimento S8 | Es la elección de la versión más reciente de las autoras; toda la §2 del borrador (unicidad, regularidad, DST) está construida sobre ella; el conjunto con extremo fijo es un convexo cerrado de H¹, así que existencia y condiciones necesarias de AMOP se trasladan con variaciones δq(ζ)=0. Hay que decirlo explícitamente en §2. **Queda para confirmar por la autora** |
| D3 | 2026-12-01 | Los experimentos 1 y 3 de los notebooks no se usan como evidencia; se diseñan los de 1.3 | HALLAZGOS §4: la convergencia observada la explican las condiciones de borde y el término κ‖q̇‖², no el gradiente |
| D4 | 2026-12-01 | El paso en q se resuelve en forma exacta (DST sin caja; método de obstáculo con caja). La penalización con splitting queda, a lo sumo, como alternativa comentada | HALLAZGOS §3: el criterio de parada actual corta con residuo ~tol/dt; además con β·dt→∞ el paso (B) es una proyección puntual, que no es la proyección H¹ correcta |
| D5 | 2026-12-01 | No se menciona una fe de erratas formal en el artículo; la corrección va como Remark | Opción más prudente; si se envía o no una errata a AMOP lo decide la autora |

## 4. Bitácora

- 2026-12-01 18:26Z — El Grupo 2 entregó su preparación (`revision/preparacion/`): deducción independiente del adjunto, que **coincide** con HALLAZGOS §1 (chequeo 1D propio, error relativo 6·10⁻⁹; variantes de AMOP no convergen), verificación de 1.5.1 y 1.5.5, y notas sobre huecos del borrador. Con esto D1 tiene tres comprobaciones: la del Coordinador, la del Grupo 2 y la del Grupo 1 por modelo tangente (`articulo/codigo/verificacion_independiente`).
- 2026-12-01 18:30Z — Reenvié al Grupo 1 las notas de `revision/preparacion/notas_borrador.md` para que las resuelva ya en v1, con este criterio: (a) en el Teo. C¹+C², (ii) y (iv) se enuncian solo para puntos de contacto interiores; (b) el hueco del lema q̇*(b_i⁻)=0 (existencia del intervalo con q̇*≤0) se cierra con el teorema del valor medio dentro de la componente abierta de A(q*), sin circularidad; (c) la Prop. 1 necesita m ≤ q₀, q_ζ ≤ M y es para g fijo.
- 2026-12-01 18:45Z — Primer recordatorio: ambos grupos con commits de hace menos de 20 minutos. Sin acciones.

## 5. Pendientes

- Grupo 1: v1 completa según 1.2–1.5 (prioridad: código corregido + S1 antes de escribir resultados).
- Grupo 2: preparar verificación independiente del adjunto (deducción + código propio) y un guion de revisión, mientras espera v1.
- Coordinador: verificar compilación y push de v1 y avisar al Grupo 2.

## 6. Pendientes para la autora

1. **Autoría y afiliaciones** del artículo nuevo (provisorio: los tres autores de AMOP 2024).
2. **Condición en q(ζ)** (D2): confirmar que el caso principal es con extremo fijo y no con extremo libre como en AMOP.
3. **Fe de erratas a AMOP** (D5): decidir si, además del Remark en el artículo nuevo, se envía una corrección formal a la revista.
4. **Financiamiento y agradecimientos**: se dejará un marcador; los datos de AMOP 2024 pueden estar desactualizados.
5. **Disponibilidad del código**: el repositorio es público; confirmar si se cita en la sección "Data availability".
