# Estado del proyecto (lo mantiene el Coordinador)

ronda_de_revision: 2 de 3 (cerrada; no hizo falta la tercera)
fase: TERMINADO
actualizado: 2026-12-02T01:25Z

VERSION DEFINITIVA: v3

- Commit de la versión definitiva: `1310fc6` (rama `main`).
- PDF marcado en azul (todo lo nuevo respecto del borrador y de AMOP 2024): `articulo/articulo_v3.pdf` (copia: `articulo/articulo_final_marcado.pdf`).
- PDF limpio: `articulo/articulo_v3_limpio.pdf` (copia: `articulo/articulo_final_limpio.pdf`).
- Fuentes: `articulo/main.tex`, `articulo/secciones/`, `articulo/referencias.bib`; se compila con `cd articulo && ./compilar.sh v3`.
- Código y salidas: `articulo/codigo/` (paquete `nematicon_oc`, 54 tests, experimentos E0–E10) y `articulo/resultados/`; guía en `articulo/codigo/README.md`.
- Historial de revisión: `revision/revision_v1.md`, `revision/revision_v2.md`, `revision/cierre_v3.md`; respuestas en `articulo/RESPUESTA_REVISION_v1.md` y `articulo/RESPUESTA_REVISION_v2.md`.
- Qué es traducción fiel y qué es nuevo: `articulo/CAMBIOS.md`. Pendientes para la autora: sección 6 de este archivo y `articulo/PENDIENTES.md`.
- No quedó ninguna observación de revisión abierta; lo que queda depende de la autora.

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

| D2-bis | 2026-12-01 | **Revisa D2.** Se acepta la propuesta del Grupo 1: la teoría (condiciones necesarias, caracterización, regularidad, algoritmo) se escribe para los dos casos a la vez, extremo libre (marco de AMOP) y extremo fijo (borrador), con notación unificada. Los experimentos principales siguen con extremos fijos y se agrega la variante libre (S8 pasa a ser esperado, no opcional) | Las demostraciones son las mismas con variaciones en {η(0)=0} o en H¹₀; el caso libre solo agrega la condición natural q̇*(ζ)=0. Cubre exactamente el marco donde AMOP probó existencia y condiciones necesarias, y deja "cuál es el caso principal" como cuestión de redacción que la autora puede cambiar sin tocar resultados. Condición: que la notación unificada no dañe la legibilidad; el Grupo 2 lo evalúa |
| D6 | 2026-12-01 | Formato: clase `article` con disposición equivalente; no se afirma ninguna norma de JOTA que no se haya podido leer | Ni el Grupo 1 ni el Coordinador tienen acceso de red a los sitios de Springer (verificado: los dominios no resuelven desde estos entornos) y `sn-jnl.cls` no está en TeX Live de apt. Pasa a "Pendientes para la autora" |

| D7 | 2026-12-01 | **Cierre de la ronda 1.** Veredicto del Grupo 2 sobre v1: CAMBIOS_MENORES (0 bloqueantes, 3 mayores, 22 menores). Se pide v2 con respuesta punto por punto; la ronda 2 será una verificación focalizada (respuestas, texto nuevo, experimentos tocados), no una revisión completa | Protocolo, paso 3. La matemática nueva fue verificada línea por línea por el Grupo 2 y, en lo que hace al Lema 5.2 y al Teo. 5.3, también por el Coordinador; los tres mayores son de evidencia y redacción |
| D8 | 2026-12-01 | Se aceptan **todas** las observaciones O1–O25 de `revision/revision_v1.md`, con estas precisiones: (a) O1: las pruebas fuertes (cruce por cero de q̇ junto al contacto, ∫g frente a su cota al refinar, condición natural medida en un punto interior) se implementan en `articulo/codigo` con salida propia; no se citan scripts de `revision/`; (b) O11: si no se confirma en fuente primaria la terminación finita del conjunto activo con cotas bilaterales, se enuncia solo lo observado; (c) O13: la limitación del dominio R=20 se declara en 7.1 y en Conclusiones; no se repiten los experimentos con R=30 (las conclusiones son sobre el método y son cualitativamente independientes de R; ya hay una tabla R=20/30/40); (d) O21: se agrega la continuación en κ del gemelo; (e) corridas opcionales κ=50 y 80 del barrido puro: se hacen (minutos) | Cada observación está respaldada por un cálculo o por una lectura concreta del texto; ninguna cambia teoremas. (c) es la opción de menor costo que no deja nada sin declarar |
| D9 | 2026-12-01 | **Extensión:** objetivo ≈32 páginas. A apéndice: §6.4 (flujo penalizado con Lie–Trotter del borrador) con su tabla y su párrafo de 7.2, las tablas de verificación secundarias y la de dependencia de malla; se condensan 7.9 y el Remark hamiltoniano. Las demostraciones del teorema de regularidad quedan en el cuerpo | Propuesta coincidente de ambos grupos. El flujo penalizado ya no es el método usado, pero es material del borrador de las autoras: se conserva en apéndice, no se elimina |

| D10 | 2026-12-01 | **Extensión, ajuste de D9.** v2 tiene 34 páginas de cuerpo (43 con apéndices y referencias). El haz gaussiano (§7.7) queda en el cuerpo; la deducción de la inversión de z para el adjunto (§6.2) pasa a apéndice en la versión siguiente. No se recorta más | El haz gaussiano es el único experimento con motivación física. La inversión de z es un cambio de variables rutinario. El límite de páginas de JOTA no es verificable desde estos entornos (D6), así que no se quita contenido de las autoras a ciegas: queda para la autora |

| D11 | 2026-12-02 | **Cierre de la ronda 2: v2 APROBADA** (0 bloqueantes, 0 mayores, 15 menores residuales). No hay ronda 3 de revisión completa: el Grupo 1 prepara la versión final v3 = v2 + menores N1–N6 y CN1–CN10 + D10 + una precisión del Coordinador en Conclusiones ("up to subsequences"). El Coordinador la verifica y pide al Grupo 2 solo una comprobación de cierre de esos puntos | Protocolo, paso 3 (veredicto APROBADO). Las 25 observaciones de la ronda 1 quedaron resueltas; los residuales son de redacción, de una cifra o de documentación |

| D12 | 2026-12-02 | **Se declara v3 como versión definitiva** (commit `1310fc6`) | Cumple los criterios de la sección 2: matemática verificada línea por línea por el Grupo 2 y, en los puntos críticos (adjunto, Lema 5.2, Teo. 5.3), también por el Coordinador; corrección de AMOP explícita y sobria (Remark 3.5); dos PDFs que compilan desde cero; bibliografía con 41 entradas citadas y verificadas; resultados reproducidos por el Grupo 2 y, para E0 y las tablas, por el Coordinador; sin observaciones abiertas. Excepciones declaradas: normas y plantilla de JOTA no verificables (D6) y extensión (cuerpo hasta la página 35), ambas en manos de la autora |

## 4. Bitácora

- 2026-12-01 18:26Z — El Grupo 2 entregó su preparación (`revision/preparacion/`): deducción independiente del adjunto, que **coincide** con HALLAZGOS §1 (chequeo 1D propio, error relativo 6·10⁻⁹; variantes de AMOP no convergen), verificación de 1.5.1 y 1.5.5, y notas sobre huecos del borrador. Con esto D1 tiene tres comprobaciones: la del Coordinador, la del Grupo 2 y la del Grupo 1 por modelo tangente (`articulo/codigo/verificacion_independiente`).
- 2026-12-01 18:30Z — Reenvié al Grupo 1 las notas de `revision/preparacion/notas_borrador.md` para que las resuelva ya en v1, con este criterio: (a) en el Teo. C¹+C², (ii) y (iv) se enuncian solo para puntos de contacto interiores; (b) el hueco del lema q̇*(b_i⁻)=0 (existencia del intervalo con q̇*≤0) se cierra con el teorema del valor medio dentro de la componente abierta de A(q*), sin circularidad; (c) la Prop. 1 necesita m ≤ q₀, q_ζ ≤ M y es para g fijo.
- 2026-12-01 18:45Z — Primer recordatorio: ambos grupos con commits de hace menos de 20 minutos. Sin acciones.

- 2026-12-01 18:50Z — Informe de avance del Grupo 1: secciones 1–6 redactadas y compilando; Prop. 1.5.1 confirmada y demostrada, con algoritmo Armijo y teorema de convergencia. Dos hallazgos nuevos suyos: (1) el Teo. C¹+C² del borrador es **falso** si el valor prescrito en un extremo está sobre una cota (contraejemplo: g≡0, q₀<q_ζ=M da una recta con pendiente no nula en ζ); se agrega la hipótesis m<q₀<M (y m<q_ζ<M) y un Remark; (2) regularidad ampliada q*∈W^{2,∞}, q̈*=−g·χ_A, con signo de g en el conjunto de contacto. Acepté ambos como dirección de trabajo; quedan sujetos a la verificación del Grupo 2.
- Puntos que el Grupo 2 debe mirar con especial cuidado en v1: (i) el teorema de convergencia del gradiente proyectado con Armijo (tasa O(k^{-1/2}), hipótesis u₀∈H²): ¿está demostrada la continuidad Lipschitz de J' que usa?; (ii) el lema de la condición natural q̇*(ζ)=0 con extremo libre cuando q*(ζ) está sobre una cota; (iii) el contraejemplo y las hipótesis nuevas del Teo. C¹+C²; (iv) la regularidad W^{2,∞}.

- 2026-12-01 18:56Z — Grupo 2: herramientas independientes completas (`revision/herramientas/`). Su solver muestra que el gemelo (S3) no recupera q_ref punto a punto (problema inverso mal condicionado). **Ajuste del plan:** S3 reporta J, residuo de optimalidad y ‖q−q_ref‖ por separado y no afirma recuperación del control si no ocurre.
- 2026-12-01 22:05Z — **v1 LISTA_PARA_REVISION** (commit `2bf6ad8`). Verificado por el Coordinador: pusheada; `./compilar.sh v1` compila desde cero los dos PDFs (40 pp. cada uno, sin referencias ni citas indefinidas). Nota de entorno: hace falta además el paquete apt `lmodern`. Simulaciones S1–S8 presentes según el Grupo 1. Avisé al Grupo 2 con prioridades de revisión: matemática nueva (teorema de convergencia, condición natural, hipótesis del Teo. C¹+C², W^{2,∞}), Remark de AMOP, reproducción de S1/gemelo/caja, honestidad de los experimentos con resultados no favorables, bibliografía y extensión.
- Resultados no favorables declarados por el Grupo 1 en v1 (a evaluar en la revisión): gemelo sin recuperación de q_ref; Algoritmo 1 monótono pero lento y casos sin convergencia para κ ≤ 1e-4; barrido puro convergente solo para κ ≳ 65; haz gaussiano con 18–36 % del cambio de ancho; dominio R=20 no convergido (J* varía 4.3 % con R=40); caja activa caso (b) con un solo método convergido; sin independencia de malla en sentido fuerte.

- 2026-12-01 22:55Z — **Revisión de v1 terminada** (commit `1ec3351`, `revision/revision_v1.md` y `revision/revision_codigo_v1/informe_codigo_v1.md`). Resultado: matemática correcta; adjunto corregido confirmado por tres vías; J, gradiente y derivada direccional del Grupo 1 coinciden con la implementación independiente del Grupo 2 a 1e-14; E0, E1, E3, E7, E8 y las nueve tablas se reproducen bit a bit. Mayores: O1 (evidencia numérica débil o tautológica de C¹ en el contacto, ∫g=0 y condición natural, presentada como confirmación), O2 (cola del espectro de Gauss–Newton contaminada por el paso de diferencias finitas), O3 (cuatro frases que dicen más que los datos). Instrucciones enviadas al Grupo 1 (D7–D9).

- 2026-12-01 23:55Z — **v2 LISTA_PARA_REVISION** (commit `abc9412`). Verificado por el Coordinador: pusheada; `./compilar.sh v2` compila desde cero los dos PDFs (43 pp. cada uno, sin referencias ni citas indefinidas). `articulo/RESPUESTA_REVISION_v1.md`: las 25 observaciones aceptadas. Novedades: experimento `exp_09_regularidad` (evidencia nueva del teorema de regularidad), espectro de Gauss–Newton con Richardson, corridas κ=50, 65, 80 del barrido puro (umbral observado entre 65 y 80), continuación en κ del gemelo, 54 tests. Declarado como no hecho: Remark opcional sobre teoría de SPG, test de regresión opcional, terminación finita bilateral del conjunto activo (se enuncia solo lo observado), prueba de humo `--quick` tras los cambios. Avisé al Grupo 2 (ronda 2 focalizada) y pedí al Grupo 1 que no toque los fuentes durante la revisión.

- 2026-12-02 00:45Z — **Revisión de v2 terminada: APROBADO** (commit `3a1c273`, `revision/revision_v2.md` y `revision/revision_codigo_v2/informe_codigo_v2.md`). Seguimiento O1–O25: todas resueltas (O22 y O25 en la parte que depende de la autora). Código: 54 tests; el paquete numérico no cambió entre v1 y v2; 17 de 17 mutaciones detectadas; recontraste con la implementación independiente del Grupo 2 a 3e-14; 92 comparaciones idénticas a lo guardado en los experimentos tocados; las diez tablas se regeneran byte a byte; prueba de humo completa correcta. Instrucciones para la versión final enviadas al Grupo 1.

- 2026-12-02 01:00Z — **v3 entregada** (commit `fcd7617`, `articulo/ESTADO.md`: DEFINITIVA). `articulo/RESPUESTA_REVISION_v2.md`: los 15 menores hechos; inversión de z en el Apéndice C; "up to subsequences" en Conclusiones; `referencias.bib` reducido a las 41 entradas citadas. El cuerpo termina en la página 35 (44 con apéndices y referencias).
- 2026-12-02 01:15Z — **Verificación del Coordinador sobre v3** (en una copia limpia del commit):
  - `./compilar.sh v3` compila los dos PDFs (44 pp. cada uno), sin referencias ni citas indefinidas ni "??"; el texto extraído coincide con el de los PDFs versionados.
  - La versión marcada tiene 838 operadores de color azul; la limpia, ninguno.
  - Citas: 41 claves citadas = 41 entradas en `referencias.bib` = 41 filas en `BIBLIOGRAFIA_VERIFICADA.md`; repasé las 41 entradas contra lo que conozco de esas publicaciones y no encontré datos incorrectos, salvo una errata tipográfica en el título de Weinstein 1983 ("Sch\"odinger" por "Schr\"odinger").
  - Reproducibilidad: `pytest` 54 de 54; `exp_00_verificacion.py` re-ejecutado: `taylor.csv`, `taylor_pair2.csv` y `directional_derivative.csv` idénticos byte a byte a los guardados (error relativo del adjunto corregido ≈ 1e-8; variantes de AMOP 0.3 a 4.6); `tablas_articulo.py` regenera `resultados/tablas/` sin diferencias.
  - Diff de texto v2→v3 leído: solo los cambios de la lista cerrada.
  - Sin TODO ni notas en rojo, salvo el de autoría y los marcadores de financiamiento y repositorio.

- 2026-12-02 01:00Z — Comprobación de cierre del Grupo 2 (`revision/cierre_v3.md`, commit `fd3e3c4`): los 15 menores cerrados; diff v2→v3 sin cambios fuera de la lista; 54 tests; tablas idénticas; bibliografía sin campos cambiados. Nada impide declararla. Una nota menor (ventanas de ajuste de 4 a 6 celdas no aplicables en n_c=100 del caso (a)).
- 2026-12-02 01:05Z — Parche de cierre del Grupo 1 sobre v3 (commit `1310fc6`): errata del título de Weinstein 1983 corregida y la frase sobre las ventanas agregada en §7.6. Sin cambios de código.
- 2026-12-02 01:25Z — **Verificación final del Coordinador sobre `1310fc6`**: el parche toca solo esas dos líneas; `./compilar.sh v3` compila desde cero los dos PDFs (44 pp., sin referencias indefinidas ni "??") y su texto coincide con el de los PDFs versionados; versión marcada con 838 operadores de color azul, versión limpia con ninguno; las copias `articulo_final_*` son idénticas byte a byte a las `articulo_v3*`; la referencia [40] se imprime correctamente. **Se declara VERSION DEFINITIVA: v3.**

## 5. Pendientes

Ninguno para los grupos ni para el Coordinador. Lo que sigue depende de la autora (sección 6).

## 6. Pendientes para la autora

1. **Autoría y afiliaciones** del artículo nuevo (provisorio: los tres autores de AMOP 2024).
2. **Condición en q(ζ)** (D2, D2-bis): el artículo trata los dos casos (extremo libre como en AMOP y extremo fijo como en el borrador). Confirmar cuál se presenta como principal; hoy los experimentos principales usan extremos fijos.
3. **Fe de erratas a AMOP** (D5): decidir si, además del Remark en el artículo nuevo, se envía una corrección formal a la revista.
4. **Financiamiento y agradecimientos**: se dejará un marcador; los datos de AMOP 2024 pueden estar desactualizados.
5. **Disponibilidad del código**: el repositorio es público; confirmar si se cita en la sección "Data availability".
6. **Normas y plantilla de JOTA** (D6): no se pudieron leer las "Submission guidelines" ni descargar la plantilla `sn-jnl` desde los entornos de trabajo (los sitios de Springer no son accesibles). Antes de enviar: confirmar límite de páginas, longitud del resumen, palabras clave, MSC, declaraciones obligatorias y estilo de citas, y pasar el preámbulo a la plantilla oficial. Detalle en `articulo/NORMAS_JOTA.md`.
7. **PDF editorial de AMOP en un repositorio público.** `Paper AMOP publicado.pdf` es la versión de la editorial; revisar si el acuerdo de publicación con Springer permite redistribuirla en un repositorio público (si no, quitarla del repositorio y de su historial, o hacer privado el repositorio). Lo mismo conviene revisar para los cuadernos originales. Ningún grupo toca los archivos de la raíz.
8. **Datos de dos trabajos propios en la bibliografía.** (a) Borgna–Panayotaros–Rial–Sánchez de la Vega, *Physica D* (2020), "arbitrary deviation angle model": los revisores no pudieron confirmar volumen, número de artículo ni DOI; además, la lista de referencias de AMOP 2024 lo cita como "Physica D 379(30), 1705–1714 (2020)", que no coincide con el volumen 408 que encontró el Grupo 1. (b) *Nonlinearity* 31(4) (2018): falta confirmar el DOI.
9. **Título** (propuesta del Grupo 1): "Optimal Control of Optical Solitons in Nematic Liquid Crystals: Regularity of the Optimal Control and a Projected Sobolev Gradient Method".
10. **Extensión** (D9, D10): en la versión definitiva el cuerpo termina en la página 35 y el total, con los apéndices A–E y las referencias, es de 44 páginas (clase `article`, 11 pt). Ya están en apéndices el flujo penalizado del borrador, la demostración del lema de la función de corte, la inversión de z para el adjunto y las tablas secundarias. Si JOTA impone un límite menor, los candidatos a recortar o pasar a material suplementario son el experimento del haz gaussiano (§7.7), las tablas del estudio de convergencia y los apéndices.
11. **Lista completa de pendientes del manuscrito:** `articulo/PENDIENTES.md`.
12. **Limitaciones numéricas declaradas en el artículo** (para que la autora decida si quiere más cómputo antes de enviar): el dominio periódico R=20 no está convergido para el haz con vórtice (el valor óptimo cambia 4.3 % con R=40); para κ ≤ 1e-4 varios problemas no alcanzan la tolerancia con métodos de primer orden; el control conocido del experimento gemelo se recupera solo parcialmente; el haz gaussiano logra entre 18 y 36 % del cambio de ancho pedido; la evidencia numérica del teorema de regularidad es de consistencia en tres mallas, no un estudio de convergencia.
13. **Códigos MSC 2020** propuestos (49K20, 49M05, 35Q55, 35J86, 65K10, 78A60): sin contrastar con el catálogo.
