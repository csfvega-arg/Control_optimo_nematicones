# CAMBIOS — registro de lo que es traducción fiel y de lo que es nuevo (Grupo 1)

Versión: v1. Archivos fuente: `main.tex` + `secciones/*.tex`. Convención (PROTOCOLO.md): todo lo nuevo o
modificado va en azul (`\nuevo{}`, `nuevobloque`, `\colornuevo`); en negro queda solo la traducción fiel
del borrador (`Control_Optimo_borrador.tex`) o texto que ya estaba en inglés en el borrador / en AMOP 2024.
Versión limpia: `pdflatex -jobname=main_limpio "\def\versionlimpia{1}\input{main.tex}"`.

## 1. Decisiones del matemático

### 1.1 Condiciones de borde de q (pedido explícito)

**Decisión: el artículo trata los dos casos en pie de igualdad**, con una notación unificada
(`\Qg ∈ {Q_ad, Q_ad^ζ}` y el espacio de variaciones `\Vz`): extremo final **libre** (el marco de AMOP 2024,
condición natural `q̇*(ζ) = 0`) y extremo final **fijo** (`q(ζ) = q_ζ`, el del borrador). Todos los teoremas
(condiciones necesarias, existencia/unicidad del subproblema, regularidad, convergencia del algoritmo) y el
código valen para ambos.

Justificación:
1. AMOP 2024 demostró existencia y condiciones necesarias para el extremo libre; el borrador pasó al extremo
   fijo "para caracterizar unívocamente q*". Esa motivación no es necesaria: la unicidad del minimizador de `V`
   solo usa `q(0) = q0` (convexidad estricta en `q̇`), así que vale igual con extremo libre (Prop. 4.1).
2. El conjunto con extremo fijo es un convexo cerrado de H¹ contenido en el de AMOP: la existencia de óptimo y
   las condiciones necesarias se trasladan sin cambios (variaciones con `δq(ζ) = 0`). Se dice explícitamente
   en la Sección 2.
3. Con extremo libre aparece el término de borde `2κ q̇(ζ) δq(ζ)`: la forma "distribucional" (44g) de AMOP no
   lo captura; por eso el teorema de condiciones necesarias se enuncia en forma **débil** (válida en ambos
   casos) y la condición natural `q̇*(ζ) = 0` se demuestra en el Teorema 4.4 (incluso cuando `q*(ζ)` está sobre
   una cota).
4. Físicamente ambos tienen sentido (nada fija el campo de polarización a la salida; o bien la celda debe
   empalmar con una sección de polarización prescrita). No hace falta elegir uno para que el artículo sea correcto.
5. El Coordinador fijó (decisión D2 de `ESTADO_PROYECTO.md`) el extremo fijo como caso principal, a confirmar
   por la autora. El tratamiento unificado es compatible con D2: en los experimentos se indica en cada caso qué
   conjunto se usa, y **cuál de los dos se presenta como "principal" es solo una cuestión de redacción** (Remark 2.2)
   que la autora puede cambiar sin tocar ningún resultado.

### 1.2 Hipótesis nueva en el Teorema C¹+C² (corrección matemática)

El enunciado del borrador (ii)–(iii) es **falso** si el valor prescrito de q en un extremo está sobre una cota,
y (ii) es falso en los extremos `a_i = 0` / `b_i = ζ` (ahí las variaciones se anulan y no hay información sobre
`q̇*`). Contraejemplo: extremo fijo, `g ≡ 0`, `q0 < q_ζ = M`: la solución es la recta, que llega a `M` con
pendiente no nula. Se agregó la hipótesis `m < q0 < M` (y `m < q_ζ < M` en el caso fijo), se restringió (ii) a
`a_i > 0`, `b_i < ζ`, y se agregó el Remark 4.11 con el contraejemplo.

### 1.3 Plantilla

No se pudo obtener `sn-jnl.cls` (sin acceso a la web de Springer ni a CTAN desde el entorno; no viene en
TeX Live). Se usa `article` 11pt con disposición equivalente (título, autores y afiliaciones, resumen,
Keywords, MSC 2020, secciones numeradas, Introduction primera y Conclusions última, Declarations, referencias
numeradas en orden alfabético con `natbib` + `abbrvnat`). El cuerpo no usa nada específico de la clase, así que
pasar a `sn-jnl` es cambiar el preámbulo. Las normas de JOTA no pudieron verificarse en la página oficial
(ver `NORMAS_JOTA.md`).

### 1.4 Otras decisiones de redacción
- La figura de las cuatro flechas se dejó en blanco y negro (el borrador usaba azul/violeta/cian para `q`,
  `u`, `p`; el azul queda reservado para marcar texto nuevo).
- Los seis listados de pseudocódigo del borrador (`T_gamma`, `T_omega`, `R`, casos particulares, problemas (A)
  y (B)) se reemplazaron por dos algoritmos compactos (Algoritmos 1 y 2) y por las fórmulas del RK4 con factor
  integrante en el texto. El contenido de esos listados está en el código (`articulo/codigo/`).
- Notación: se conserva `q*` (asterisco) del borrador para la solución del subproblema con `g` dado y `q⋆`
  (estrella, como AMOP) para el control óptimo; se aclara al comienzo de la Sección 4.

## 2. Texto en negro: correspondencia con el borrador

| Lugar en el artículo | Origen en el borrador | Tipo |
|---|---|---|
| §2: sistema (2.2), `Q_ad`, `u[q,u0]`, problema variacional y `J` | Introducción del borrador (ya en inglés; proviene de AMOP §1) | copia fiel |
| §2: definición (2.4) de `Q_ad^ζ` | Sec. 2 del borrador, ec. (def: control set) | copia fiel |
| §3: frase "As a direct consequence…" y enunciado del Teorema 3.3 (estado, condición final) | Teorema 1 del borrador (ya en inglés) | copia fiel, salvo las ecuaciones del coestado y la condición de optimalidad (azul) |
| §4: frase "We will show that given g…" y problema (4.1) | Sec. 2 del borrador (ya en inglés) | copia fiel |
| §4: Proposición 4.1 y su demostración | Proposición 1 del borrador (castellano) | traducción fiel |
| §4: Proposición 4.2 y su demostración | Proposición 2 del borrador (castellano) | traducción fiel |
| §4: Corolario 4.3 y frase siguiente | borrador (ya en inglés) | copia fiel |
| §4.1: definición de `A(q)`, Teorema 4.4 (i)–(iv) | "Regularidad", Teorema C1+C2 (castellano) | traducción fiel + añadidos en azul |
| §4.1: Lemas 4.6, 4.7, 4.8, 4.10 y demostraciones | Lemas `ddq`, `eta`, `dotq = 0` y lema C¹ del borrador (castellano) | traducción fiel + correcciones en azul |
| §6: párrafo "To solve this problem numerically we use an indirect method…" | borrador, Sec. 3 (castellano) | traducción fiel |
| §6: Figura 1 (diagrama de cuatro flechas) | figura del borrador | misma figura; ecuaciones del coestado corregidas (azul); sin colores |
| §6.1 "Spectral Runge-Kutta…": ecuaciones (6.1)–(6.4) y texto | borrador (castellano + inglés) | traducción/copia fiel |
| §6.2 "Coupled systems": forma general, `R`, cambio de variables para el sistema hacia atrás | borrador (castellano + inglés) | traducción/copia fiel |
| §6.4 "Computation of q": penalización, flujo de gradiente, problemas (A) y (B), serie de senos, solución explícita de (B) | borrador (ya en inglés) | copia fiel, con los cambios marcados en azul |

Todo lo demás (título, resumen, introducción, recordatorio de AMOP, Prop. 3.1 y su demostración, Corolario 3.2,
observaciones, fórmula de proyección, Lema 4.9, demostración del Teorema 4.4, Remarks, toda la Sección 5,
§6.3, Algoritmos 1 y 2, experimentos, conclusiones) es **nuevo** y va en azul.

## 3. Cambios puntuales sobre texto traducido (marcados en azul dentro de pasajes negros)

Erratas de HALLAZGOS §5 y otras detectadas al verificar:

1. **Teorema 3.3 (Teorema 1 del borrador):** ecuaciones del coestado corregidas:
   `i p_z = −½∇²p − 2pθ* − 2i u* y`, `ν∇²y − q* y = −2 Im(ū* p)`; condición de optimalidad en forma débil
   (válida con extremo libre o fijo). Verificado: deducción propia (Prop. 3.1), `gradcheck.py`, y un chequeo
   independiente con el modelo tangente (`codigo/verificacion_independiente/tangent_check.py`: identidad adjunta
   con error relativo 2·10⁻¹⁴).
2. **Sec. 4, primera frase:** `g(t)` → `g(z)`.
3. **Prop. 4.1, demostración:** "por el lema de Fatou" → semicontinuidad inferior débil de la norma (Fatou no
   aplica a convergencia débil); límites escritos sobre la subsucesión; las dos funciones minimizantes pasan a
   llamarse `q^a, q^b` (en el borrador `q_0, q_1`, que chocaba con el dato `q_0`); se agrega que la unicidad
   usa `q^a(0) = q^b(0)`.
4. **Prop. 4.2:** `η ∈ H¹₀` → `η ∈ V` (espacio de variaciones del caso que corresponda); se define `T(η)`
   (el borrador lo usaba sin definirlo: la definición estaba comentada).
5. **Lema 4.6:** entornos intersecados con `[0,ζ]`; derivadas laterales en los extremos.
6. **Lema 4.8 (q̇*(b_i⁻) = 0):** "uniformemente continua en A(q*)" → Lipschitz en cada componente (que es lo
   que se usa); hipótesis `b_i < ζ`; `δ` además menor que `ζ − b_i` y tal que `q* > m` en el soporte de `η`
   (para que `q* − εη` sea admisible); `‖g‖` → `1 + ‖g‖` en el denominador (caso `g ≡ 0`); se cierra el hueco de
   la existencia del intervalo con `q̇* ≤ 0` (argumento elemental, sin circularidad); erratas
   `q̇*(b_i)` → `q̇*(b_i⁻)` y cota final `½ q*(b_i)` → `½ q̇*(b_i⁻)`.
7. **Lema 4.10 (C¹):** fórmula de Taylor con resto integral: `(z' − a_i)` → `(z − z')` en el integrando y
   `(z' − a_i)²` → `(z − a_i)²` en la cota; `a_i > z_0` → `a_i ≥ z_0`; `q̈` → `q̈*`; caso `z_0 = ζ` con extremo
   libre (usa el Lema 4.9 nuevo).
8. **Teorema 4.4:** hipótesis (4.9); (ii) restringido a extremos interiores y con la condición natural
   `q̇*(ζ) = 0` en el caso libre; (iii) ampliado a `W^{2,∞}` con `q̈* = −g χ_A`; (iv) enunciado con la hipótesis
   correcta (intervalos interiores), como `∫ g = 0`, más las condiciones de signo de `g` en el conjunto de
   contacto. La nota roja "ver si vale la pena dejarlo" se resolvió: se deja, corregido, porque da el
   multiplicador y sus signos (Remark 4.5), que es lo que usa el método de conjunto activo.
9. **§6.1:** "multiplicando por `i e^{iσz/2}`" → por `e^{iσz/2}` (la cuenta que sigue corresponde a eso);
   el dato de la ecuación elíptica genérica se llamaba `g` (chocaba con `g = ⟨y,θ⟩/κ`) → `ϱ`.
10. **§6.2:** se agregan `Γ`, `Ω` del coestado **corregido** y sus transformadas `Γ̃`, `Ω̃` (las de "Casos
    particulares" del borrador eran las del adjunto de AMOP).
11. **§6.4:** "barrier method" → "penalty method" (es una penalización exterior cuadrática); `Φ` → `Φ_pen`
    (para no chocar con el mapa `Φ` de la Sección 5); la función lineal `θ(z)` → `ℓ(z)` y `u = q − θ` →
    `ϖ = q − ℓ` (notas rojas "cambiar el nombre de u"); cita para Lie–Trotter (nota roja "poner cita");
    dato inicial del flujo artificial (nota roja "no falta decir cómo se toma q(z,0)"): el control actual;
    se agrega el límite `t → ∞` (solución exacta por serie de senos, con el factor `λ_k⁻²` que faltaba en el
    Algoritmo (A) del borrador) y la versión para extremo libre.
12. **Algoritmos del borrador:** las erratas (falta `λ_k⁻²` en (A); `M` por `m` en la rama `q < m` de (B);
    índice de suma de la DST inversa) desaparecen con los listados; el código nuevo las tiene bien
    (`codigo/nematicon_oc/obstacle.py`, testeado).

13. **Dos frases del borrador que no se tradujeron literalmente** (Teorema de condiciones necesarias):
    "where the last inequality is in the distributional sense" se reemplazó por la forma débil (3.x) del
    teorema y el Remark 3.4 (en azul), porque con extremo libre la forma distribucional omite el término de
    borde; y "We note that condition ... does not characterize univocally the optimal control q*. In order to
    do that, in the next section we will reduce the set of admissible controls" se eliminó, porque la
    unicidad del control para un coestado dado vale en los dos conjuntos admisibles (Prop. 4.1) y no requiere
    fijar `q(ζ)`; la discusión está en el Remark 2.2 (azul).
14. **"Schrödinger–Poisson" → "Schrödinger–elliptic"** (§6.2, en azul): el sistema acoplado tiene el operador
    `−ν∇² + q`, no es de Poisson.
15. **Retoques tipográficos de la traducción** (en negro, sin cambio de contenido): `q^{\star}` y `q^{*}`
    unificados en `q^{*}`; guiones ("forward--backward", "Runge--Kutta", "Lie--Trotter", "first-order");
    mayúsculas en los títulos de sección; ortografía americana.

## 4. Contenido nuevo (todo en azul)

- Título, resumen, palabras clave, MSC, introducción (motivación, trabajos previos, contribuciones).
- §2: notación, conjuntos admisibles unificados, Teorema 2.1 (resultados de AMOP que se usan), Remark 2.2.
- §3: Proposición 3.1 (adjunto corregido, con demostración completa), Corolario 3.2, demostración del
  Teorema 3.3, Remark 3.4 (forma distribucional y término de borde), **Remark 3.5 (corrección de AMOP 2024)**,
  Remark 3.6 (estructura hamiltoniana: `P = −ip` resuelve el linealizado homogéneo).
- §4: lectura como proyección H¹ y dependencia Lipschitz (4.3)–(4.5); Remark 4.5 (sistema de
  complementariedad); Lema 4.9 (condición natural); demostración del Teorema 4.4; Remark 4.11.
- §5 completa: el barrido adelante–atrás es un gradiente de Sobolev proyectado con paso `1/(2κ)`
  (Prop. 5.1), Algoritmo 1 (relajación con Armijo), Lema 5.2 (Lipschitz del gradiente reducido),
  Teorema 5.3 (descenso monótono, tasa sublineal del residuo, convergencia fuerte en H¹ de subsucesiones a
  puntos estacionarios), Remarks 5.4–5.5.
- §6.3: discretización completa y gradiente consistente; Algoritmo 2 (conjunto activo primal-dual);
  discusión de las limitaciones del esquema de penalización + Lie–Trotter.
- §7 (experimentos), toda nueva. Los experimentos 1 y 3 de los cuadernos originales **no se usan** (decisión D3
  del Coordinador: su convergencia la explicaban las condiciones de borde y el término `κ‖q̇‖²`, no el
  gradiente). Contenido: 7.1 datos; 7.2 verificación (orden del integrador, test de Taylor con el adjunto
  corregido y con los sistemas impresos en AMOP, problema de obstáculo contra soluciones cerradas, flujo
  penalizado del borrador); 7.3 protocolo de dos métodos independientes y marcas de convergencia; 7.4 gemelo;
  7.5 objetivos no alcanzables y papel de κ; 7.6 cotas activas; 7.7 objetivo físico (ancho del haz gaussiano);
  7.8 extremo libre (condición natural); 7.9 convergencia (N, n_z, n_c, tamaño de caja, dependencia de malla);
  7.10 comparación de métodos y barrido puro en función de κ.
  Todas las tablas se generan desde `resultados/` (`codigo/experiments/tablas_articulo.py` y los scripts
  `exp_0*.py`); el resumen completo de resultados, incluidos los que no salieron como se esperaba, está en
  `resultados/RESUMEN_RESULTADOS.md`.
- §8 (conclusiones y problemas abiertos) y declaraciones (financiamiento y dirección del repositorio quedan
  como marcadores para las autoras).

### 4.1 Resultados numéricos que conviene que las autoras conozcan (no son favorables, se informan tal cual)

- El experimento gemelo **no recupera** `q_ref` (error relativo 0.5–0.7): el dato final determina 1–2
  direcciones del control (autovalores del hessiano de seguimiento: 153, 2.4·10⁻², 1.8·10⁻⁴, …).
- El Algoritmo 1 (barrido relajado con Armijo, el que tiene teorema de convergencia) es monótono pero lento;
  en la práctica se usan SPG-H¹ y L-BFGS-B, y para κ ≤ 10⁻⁴ SPG-H¹ no converge dentro del presupuesto en
  varios casos (marcados con asteriscos en las tablas).
- El barrido puro (η = 1, el del borrador) solo converge para κ ≳ 65.
- Con el haz gaussiano se logra solo 18–36 % del cambio de ancho pedido.
- La caja `R = 20` de los cuadernos no está convergida respecto del tamaño del dominio: `J*` cambia 4.3 % al
  pasar a `R = 40` (0.3 % para `R = 30`). Las conclusiones cualitativas no dependen de eso.

## 5. Bibliografía

Ver `BIBLIOGRAFIA_VERIFICADA.md`. Solo se citan entradas verificadas; las que no se pudieron verificar se
quitaron del texto.

## 6. Cambios de v1 a v2 (ronda 1 de revisión)

Detalle punto por punto en `RESPUESTA_REVISION_v1.md`. Resumen de lo que cambia en el manuscrito:

- **Reorganización por extensión (decisión D9 del Coordinador).** Pasan a apéndices, sin cambios de contenido:
  - Apéndice A: la subsección del borrador "Computation of q" (flujo de gradiente penalizado con Lie–Trotter,
    antes §6.4), con su tabla y el párrafo de comparación que estaba en §7.2. **El texto que era traducción fiel
    del borrador sigue en negro**; lo agregado por nosotros sigue en azul. En el cuerpo (§6.3) queda un párrafo
    azul de resumen.
  - Apéndice B: la demostración del lema de la función de corte (Lema 4.7), que es traducción fiel del borrador
    (negro) y estándar.
  - Apéndice C: tablas secundarias (orden del integrador, problema de obstáculo contra soluciones cerradas,
    convergencia del control óptimo con la discretización, dependencia de malla), todas nuevas (azul).
  - Apéndice D (nuevo, azul): parámetros de los métodos de optimización, presupuestos y versiones de software.
- **Texto negro tocado en v2** (además de lo listado en §3): solo el Corolario 4.3, al que se agregó una
  aclaración en azul ("with g frozen; …"). Ninguna otra frase negra cambió de sentido.
- **Teoría (azul):** Remark 3.5 (lista completa de fórmulas de AMOP afectadas y frase sobre `T*`), Remark 3.6
  (condensado y precisado), Remark 4.11 (alcance de la última frase), Remark 5.4 (condición suficiente, α < 1/2,
  criterio local μ_max < 2κ marcado como formal), demostración del Lema 5.2 (cotas de AMOP escritas y
  dependencia de las constantes), §6.3 (ya no se afirma terminación finita del conjunto activo: solo lo
  observado).
- **Experimentos (azul):** protocolo §7.3 reescrito (qué cubre el teorema y qué no, parada de L-BFGS-B, regla
  de las marcas: una fila = un control); limitación del dominio `R = 20` declarada en §7.1 y Conclusiones;
  evidencia nueva del teorema de regularidad y de la condición natural (§7.6 y §7.8); espectro de
  Gauss–Newton recalculado; continuación en κ del gemelo; umbral del barrido puro acotado con κ intermedios;
  explicación del haz gaussiano corregida.
- **Resumen:** "converges, up to subsequences, to stationary points".
- **Bibliografía:** atribuciones de la Introducción corregidas; rango de páginas de *Nonlinearity* 31(4)
  restituido con la lista de referencias de AMOP 2024 como fuente.

## 7. Cambios de v2 a v3 (versión final)

Lista cerrada indicada por el Coordinador (D10, D11); detalle en `RESPUESTA_REVISION_v2.md`.

- **Extensión (D10).** La deducción del borrador sobre la inversión de la variable `z` para el sistema adjunto
  (§6.2, desde "Thus" hasta el sistema para `(V, Ψ)`) pasó al Apéndice C **sin cambios y en negro** (es
  traducción fiel). En el cuerpo quedan el cambio de variables (negro) y una frase azul que enuncia el sistema
  resultante y remite al apéndice. El apéndice empieza con una frase azul de enlace. Los apéndices quedan:
  A (flujo penalizado), B (lema de la función de corte), C (inversión de `z`), D (tablas adicionales),
  E (parámetros y software).
- **Símbolos.** El multiplicador de las cotas (Remark 4.5, §6.3, Algoritmo 2 y figura de las cotas activas) se
  llama ahora `ϑ` (antes `λ`, que chocaba con `λ_k` y `λ_±` del texto del borrador). **No se renombró ningún
  símbolo del texto negro.**
- **Texto azul precisado** (menores N1–N6, CN2, CN4–CN10 del Grupo 2 y una indicación del Coordinador):
  alcance de la limitación del dominio (§7.1, Conclusiones); recuperación "parcial" del control en la
  continuación en κ y su grado de convergencia (§7.4); casos frontera en el conteo de direcciones resueltas
  (§7.4); elección del caso (b) ("the first candidate", §7.6); ventana de ajuste y sensibilidad de la prueba de
  continuidad de `q̇` (§7.6); razón del ajuste cuadrático (§7.8); estimación directa de `μ_max` y distancia de
  κ = 65 al umbral lineal (§7.10); "up to subsequences, to stationary points" en las Conclusiones; presupuestos y
  tolerancias de los estudios de refinamiento y tiempos sin carga (Apéndice E).
- **Duplicación eliminada:** el párrafo sobre la dependencia de las iteraciones respecto de la malla del control
  queda solo en el Apéndice D.
- **Bibliografía:** `referencias.bib` contiene solo las 41 entradas citadas (se quitaron 13 entradas no
  citadas) y sus comentarios coinciden con `BIBLIOGRAFIA_VERIFICADA.md`.
- **Parche de cierre sobre v3 (pedido por el Coordinador tras la comprobación del Grupo 2):** errata en el
  título de Weinstein (1983) en `referencias.bib` ("Schrödinger", con la mayúscula protegida); una frase
  azul más en §7.6 que aclara que las ventanas de ajuste de 4 a 6 celdas no son aplicables al caso (a) con
  n_c = 100. Mismos nombres de archivo y misma versión.
