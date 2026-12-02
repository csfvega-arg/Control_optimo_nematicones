# Respuesta a la revisión de v2 (`revision/revision_v2.md`)

Versión que responde: **v3, versión final** (`articulo/articulo_v3.pdf`, `articulo/articulo_v3_limpio.pdf`).
Veredicto de la ronda 2: APROBADO, con 15 menores (N1–N6 del matemático revisor; CN1–CN10 del programador
revisor) para cerrar en la versión final sin otra ronda. v3 = v2 + esa lista + la decisión D10 de extensión +
una precisión pedida por el Coordinador. **Los 15 menores están hechos; no se agregó contenido fuera de la
lista.** Las referencias a secciones y apéndices usan la numeración de v3 (apéndices A–E).

## Menores del matemático revisor

**N1 — "does not affect the comparison of the methods".** HECHO. Conclusiones: "this limitation affects the
reported values; as far as we tested (twin problem and Gaussian beam), it does not alter the qualitative
features of the optimal controls" (se quitó "nor the comparison of the methods"). §7.1: "the influence of the
box was measured for the twin problem and for the Gaussian beam (Section 7.9)".

**N2 — Párrafo duplicado sobre la malla del control.** HECHO. Queda solo en el Apéndice D; en §7.9 hay una
frase de remisión.

**N3 — Sobrecarga de λ.** HECHO. Se renombró el multiplicador (texto nuestro, azul), no los símbolos del
borrador: ahora es `ϑ` en el Remark 4.5, en §6.3, en el Algoritmo 2, en el pie de la figura de las cotas
activas y en el rótulo del eje de esa figura (`figuras/e3_case_{a,b}.pdf`, regeneradas solo con el paso de
ensamblado; tablas y `summary.json` de `exp_03` sin cambios). `λ_k` y `λ_±` (texto negro) no se tocaron.
Anotado en `CAMBIOS.md` §7.

**N4 / CN4 — "can be extracted", segundo decimal y escala del 2·10⁻⁸.** HECHO (§7.4). "The control can
nevertheless be partially recovered at the cost of letting κ→0"; `e_rel = 0.25, 0.11, 0.07`; se quitó el
"2·10⁻⁸" y en su lugar se da el grado real de convergencia con escala: ρ se redujo, respecto de su valor en el
arranque de cada κ, solo por los factores 2·10⁻³, 5·10⁻³ y 0.24; "these controls must be regarded as
approximate minimizers, and the last value of e_rel is not stabilized". Sigue dicho que κ = 10⁻⁷ paró por
presupuesto.

**N5 / CN5 — "in agreement with the prediction".** HECHO (§7.10), con salida propia nueva
(`codigo/experiments/exp_07b_mumax.py` → `resultados/exp_07_barrido/mu_max.json`): `μ_max` calculado
directamente por iteración de potencias sobre diferencias centradas del gradiente en los controles límite del
barrido da 131.81 (κ = 80) y 131.34 (κ = 100), frente a 2κc = 131.82 y 131.34. El texto dice ahora que 2κc
*estima* `μ_max`, que el cálculo directo coincide, que κ = 65 está solo 1.4 % por debajo del umbral lineal
`μ_max/2 ≈ 66`, y que el experimento muestra "fails for κ ≤ 65 and converges for κ ≥ 80 … without locating
the threshold more precisely".

**N6 / CN6 — Ventana de ajuste y sensibilidad de la prueba de C¹.** HECHO (§7.6), con salida propia nueva
(`resultados/exp_09_regularidad/part_a_ventanas.json`). El texto declara la ventana de tres celdas, da la
sensibilidad real (un salto de q̇ menor que ≈ gΔ/2, es decir 8, 4 y 2 en las tres mallas del caso (a), no se
distingue; el valor ajustado es de ese tamaño en la malla gruesa y 0.2–0.7 veces ese tamaño en las otras dos)
y la dependencia de la ventana (con 4–6 celdas el cero queda a ≤ 0.4 celdas en n_c = 200 y 400, pero hasta a
1.3 celdas en n_c = 100 del caso (b)). Nuestros valores por ventana (0.47 / 0.64 / 0.92 / 1.34) coinciden con
los del revisor. Se quitó la frase "would detect a discontinuity … of the size of the slopes in the layers".

## Menores del programador revisor

**CN1 — README.** HECHO. 54 tests (~35 s); tiempos de `--quick`: 394–432 s con 4 procesos (medidos por
nosotros) y la nota de que el Grupo 2 midió 1203 s en secuencial con carga.

**CN2 — "4.6–5.8".** HECHO: "between 4.5 and 5.8" (§7.8; mínimo 4.536 en `part_c.json`).

**CN3 — `ESPECIFICACION.md`.** HECHO: nota inicial que advierte que es el diseño inicial y remite a README,
notas del programador, resumen de resultados y `params.json`.

**CN4.** Ver N4.

**CN5.** Ver N5.

**CN6.** Ver N6.

**CN7 — κ = 10⁻² también es frontera.** HECHO (§7.4): "with two borderline cases: μ₂ = 1.2·2κ for κ = 10⁻² and
μ₃ = 0.9·2κ for κ = 10⁻⁴" (valores de `tablas/e1_gn_modes.tex`).

**CN8 — Tiempos sin carga.** HECHO, con medición propia (`codigo/experiments/tiempos.py` →
`resultados/tiempos_sin_carga.json`): en nuestra máquina, sin otros procesos y a un hilo, una evaluación de
costo y gradiente con n_z = 400 tarda 0.39 s (N = 64) y 1.52 s (N = 128), mediana de cinco corridas. El
Apéndice E da 0.4 s y 1.5 s y aclara las condiciones. (Los 0.16 / 0.61 s del revisor son de su máquina; los
1.3 s que figuraban para N = 128 eran una medición del piloto.)

**CN9 — Presupuestos y tolerancias de E9; terminación ABNORMAL.** HECHO: párrafo nuevo "Refinement studies" en
el Apéndice E (resolvedor por caso, tolerancias 10⁻⁹ / 10⁻⁸ sobre ρ, presupuestos 800 / 400, terminación
anormal de la búsqueda lineal de L-BFGS-B en el caso (b) con n_c = 400, valores finales de ρ y del gradiente
proyectado con su escala, presupuesto de la continuación en κ).

**CN10 — "the only candidate".** HECHO (§7.6): "case (b) is the first candidate in which both bounds became
active".

## Decisión de extensión (D10)

HECHO. La deducción de la inversión de `z` para el sistema adjunto (§6.2) pasó al Apéndice C, en negro y sin
cambios; en el cuerpo quedan el cambio de variables (negro) y una frase azul que enuncia el sistema resultante.
El haz gaussiano (§7.7) sigue en el cuerpo. Con esto y con N2, **el cuerpo termina en la página 35 (unas 34.7 páginas, Declaraciones incluidas) y el total es de
44 páginas** (clase `article`, 11 pt). No se llegó a las ≈ 33 previstas en D10: el traslado de §6.2 ahorra unas 0.8
páginas y N2 otras 0.25, pero las precisiones pedidas en N5, N6 y CN9 agregan cerca de 0.4 en el cuerpo, y en v2
el cuerpo ya terminaba en la página 35 (habíamos informado "34" contando solo hasta el comienzo de las
Conclusiones). No recortamos más, según lo indicado.

## Precisión del Coordinador

HECHO. Conclusiones: "we have proved the convergence, up to subsequences, to stationary points of its relaxed
version with an Armijo rule".

## Cierre

- `CAMBIOS.md` §7 (v2 → v3) y `PENDIENTES.md` al día (extensión, bibliografía, normas de JOTA, repositorio).
- `referencias.bib` contiene solo las 41 entradas citadas; `BIBLIOGRAFIA_VERIFICADA.md` regenerado: las 41 con
  estado verificado, con los campos omitidos anotados (DOI de *Nonlinearity* 2018; número de artículo y DOI de
  *Physica D* 2020; volumen y páginas de Hintermüller–Ito–Kunisch sin registro primario).
- `lmodern` figura en los requisitos de `compilar.sh` y del README.
- Después del último cambio de código o scripts: `python -m pytest tests -q` → 54 passed;
  `python run_all.py --quick --skip-tests --jobs 4` → 12 de 12 OK en 394 s (anotado en el README).
- Ninguna cifra de las tablas del artículo cambió de v2 a v3; las tablas `art_*.tex` se regeneran con
  `codigo/experiments/tablas_articulo.py`. Las cifras nuevas del texto (N5, N6, CN8) salen de los tres archivos
  de salida citados arriba.
- Sin TODO ni notas en rojo, salvo el `% TODO` de autoría de `main.tex` y los marcadores "[To be completed by
  the authors]" de financiamiento y dirección del repositorio.
- Pasada final de estilo: `INFORME_ESTILO_v3.md`. Compilación de las dos versiones sin errores ni
  referencias rotas; 7 hallazgos, de los que se aplicaron tres de redacción (orden de palabras en la frase de las
  Conclusiones; frase de tolerancias y presupuestos del Apéndice E; condiciones de la medición de tiempos). No se
  aplicó el que objetaba la base de comparación de ρ en la continuación en κ: en `exp_10_continuacion.py` el
  `rho0` de cada corrida es el valor de ρ en su arranque (7.7·10⁻⁵, 9.6·10⁻⁶ y 1.2·10⁻⁶ para κ = 10⁻⁵, 10⁻⁶,
  10⁻⁷), como dice el texto. El valor ρ(q≡5) = 3.8·10⁻⁴ del Apéndice E sale de
  `resultados/exp_03_restricciones/solve_b_N128.json`.

## Lo que no se pudo cerrar

Nada de la lista. Sigue fuera de nuestro alcance, y queda en `PENDIENTES.md` para las autoras: normas y
plantilla de JOTA (no verificables desde este entorno), autoría y afiliaciones, financiamiento, dirección del
repositorio, datos bibliográficos de dos trabajos propios, derechos de redistribución del PDF de AMOP, y la
decisión sobre una eventual fe de erratas.
