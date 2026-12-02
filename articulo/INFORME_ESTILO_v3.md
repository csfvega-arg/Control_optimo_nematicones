# Informe de estilo y formato, v3 (comprobación final)

Alcance: los cambios de v2 a v3 listados en `CAMBIOS.md` §7. No se editó ningún `.tex`, `codigo/`, `resultados/`, `figuras/` ni `referencias.bib`. Sin commit ni push. Se regeneró `BIBLIOGRAFIA_VERIFICADA.md`.

## Hallazgos

| # | Gravedad | Archivo:línea | Texto actual | Corrección |
|---|---|---|---|---|
| 1 | ALTA | 07_experimentos.tex:78 | "Relative to its value at the corresponding initial guess, the stationarity measure $\rho$ was reduced only by the factors $2\cdot10^{-3}$, $5\cdot10^{-3}$ and $0.24$" | `exp_10_continuacion/summary.json` (campo `rho_over_rho0`) usa $\rho_0=\rho(q\equiv5)$, como define §7.3, no el punto inicial. Corregir: "Relative to $\rho_0=\rho(q\equiv5)$, the final stationarity measure is $2\cdot10^{-3}$, $5\cdot10^{-3}$ and $0.24$ for $\kappa=10^{-5}$, $10^{-6}$ and $10^{-7}$". |
| 2 | MEDIA | 09_apendices.tex:219 (Refinement studies) | "with the relative tolerance $10^{-9}$ on $\rho$ and a budget of $800$ gradient evaluations (case (b)) or $10^{-8}$ and $400$ (terminal value)" | Ambiguo. Corregir: "For case (b) the relative tolerance on $\rho$ is $10^{-9}$ and the budget $800$; for the terminal-value problems, $10^{-8}$ and $400$." |
| 3 | MEDIA | 09_apendices.tex:221 (Software) | "median of five runs in a single thread, with no other computation running; the experiments themselves were run with up to four processes in parallel" | `tiempos_sin_carga.json` documenta `workers=1`, mediana de 5 tras un calentamiento y carga media 0.64; no documenta "no other computation" ni los cuatro procesos paralelos. Sustituir "no other computation running" por "the machine otherwise idle (1-min load average 0.64)" y eliminar o documentar los procesos paralelos. |
| 4 | MEDIA | 09_apendices.tex:219 | "for comparison, $\rho(q\equiv5)=3.8\cdot10^{-4}$ for this problem" | Esa cifra no aparece en los JSON que revisé. Citar el archivo fuente o quitar la frase. |
| 5 | MEDIA | 08_conclusiones.tex:4 | "we have proved the convergence, up to subsequences, to stationary points of its relaxed version with an Armijo rule" | Orden de palabras confuso. Corregir: "we have proved that its relaxed version, with an Armijo rule, converges, up to subsequences, to stationary points". |
| 6 | BAJA | 09_apendices.tex (Apéndice C, primera frase, en azul) | "We give the computation mentioned in Section~\ref{sec:coupled}" | "mentioned" → "omitted". |
| 7 | BAJA | 07_experimentos.tex:78 | "the last one by the budget" con "1502" evaluaciones frente a un presupuesto de 1500 | Aclarar que el límite se comprueba tras cada iteración y que el conteo final es 1502 (o subir el límite). |

Resumen: ALTA 1, MEDIA 4, BAJA 2.

## Resultado de los 6 puntos

1. **Compilación.** Ambas versiones compilan (44 páginas). Sin errores, sin referencias ni citas indefinidas, sin "??" en el PDF. Overfull > 5 pt: ninguno. Underfull: dos (leves). Los auxiliares `main_limpio.*` están en `.gitignore`; no los borré (un intento de borrado fue bloqueado por el control de seguridad y no lo reintenté).
2. **Inglés de los pasajes cambiados.** Revisé §7.1, §7.4, §7.6, §7.8, §7.9, §7.10, 08 y los Apéndices C y E. Hallazgos 1, 2, 5, 6 y 7. El resto está bien redactado; el párrafo de continuidad de §7.6 es largo (122 palabras) pero claro.
3. **Símbolos y apéndices.** No quedan usos de `\lambda` como multiplicador: el multiplicador de cotas es ϑ en Remark 4.5, §6.3 (Algoritmo 2) y la leyenda de `fig:contact` (la figura ya dice ϑ/Δ). Los `λ_k` y `λ_±` que quedan en los Apéndices A y B son números de onda y longitudes de intervalo. Todas las referencias a apéndices usan `\ref` (ninguna letra escrita a mano).
4. **Cifras frente a sus fuentes.** Coinciden: μ_max = 131.8 (κ=80) y 131.3 (κ=100), umbral μ_max/2 ≈ 66 y κ=65 a 1.4 % por debajo (`mu_max.json`); gΔ/2 = 8.4, 4.2, 2.1 (media por malla) y cruces ≤ 0.4 celdas con ventanas de 4–6 en n_c = 200 y 400, y 1.34 ≈ 1.3 en n_c = 100 caso (b) (`part_a_ventanas.json`); e_rel 0.25, 0.11, 0.07 (`summary.json`); razón cuadrática 4.5–5.8 (`part_c.json`); tiempos 0.39 s ≈ 0.4 s y 1.52 s ≈ 1.5 s (`tiempos_sin_carga.json`); versiones Python 3.13, NumPy 2.5, SciPy 1.18 (coinciden). Discrepancia: hallazgo 1 (base de ρ). En `e1_gn_modes.tex` solo hay conteos; los cocientes μ₂ = 1.2·2κ (κ=10⁻²) y μ₃ = 0.9·2κ (κ=10⁻⁴) se derivan de μ₂ = 2.4·10⁻² y μ₃ = 1.8·10⁻⁴ del texto, no de la tabla.
5. **Formales.** Resumen: 244 palabras (≤ 250). Sin "Pending". Único "TODO": `main.tex:86` (autoría, permitido). Marcadores "[To be completed by the authors]" en `08_conclusiones.tex:13` (financiamiento) y en el repositorio (08:17), permitidos. Claves citadas: 41, todas resuelven; `referencias.bib` tiene 41 entradas y ninguna sin citar. `BIBLIOGRAFIA_VERIFICADA.md` regenerado: 41 citadas con estado verificado (34 "VERIFICADA", 1 "DOI y autores", 4 "Etapa 2", 2 "campos incluidos").
6. **Azul.** El negro del Apéndice C coincide con la transformación del borrador (sección de sistemas acoplados, "For the backward costate system ... transform the system in a forward problem"). La frase de enlace del apéndice está en azul. La versión limpia no tiene azul: el color solo entra por `\nuevo`, `nuevobloque` y `\colornuevo`, que quedan vacíos con `\versionlimpia`.

## Lo que no pude verificar

- El valor ρ(q≡5)=3.8·10⁻⁴ del hallazgo 4 no está en los JSON revisados.
- Que el experimento se haya corrido con cuatro procesos paralelos (hallazgo 3) no está documentado en los archivos revisados.
- Las figuras no revisadas en esta ronda (solo `fig:contact`, que ya dice ϑ).
