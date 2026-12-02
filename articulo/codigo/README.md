# Código del artículo: control óptimo en nematicones

Paquete Python `nematicon_oc` (estado, adjunto **corregido**, gradiente, obstáculo 1D, optimizadores), tests y
scripts de experimentos. Todo número, tabla o figura del artículo sale de un script de `experiments/` y su salida
queda en `articulo/resultados/` (ver tabla de correspondencias abajo).

## Instalación y ejecución

Requisitos: Python >= 3.10, `numpy`, `scipy`, `matplotlib`, `pytest` (probado con numpy 2.5, scipy 1.18,
matplotlib 3.11, Python 3.13). No hay dependencias de `google.colab` ni de `seaborn`. Las tablas LaTeX usan
`booktabs`.

```bash
pip install numpy scipy matplotlib pytest
cd articulo/codigo
python -m pytest tests -q                      # ~30 s
python experiments/exp_00_verificacion.py      # E0 completo (N=128), ~2 min (medido: 118 s);  --quick para N=64
python run_all.py --quick                      # PRUEBA DE HUMO (ver abajo): tests + todos los experimentos en baja resolución
python run_all.py                              # tests + todos los experimentos (resolución completa)
python run_all.py --pilot                      # además el piloto (experiments/piloto.py)
```

**`--quick` es solo una prueba de humo**: usa N=32, presupuestos de 40–60 gradientes y mallas gruesas, los resultados NO están convergidos y no deben interpretarse (p. ej. el cociente |q̇(ζ)|/(Δ|g(ζ)|/2) de E8 sale ~0.23 en vez de ~0.99). Tiempo real medido de `python run_all.py --quick --skip-tests --jobs 4`: 432 s en 4 núcleos (secuencial: varias veces más; el Grupo 2 midió ≈1203 s en secuencial con la máquina cargada, yo no lo medí secuencial y sin carga); repetida después de los cambios de la ronda 2 (con `exp_09` y `exp_10`): los 11 scripts terminan OK en 406 s. Con `--quick` las salidas van a `articulo/resultados/_quick/` y `articulo/figuras/_quick/` (no pisan los resultados
completos; no deben commitearse). Todas las rutas se resuelven con `pathlib` relativas a la raíz del repositorio. Los experimentos aceptan
`--quick`; `run_all.py` acepta `--skip-tests`, `--only <subcadena>` y `--pilot`.

## Estructura

```
articulo/codigo/
  ESPECIFICACION.md        especificación técnica (matemático del Grupo 1)
  NOTAS_PROGRAMADOR.md     desvíos, dudas y hallazgos del programador
  run_all.py               tests + experimentos (--quick, --only, --jobs N, --pilot)
  nematicon_oc/
    config.py              Config (dataclass serializable a JSON)
    grid.py                malla transversal, símbolo sigma, productos internos, ControlMesh (mallas en z, rigidez K)
    state.py               flecha 1: RK4 con factor integrante (paso fijo h), elíptica
    adjoint.py             flecha 2: adjunto corregido (RK4 hacia atrás con paso 2h) + variantes INCORRECTAS de AMOP 2024
    gradient.py            flecha 3: ControlProblem (J_h, gradiente, Simpson por celda, gradiente de Sobolev, contadores)
    obstacle.py            flecha 4: PDAS, DST discreta/espectral, SOR proyectado, L-BFGS-B, Lie-Trotter del borrador, soluciones cerradas
    optim.py               fbsm_relajado, fbsm_armijo (arranque en caliente por defecto), spg_H1, lbfgsb, pg_L2_armijo, production_solve
    problems.py            datos iniciales (vórtice, gaussiana), q_ref, objetivos (u[q](zeta), dilatación espectral)
    diagnostics.py         masa, ancho RMS, intensidad pico, diferencias L2 entre mallas
    io_utils.py            params.json, logs, csv, tablas LaTeX
    plotting.py            estilo de figuras (PDF vectorial, paleta Okabe-Ito + estilos de línea)
  tests/                   pytest (54 tests, ~35 s)
  experiments/             exp_00 ... exp_08 y piloto.py (ver tabla)
articulo/resultados/<experimento>/   params.json, log.txt, csv/json/npz (las corridas costosas se cachean en solve_*.{json,npz})
articulo/resultados/tablas/*.tex     tablas (solo el entorno tabular, con booktabs; el epígrafe va en el artículo)
articulo/resultados/RESUMEN_RESULTADOS.md   números clave por experimento (con ruta de origen)
articulo/figuras/*.pdf               figuras
```

Convenciones: producto interno real `<f,g> = Re ∫ conj(f) g` con regla del rectángulo `dx²·Σ`; control P1 con
valores nodales `q_0..q_nc`; `nz` múltiplo de `4·nc`. El adjunto se integra con paso `H = 2h` sobre el estado
almacenado y `G = <y,θ>` se integra con Simpson por celda de control. Detalles en `ESPECIFICACION.md`.

Protocolo de optimización de los experimentos: se resuelve siempre con **dos métodos independientes** desde `q ≡ 5`
(`spg_H1` y `lbfgsb`), criterio de parada común `ρ(q) = 2κ‖Φ(q)−q‖_K ≤ rtol·ρ(q_ini)` (rtol = 1e-6 salvo E5(v):
1e-3) o presupuesto de gradientes (se declara en cada `params.json`); el "óptimo calculado" es el de menor `J` y se
reporta la discrepancia entre ambos controles.

## Verificación final (Fase 4)
Tras el último cambio de código: `python -m pytest tests -q` → **54 passed en 34.7 s**; `python run_all.py --quick --skip-tests --jobs 4` → **12 de 12 experimentos OK, 394 s (6 min 34 s)** en 4 núcleos.
Tiempos de una evaluación costo+gradiente sin carga (1 hilo, nz=400, nc=100): ver `resultados/tiempos_sin_carga.json` (N=64: 0.39 s; N=128: 1.52 s).

## Tiempos de referencia (1 hilo; N=64 / 128 / 256)
Un gradiente completo (estado + adjunto, nz=400): 0.41 s / 1.3 s / 7.4 s; un estado solo: 0.24 / 0.97 / 3.9 s.
La memoria del estado almacenado a N=256 es ~0.7 GB por proceso. Los tiempos reales de cada experimento están en
`resultados/RESUMEN_RESULTADOS.md` y en los `params.json` (`wall_s`).

## Ejecución en paralelo
`python run_all.py --jobs 4` lanza los experimentos como procesos independientes (E5 espera a E4; E6 y E8 a E1 y E2).
Los experimentos costosos aceptan además subconjuntos de casos para repartir en varios procesos y un ensamblado final:

```bash
python experiments/exp_01_gemelo.py --cases N64_1e-03,N64_1e-04     # resolver solo esos casos (cache en resultados/exp_01_gemelo/)
python experiments/exp_01_gemelo.py --assemble-only                 # tablas y figuras con lo cacheado
# análogos: exp_02_kappa.py --cases a_1e-02,...; exp_03_restricciones.py --stage {explore,solve_a,solve_b,refine,assemble};
#           exp_04_fisico.py --stage {explore,solve,assemble} --cases w3_1e-03,...; exp_05_convergencia.py --part {i,ii,iii,iv,v,assemble} --item k;
#           exp_06_metodos.py --problem A|B; exp_08_libre.py --cases e1_1e-03,... | refine
```

## Parámetros de los optimizadores
Leídos del código (`optim.py`) y volcados a `articulo/resultados/parametros_optimizadores.json` por `experiments/parametros_optimizadores.py`:

* **Criterio de parada común**: `ρ = 2κ‖Φ(q)−q‖_K ≤ rtol·ρ(q_ini)` (rtol = 1e-6; 1e-3 en E5(v); 1e-9 en E9(b) y 1e-8 en E9(c)) o presupuesto de gradientes.
* **`spg_H1`**: memoria de la búsqueda no monótona 10; constante de Armijo γ = 1e-4; paso espectral de Barzilai–Borwein
  `τ = Δqᵀ K Δq / Δqᵀ Δgrad` acotado a `[1e-10, 1e10]` (si `Δqᵀ Δgrad ≤ 0`, `τ = 1e10`); paso inicial `τ₀ = 1/(2κ)`; búsqueda lineal por
  interpolación cuadrática salvaguardada (`λ_nuevo ∈ [0.1, 0.9] λ`; falla si `λ < 1e-14`).
* **`lbfgsb`** (scipy, gradiente euclídeo sobre los valores nodales libres, cotas `[m, M]`): `maxcor = 20`, `ftol = 1e-16`, `gtol = 1e-14`;
  corta por el criterio común vía `StopIteration` en el callback, o por presupuesto (`maxfun`).
* **`fbsm_armijo`**: constante de Armijo σ = 1e-4; retroceso por mitades; primer ensayo `min(1, 2η_prev)` (`η_prev = 1` al inicio; `warm_start=False`: 1);
  `η_min = 1e-12`; parada por el criterio común, por dirección de no descenso o por `η < η_min`.
* **`pg_L2_armijo`**: σ = 1e-4; `α₀ = Δ/(8κ)`, ensayo `2α_prev` y retroceso por mitades.
* **Presupuestos (gradientes por método)**: E1 1500 (N=64) y 800 (N=128); E2 400; E3 800 (N=128; exploración 250, refinamientos 300); E4 400; E5(iii) 800, (iv) 400, (v) 300; E6 600;
  E7s 60 iteraciones (400 para κ = 50, 65, 80); E8 400; E9(b) 800 (L-BFGS-B con arranque de la malla anterior), E9(c) 400; E10 1500 por κ.
  Los valores efectivos de cada corrida están en su `params.json`.

## Correspondencia artículo <-> script <-> resultados

| Elemento del artículo | Script | Carpeta / archivos |
|---|---|---|
| E0: derivada direccional (FD vs adjunto corregido vs AMOP (44d,f), (38a,c); dos pares (q,u1)) | `exp_00_verificacion.py` | `resultados/tablas/e0_directional_derivative.tex`, `exp_00_verificacion/directional_derivative.csv` |
| E0: test de Taylor (κ=0 libre; κ=1e-2 fijo) | idem | `figuras/e0_taylor.pdf`, `figuras/e0_taylor_kappa.pdf`, `taylor*.csv` |
| E0: cruce con el Grupo 2 | idem | `exp_00_verificacion/cruce_grupo2.{json,txt}` |
| E0: masa / residuo elíptico / orden vs `nz` | idem | `tablas/e0_mass_residual.tex`, `figuras/e0_state_order.pdf` |
| E0: flecha 4 vs soluciones cerradas; Lie-Trotter vs PDAS | idem | `tablas/e0_arrow4_closed_form.tex`, `tablas/e0_lie_trotter_{stop,error}.tex`, `figuras/e0_arrow4_order.pdf`, `figuras/e0_lie_trotter_{stop,error}.pdf` |
| E1: experimento gemelo | `exp_01_gemelo.py` | `tablas/e1_{recovery,solvers}.tex`, `figuras/e1_{controls,history}.pdf`, `exp_01_gemelo/gn_spectrum.*` |
| E2: objetivo no alcanzable, curva L | `exp_02_kappa.py` | `tablas/e2_{a,b}.tex`, `figuras/e2_{lcurve,controls_a,controls_b}.pdf` |
| E3: restricciones activas | `exp_03_restricciones.py` | `tablas/e3_{contact,interior_integral,refinement}.tex`, `figuras/e3_case_{a,b}.pdf` |
| E4: haz gaussiano | `exp_04_fisico.py` | `tablas/e4_targets.tex`, `figuras/e4_{controls,width,profiles}.pdf`, `exp_04_fisico/exploracion*.{json,csv}` |
| E5: convergencia (i)-(v) | `exp_05_convergencia.py` | `tablas/e5_*.tex`, `figuras/e5_*.pdf` |
| E6: comparación de métodos | `exp_06_metodos.py` | `tablas/e6_methods.tex`, `figuras/e6_{J,rho}.pdf` |
| E7s: barrido puro vs κ | `exp_07_barrido.py` | `tablas/e7_sweep.tex`, `figuras/e7_rho.pdf` |
| E8: extremo libre | `exp_08_libre.py` | `tablas/e8_{free_end,end_slope}.tex`, `figuras/e8_controls.pdf` |
| E9: evidencia de regularidad (C¹ en el contacto, ∫g, condición natural con extremo libre) | `exp_09_regularidad.py` | `tablas/e9_*.tex`, `figuras/e9_qdot_contacto.pdf`, `exp_09_regularidad/part_{a,b,c}.json` |
| E10: continuación en κ del gemelo | `exp_10_continuacion.py` | `tablas/e10_continuacion.tex`, `figuras/e10_controles.pdf` |
| E7b: μ_max directo del hessiano de T (iteración de potencias, κ=80, 100) | `exp_07b_mumax.py` | `exp_07_barrido/mu_max.json` |
| E9 (a): sensibilidad del cruce por cero a la ventana (3–6 celdas) y g·Δ/2 | `exp_09_regularidad.py` | `exp_09_regularidad/part_a_ventanas.json` |
| Tiempos de una evaluación costo+gradiente sin carga (N=64, 128) | `tiempos.py` (con `run_all.py --pilot`, o solo) | `resultados/tiempos_sin_carga.json` |
| Parámetros de los optimizadores | `parametros_optimizadores.py` | `resultados/parametros_optimizadores.json` |
| Piloto (tiempos, escala del seguimiento, resolución, E1 corto, haz gaussiano) | `piloto.py` | `resultados/piloto/`, `figuras/piloto_*.pdf` |
| Tablas que usa el artículo (versiones cortas, con marcas de convergencia) | `tablas_articulo.py` (sin resolver EDP: lee los JSON/NPZ de `resultados/`) | `resultados/tablas/art_*.tex` |

## Tablas del artículo

Los scripts `exp_0*.py` escriben tablas completas (`resultados/tablas/e*_*.tex`). El artículo usa, para la mayoría de los
experimentos, las versiones cortas `resultados/tablas/art_*.tex`, que se generan a partir de los mismos resultados guardados:

```bash
python experiments/tablas_articulo.py      # después de run_all.py; tarda segundos
```

## Compilar el artículo (las dos versiones)

Desde `articulo/` (requiere TeX Live con `latexmk`, `pdflatex`, `bibtex`; en Debian/Ubuntu:
`apt-get install texlive-latex-recommended texlive-latex-extra texlive-science texlive-bibtex-extra texlive-fonts-recommended lmodern latexmk`):

```bash
./compilar.sh v1     # genera articulo_v1.pdf (lo nuevo en azul) y articulo_v1_limpio.pdf (todo en negro)
```

La versión limpia usa el mismo fuente con `\def\versionlimpia{1}`, que apaga el interruptor `\ifmarcas` de `main.tex`.
Las dependencias de Python están en `requirements.txt` (`pip install -r requirements.txt`).

