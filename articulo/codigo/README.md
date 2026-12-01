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
python experiments/exp_00_verificacion.py      # E0 completo (N=128), ~1 min;  --quick para N=64
python run_all.py --quick                      # tests + todos los experimentos en baja resolución
python run_all.py                              # tests + todos los experimentos (resolución completa)
python run_all.py --pilot                      # además el piloto (experiments/piloto.py)
```

Con `--quick` las salidas van a `articulo/resultados/_quick/` y `articulo/figuras/_quick/` (no pisan los resultados
completos; no deben commitearse). Todas las rutas se resuelven con `pathlib` relativas a la raíz del repositorio. Los experimentos aceptan
`--quick`; `run_all.py` acepta `--skip-tests`, `--only <subcadena>` y `--pilot`.

## Estructura

```
articulo/codigo/
  ESPECIFICACION.md        especificación técnica (matemático del Grupo 1)
  NOTAS_PROGRAMADOR.md     desvíos, dudas y hallazgos del programador
  run_all.py               tests + experimentos
  nematicon_oc/
    config.py              Config (dataclass serializable a JSON)
    grid.py                malla transversal, símbolo sigma, productos internos, ControlMesh (mallas en z, rigidez K)
    state.py               flecha 1: RK4 con factor integrante (paso fijo h), elíptica
    adjoint.py             flecha 2: adjunto corregido (RK4 hacia atrás con paso 2h) + variantes INCORRECTAS de AMOP 2024
    gradient.py            flecha 3: ControlProblem (J_h, gradiente, Simpson por celda, gradiente de Sobolev, contadores)
    obstacle.py            flecha 4: PDAS, DST discreta/espectral, SOR proyectado, L-BFGS-B, Lie-Trotter del borrador, soluciones cerradas
    optim.py               fbsm_relajado, fbsm_armijo, spg_H1, lbfgsb, pg_L2_armijo
    problems.py            datos iniciales (vórtice, gaussiana), q_ref, construcción de objetivos
    diagnostics.py         masa, ancho RMS, intensidad pico, diferencias L2 entre mallas
    io_utils.py            params.json, logs, csv, tablas LaTeX
    plotting.py            estilo de figuras (PDF vectorial, paleta Okabe-Ito + estilos de línea)
  tests/                   pytest (38+ tests, ~30 s)
  experiments/
    exp_00_verificacion.py E0
    piloto.py              piloto para fijar parámetros (no es un resultado del artículo)
articulo/resultados/<experimento>/   params.json, log.txt, csv/npz
articulo/resultados/tablas/*.tex     tablas (solo el entorno tabular; el epígrafe va en el artículo)
articulo/figuras/*.pdf               figuras
```

Convenciones: producto interno real `<f,g> = Re ∫ conj(f) g` con regla del rectángulo `dx²·Σ`; control P1 con
valores nodales `q_0..q_nc`; `nz` múltiplo de `4·nc`. El adjunto se integra con paso `H = 2h` sobre el estado
almacenado y `G = <y,θ>` se integra con Simpson por celda de control. Detalles en `ESPECIFICACION.md`.

## Correspondencia artículo <-> script <-> resultados

| Elemento del artículo | Script | Carpeta de resultados |
|---|---|---|
| Tabla derivada direccional (FD vs adjunto corregido vs AMOP (44d,f) vs AMOP (38a,c)) | `experiments/exp_00_verificacion.py` | `resultados/exp_00_verificacion/directional_derivative.csv`, `resultados/tablas/e0_directional_derivative.tex` |
| Figura test de Taylor | idem | `figuras/e0_taylor.pdf`, `exp_00_verificacion/taylor.csv` |
| Tabla masa / residuo elíptico / orden vs `nz` | idem | `resultados/tablas/e0_mass_residual.tex`, `figuras/e0_state_order.pdf`, `state_vs_nz.csv` |
| Tabla flecha 4 vs soluciones cerradas | idem | `resultados/tablas/e0_arrow4_closed_form.tex`, `figuras/e0_arrow4_order.pdf`, `dst_vs_tridiagonal.csv` |
| Tablas/figuras Lie-Trotter vs PDAS y criterio de parada | idem | `resultados/tablas/e0_lie_trotter_{stop,error}.tex`, `figuras/e0_lie_trotter_{stop,error}.pdf`, `lie_trotter_*.csv` |
| Piloto (tiempos, escala del seguimiento, resolución, E1 corto, haz gaussiano) | `experiments/piloto.py` | `resultados/piloto/`, `figuras/piloto_*.pdf` |
| E1–E7 | (Fase 2, pendiente) | `resultados/exp_0X_*/` |
