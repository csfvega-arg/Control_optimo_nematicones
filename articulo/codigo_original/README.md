# Código original (Colab)

Copias de los notebooks de Colab tal como estaban el 1/12/2026. Solo se les quitaron los metadatos de procedencia de Drive.

| Archivo | Contenido |
|---|---|
| `evolucion_u_con_q_dado_arreglado.ipynb` | Flecha 1: resuelve (u, θ) dado q y guarda u(ζ) en `solufinal.npy`. Hoy está configurado con `q_recta_sen` y q(ζ)=7. |
| `baseline_arreglado_utarget_experimento1.ipynb` | Las cuatro flechas y el lazo exterior. u₁ se carga de `solufinal.npy` (generado con q≡5), κ=0.1, q(ζ)=5, arranca desde `q_smooth`. |
| `baseline_arreglado_utarget_experimento3.ipynb` | Igual que el anterior, pero con q(ζ)=7 y arrancando desde `q_recta_sen` (el control que generó u₁). Hasta 20 ciclos exteriores. |
| `verificacion_gradiente/` | Chequeos del gradiente por diferencias finitas descritos en `../HALLAZGOS_INICIALES.md`. Usan solo numpy. |

El notebook base del que salen los experimentos (`baseline_arreglado`) no está incluido. Su código coincide con el de los experimentos 1 y 3, salvo por los parámetros y por cómo se construye u₁: el baseline genera u₁ con un `q_target` de dos bultos y usa κ=5.

**Importante:** la flecha 2 de estos notebooks tiene los errores descritos en `../HALLAZGOS_INICIALES.md`, y la flecha 4 corta antes de tiempo por el criterio de parada. El código corregido va en `articulo/codigo/`.
