# Protocolo de trabajo: artículo de control óptimo en nematicones (destino: JOTA)

Este repositorio es **público**. No escribir en él datos personales, correos, identificadores de sesión ni credenciales.

## Objetivo

Terminar el artículo que continúa a *Sánchez de la Vega, Borgna, Rial, "Optimal Control for Optical Solitons in Nematic Liquid Crystals", Appl. Math. Optim. 90:31 (2024)* (`Paper AMOP publicado.pdf`). El borrador de partida es `Control_Optimo_borrador.tex`, donde se calcula numéricamente el control óptimo q(z). La revista de destino es *Journal of Optimization Theory and Applications* (JOTA).

## Roles

| Rol | Modelo / esfuerzo | Carpeta donde escribe |
|---|---|---|
| Coordinador | Fable 5.2 / alto | `ESTADO_PROYECTO.md` (raíz) |
| Grupo 1: matemático (líder del grupo) | Fable 5.2 / alto | `articulo/` |
| Grupo 1: programador (subagente) | Sonnet 5.5 / alto | `articulo/` |
| Grupo 1: estilo y formato (subagente) | Haiku 5.5 / medio | `articulo/` |
| Grupo 2: matemático revisor (líder del grupo) | Sonnet 5.5 / alto | `revision/` |
| Grupo 2: programador revisor (subagente) | Sonnet 5.5 / alto | `revision/` |

Cada grupo escribe **solamente** en su carpeta. Nadie modifica los archivos originales de la raíz (`Control_Optimo_borrador.tex`, `Paper AMOP publicado.pdf`). Los insumos iniciales están en `articulo/HALLAZGOS_INICIALES.md` y en `articulo/codigo_original/`.

## Archivos de estado

Cada grupo indica en qué etapa está su trabajo con un archivo de estado (formato clave: valor, una clave por línea).

**`articulo/ESTADO.md`** (lo escribe solo el Grupo 1):
```
version: v1
estado: EN_PROGRESO            # EN_PROGRESO | LISTA_PARA_REVISION | DEFINITIVA
pdf: articulo/articulo_v1.pdf
responde_a: ninguna            # o revision/revision_v1.md
actualizado: 2026-12-01T18:00Z
```

**`revision/ESTADO.md`** (lo escribe solo el Grupo 2):
```
version_revisada: v1
estado: EN_REVISION            # ESPERANDO | EN_REVISION | REVISION_TERMINADA
veredicto: CAMBIOS_REQUERIDOS  # APROBADO | CAMBIOS_MENORES | CAMBIOS_REQUERIDOS
informe: revision/revision_v1.md
actualizado: 2026-12-01T21:00Z
```

**`ESTADO_PROYECTO.md`** (lo escribe solo el Coordinador): ronda actual, decisiones tomadas, pendientes y, al final, la declaración `VERSION DEFINITIVA: vN`.

## Ciclo de trabajo

1. El Grupo 1 prepara la versión vN. Al terminar, compila el PDF, pone `estado: LISTA_PARA_REVISION` en `articulo/ESTADO.md`, hace push y avisa al Coordinador.
2. El Grupo 2 revisa vN y deja el informe en `revision/revision_vN.md`. Luego pone `estado: REVISION_TERMINADA` con su veredicto, hace push y avisa al Coordinador.
3. El Coordinador decide:
   - Si el veredicto es `CAMBIOS_REQUERIDOS` o `CAMBIOS_MENORES`, el Grupo 1 prepara v(N+1). Debe responder punto por punto en `articulo/RESPUESTA_REVISION_vN.md`.
   - Si el veredicto es `APROBADO`, el Grupo 1 genera la versión final y pone `estado: DEFINITIVA`.
4. Hay como máximo **3 rondas de revisión**. Si después de la tercera quedan observaciones, el Coordinador cierra la versión definitiva y las deja listadas en `articulo/PENDIENTES.md`.
5. El Coordinador verifica la versión definitiva y la declara en `ESTADO_PROYECTO.md`.

**Chequeo periódico:** cada 3 horas, cada grupo y el Coordinador reciben un recordatorio. Ante cada recordatorio, leen los archivos de estado (después de hacer `git pull`) y siguen con su parte. Si no les toca hacer nada, terminan sin hacer cambios. Cada sesión debe poder retomar el trabajo desde lo que está en el repo, aunque haya perdido su contexto (por ejemplo, después de un corte por límite de uso). Por eso conviene hacer commit y push seguido.

## Reglas comunes

- **Git:** se trabaja sobre `main`. Antes de cada push: `git pull --no-rebase origin main`. Nunca usar force push. Los commits deben ser pequeños y frecuentes, con mensajes descriptivos.
- **Idioma:** el artículo va en **inglés**. Los informes, archivos de estado y notas van en castellano.
- **Texto nuevo en azul:** todo lo que introduzca el Grupo 1 en el artículo va en azul. Se usan los macros `\nuevo{...}` (en línea) y `\begin{nuevobloque}...\end{nuevobloque}` (bloques), definidos con un interruptor `\ifmarcas`. Con ese interruptor se compila una versión marcada (azul) y otra limpia.
  - Lo que se escribe en azul es: contenido nuevo, correcciones, demostraciones o pasos nuevos, secciones, figuras y tablas nuevas, y cualquier cambio de redacción sobre el texto original.
  - Lo que queda en negro es solo la **traducción fiel** al inglés de texto que ya estaba en el borrador o en el paper de AMOP. Esas traducciones se registran en `articulo/CAMBIOS.md`.
- **Integridad:** cada número, tabla o figura del artículo tiene que salir de un script en `articulo/codigo/`, con su salida guardada en `articulo/resultados/`. No se inventan resultados ni referencias bibliográficas: toda cita debe existir y estar verificada.
- **Autoría:** el bloque de autores queda provisorio (en principio, los autores del paper de AMOP) con un comentario `% TODO: confirmar autores y afiliaciones`. La decisión es de la autora.
