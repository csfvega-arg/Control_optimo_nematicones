# Normas de JOTA: qué se pudo verificar y qué no (Grupo 1)

**Situación:** desde el entorno de trabajo no hay acceso a `link.springer.com` ni a `springernature.com`
(la red solo permite búsquedas web; no se pueden abrir las páginas). Ni el agente de estilo ni el matemático
pudieron leer las "Submission guidelines" vigentes de *Journal of Optimization Theory and Applications*
(Springer, revista 10957). **No se da por cierta ninguna norma de memoria.**

## Verificado (por resultados de búsqueda, 2026-12-01)

| Dato | Fuente |
|---|---|
| La revista es de Springer, identificador 10957; publica artículos de investigación, invitados, de revisión y notas técnicas | página de la revista en Springer (resultado de búsqueda `link.springer.com/journal/10957`) |
| Springer Nature distribuye la plantilla LaTeX general `sn-jnl`, con estilos de referencias `sn-mathphys-num` (numérico) y `sn-basic`, y pide enviar el `.bst`, el `.bib`, los fuentes y el PDF | resultados de búsqueda sobre la plantilla de Springer Nature |
| Una guía antigua de JOTA (2005) pedía resumen de 50–100 palabras y 4–5 palabras clave | resumen de un registro de biblioteca; **desactualizado**, no se usa como norma |

## NO verificado (hay que mirarlo en la página oficial antes de enviar)

- Estructura exigida (se asumió: secciones numeradas, "Introduction" primera y "Conclusions" última).
- Longitud del resumen (se escribió uno de 150–250 palabras) y cantidad de palabras clave (se pusieron 6).
- Si la MSC es obligatoria y en qué versión (se puso MSC 2020).
- Declaraciones obligatorias (se incluyeron: Funding, Competing interests, Data availability, Code availability).
- Estilo de citas (se usó numérico, lista alfabética) y si JOTA exige `sn-jnl` con `sn-mathphys-num`.
- Límite de páginas.

## Qué se hizo en el manuscrito

- Clase `article` con disposición equivalente (no se pudo descargar `sn-jnl.cls`; no está en TeX Live).
  El cuerpo no usa nada específico de la clase: para pasar a `sn-jnl` hay que reemplazar el preámbulo y el
  bloque de título/autores de `main.tex`.
- Queda como pendiente para la autora (o para quien tenga acceso a la web de Springer): descargar la plantilla,
  confirmar las normas de la lista anterior y ajustar el preámbulo. Está anotado en `PENDIENTES.md` cuando
  corresponda.
