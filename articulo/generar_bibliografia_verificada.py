#!/usr/bin/env python3
"""Genera BIBLIOGRAFIA_VERIFICADA.md: una fila por referencia CITADA en el artículo (según main.aux),
con el estado de verificación tomado de INFORME_ESTILO_v1.md y las verificaciones adicionales del
matemático (diccionario EXTRA). Uso: python3 generar_bibliografia_verificada.py  (después de compilar)."""
import re, pathlib
here = pathlib.Path(__file__).parent
aux = (here / "main.aux").read_text()
cited = []
for m in re.finditer(r"\\citation\{([^}]*)\}", aux):
    for k in m.group(1).split(","):
        if k not in cited:
            cited.append(k)
rows = {}
for line in (here / "INFORME_ESTILO_v1.md").read_text().splitlines():
    if line.startswith("| ") and not line.startswith("| Clave") and not line.startswith("|---"):
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) >= 5:
            rows[c[0]] = c
bib = (here / "referencias.bib").read_text()
def field(key, name):
    i = bib.find("{" + key + ",")
    if i < 0:
        return ""
    j = bib.find("\n}\n", i)
    m = re.search(name + r"\s*=\s*\{(.*)\},?\s*$", bib[i:j], re.M)
    return m.group(1) if m else ""
# Verificaciones adicionales hechas por el matemático (búsquedas web del 2026-12-01 o el PDF de AMOP)
EXTRA = {
 "SanchezBorgnaRial2024": "DOI, volumen y número de artículo leídos en la primera página del PDF publicado (`Paper AMOP publicado.pdf`).",
 "MacNeilSmythAssanto2014": "DOI tal como figura en la lista de referencias del PDF de AMOP 2024 (ref. [9]).",
 "BorgnaPanayotarosRialSanchez2018": "Páginas 1535–1559 y DOI confirmados en el registro de la Biblioteca Digital (bdu.siu.edu.ar).",
 "HintermullerItoKunisch2002": "Volumen 13(3), pp. 865–888 y DOI confirmados (registro Scilit).",
 "BarzilaiBorwein1988": "Autores, volumen 8, pp. 141–148 y DOI confirmados (Wikipedia y Bohrium).",
 "Khoo2007": "Título de la 2.ª edición: \"Liquid Crystals\" (catálogo de Wiley, ISBN 978-0-471-75153-3).",
 "Peccianti2012Nematicons": "Se quitó el campo `number` (no verificado); DOI según ADS.",
 "Goldstein1964": "Se quitó el campo `number` (no verificado).",
 "Trotter1959": "Se quitó el campo `number` (no verificado).",
}
out = ["# Bibliografía verificada (solo las referencias citadas en el artículo)", "",
       "Generado por `generar_bibliografia_verificada.py` a partir de `main.aux`, `referencias.bib`,",
       "la tabla de `INFORME_ESTILO_v1.md` (verificación por búsqueda web del agente de estilo) y las",
       "verificaciones adicionales del matemático. No hubo acceso a las páginas de las editoriales ni a Crossref;",
       "la verificación es por resultados de búsqueda (índices, repositorios, URL de DOI). Las referencias que no",
       "se pudieron verificar se quitaron del texto (p. ej. Feng–Zhao 2016: volumen y páginas sin confirmar).", "",
       "| Clave | Año | DOI / ISBN | Estado (agente de estilo) | Fuente | Verificación adicional |", "|---|---|---|---|---|---|"]
for k in cited:
    r = rows.get(k)
    estado = r[1] if r else "(no figura en el informe)"
    fuente = r[4] if r else ""
    ident = field(k, "doi") or field(k, "isbn")
    out.append(f"| {k} | {field(k,'year')} | {ident} | {estado} | {fuente} | {EXTRA.get(k,'')} |")
out += ["", f"Total de referencias citadas: {len(cited)}."]
(here / "BIBLIOGRAFIA_VERIFICADA.md").write_text("\n".join(out) + "\n")
print(len(cited), "citadas;", [k for k in cited if k not in rows], "sin fila en el informe")
