"""Extrae el texto 'negro' de un .tex (quita \\nuevo{...} y \\begin{nuevobloque}...\\end{nuevobloque})
para compararlo con el borrador y con articulo/CAMBIOS.md (convencion de azul del PROTOCOLO).
Uso:  python3 extraer_negro.py ruta/al/archivo.tex > negro.txt
Limitaciones: asume macros \\nuevo{..} con llaves balanceadas; no expande otros macros."""
import re, sys

def quitar_nuevo(s: str) -> str:
    out, i = [], 0
    while i < len(s):
        if s.startswith(r'\nuevo{', i):
            j, depth = i + len(r'\nuevo{'), 1
            while j < len(s) and depth:
                depth += (s[j] == '{') - (s[j] == '}')
                j += 1
            i = j
        else:
            out.append(s[i]); i += 1
    return ''.join(out)

def main(path):
    s = open(path, encoding='utf-8').read()
    s = re.sub(r'(?<!\\)%.*', '', s)                              # comentarios
    s = re.sub(r'\\begin\{nuevobloque\}.*?\\end\{nuevobloque\}', '', s, flags=re.S)
    s = quitar_nuevo(s)
    s = re.sub(r'\n\s*\n+', '\n\n', s)
    print(s)

if __name__ == '__main__':
    main(sys.argv[1])
