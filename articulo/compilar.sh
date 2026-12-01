#!/usr/bin/env bash
# Compila el artículo en sus dos versiones y las copia con el nombre de la versión.
#   ./compilar.sh v1      -> articulo_v1.pdf (marcado en azul) y articulo_v1_limpio.pdf
# Requiere: texlive-latex-recommended texlive-latex-extra texlive-science
#           texlive-bibtex-extra texlive-fonts-recommended lmodern latexmk
set -euo pipefail
cd "$(dirname "$0")"
V="${1:-v1}"
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
cp main.pdf "articulo_${V}.pdf"
# versión limpia: mismo fuente, con \versionlimpia definido (apaga \ifmarcas)
latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=main_limpio \
        -pdflatex='pdflatex %O "\def\versionlimpia{1}\input{%S}"' main.tex
cp main_limpio.pdf "articulo_${V}_limpio.pdf"
echo "OK: articulo_${V}.pdf  articulo_${V}_limpio.pdf"
