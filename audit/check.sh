#!/bin/bash
set -eu
pdflatex --version | head -1
python3 -c "import reportlab,sys; print(sys.version, reportlab.Version)"
python3 /trusted/build.py /candidate/manuscript.tex /work/built.pdf
python3 /trusted/audit/compare.py /candidate/manuscript.pdf /work/built.pdf
python3 /candidate/check/run.py
