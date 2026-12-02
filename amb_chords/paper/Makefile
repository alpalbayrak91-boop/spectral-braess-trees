# Build: make   (needs pdflatex + bibtex; tables are regenerated from ../data first)
PY ?= python3
all: main.pdf
tables:
	cd ../scripts && $(PY) makale_tablolar.py
main.pdf: main.tex references.bib tab_cert.tex tab_trees.tex tab_graphs.tex tab_distance.tex tab_assoc.tex tab_eta.tex tab_examples.tex sayilar.tex
	pdflatex -interaction=nonstopmode main.tex
	bibtex main
	pdflatex -interaction=nonstopmode main.tex
	pdflatex -interaction=nonstopmode main.tex
clean:
	rm -f main.aux main.bbl main.blg main.log main.out
.PHONY: all tables clean
