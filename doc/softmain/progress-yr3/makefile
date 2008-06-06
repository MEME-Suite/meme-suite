all: memesuite-yr3.pdf

REFS = ~/refs/refs.bib

# Targets for this directory.
memesuite-yr3.bbl: memesuite-yr3.tex \
	$(REFS)

%.bbl: %.tex
	latex $*
	latex $*
	bibtex $*

%.dvi: %.bbl
	latex $*
	latex $*

%.pdf: %.dvi
	dvips -o $*.ps $*.dvi
	#dvipdf $*.dvi
	ps2pdf $*.ps $*.pdf

# Clean up.
clean:
	rm -f *.aux *.log *.blg *.dvi *.bbl *.ps *.pdf
