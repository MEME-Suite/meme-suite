all: meme-suite.pdf

REFS = meme-refs.bib

meme-suite.bbl: meme-suite.tex \
	$(REFS) \
	motif-tools-ncc.eps \
	plot-usage.runs.metameme.eps \
	plot-usage.runs.mast.eps \
	plot-usage.users.meme.eps \
	plot-usage.runs.meme.eps \
	regulatory-sn.eps \
	YML123Ctop.eps \
	YML123Cbot.eps \
	meme-flow.eps

%.dvi : %.tex

%.eps: %.fig
	fig2dev -L eps $*.fig $*.eps

%.bbl: %.tex
	latex $*
	latex $*
	bibtex $*

%.dvi: %.bbl
	latex $*
	latex $*

%.ps: %.dvi
	dvips -o $*.ps $*.dvi

%.pdf: %.ps
	ps2pdf $*.ps $*.pdf

clean:
	rm -f *.aux *.log *.blg *.dvi *.bbl *.ps
