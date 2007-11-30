PAPER = branching

FIGURES_EPS = figures/Plot_IIa_new.ps \
  figures/Plot_IIa.ps figures/Plot_IIb_new.ps figures/Plot_IIb.ps \
  figures/Plot_III.ps figures/PlotI_new.ps figures/Plot_I.ps \
  figures/Plot_IVa.ps figures/Plot_IVb.ps figures/Plot_VIa.ps \
  figures/Plot_VIbii.ps figures/Plot_VIb.ps figures/Plot_VIII.ps \
  figures/Plot_V.ps

TABLES_TEX = tables/tab_global_search.tex tables/tab_scoring_functions.tex


all: ${PAPER}.ps ${PAPER}.pdf

${PAPER}.bbl:

%.bbl: %.tex ${FIGURES_EPS} ${TABLES_TEX}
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
	rm -f *.aux *.log *.blg *.dvi *.bbl figures.ps figures.pdf #*.pdf
