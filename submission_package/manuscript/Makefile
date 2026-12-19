.PHONY: all manuscript title supplement cover clean

ENV := SOURCE_DATE_EPOCH=1797436800 FORCE_SOURCE_DATE=1
LATEX := $(ENV) pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error
BIBTEX := $(ENV) bibtex

all: manuscript title supplement cover

manuscript: manuscript_blinded.pdf
title: title_page.pdf
supplement: ../supplement/supplement_blinded.pdf
cover: ../editorial/cover_letter.pdf

FIGS := ../figures/fig01_mechanism.pdf ../figures/fig02_relaxation_price.pdf \
        ../figures/fig03_limits_and_range.pdf ../figures/fig04_design_quotas.pdf \
        ../figures/fig05_empirical_tails.pdf ../figures/fig06_activation_support.pdf

manuscript_blinded.pdf: manuscript.tex references.bib asa_techno.bst tables_generated.tex $(FIGS)
	$(LATEX) manuscript.tex
	$(BIBTEX) manuscript
	$(LATEX) manuscript.tex
	$(LATEX) manuscript.tex
	$(LATEX) manuscript.tex
	cp manuscript.pdf manuscript_blinded.pdf

title_page.pdf: title_page.tex
	$(LATEX) title_page.tex
	$(LATEX) title_page.tex

../supplement/supplement_blinded.pdf: ../supplement/supplement.tex references.bib asa_techno.bst ../supplement/supp_tables_generated.tex
	cd ../supplement && $(LATEX) supplement.tex && $(BIBTEX) supplement && $(LATEX) supplement.tex && $(LATEX) supplement.tex && $(LATEX) supplement.tex && cp supplement.pdf supplement_blinded.pdf

../editorial/cover_letter.pdf: ../editorial/cover_letter.tex
	cd ../editorial && $(LATEX) cover_letter.tex && $(LATEX) cover_letter.tex

clean:
	rm -f *.aux *.bbl *.blg *.log *.out *.toc *.fls *.fdb_latexmk manuscript.pdf
	rm -f ../supplement/*.aux ../supplement/*.bbl ../supplement/*.blg ../supplement/*.log ../supplement/*.out ../supplement/supplement.pdf
	rm -f ../editorial/*.aux ../editorial/*.log ../editorial/*.out
	rm -rf ../code/__pycache__
