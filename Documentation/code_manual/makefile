all:
	@\pdflatex code_manual && \
	\bibtex code_manual && \
	\pdflatex code_manual && \
	\pdflatex code_manual && \
	\mv code_manual.pdf ..

clean:
	@\rm -f *.log *.toc *.aux *.bbl *.blg *.out *.lof *.lot *.dvi

distclean: clean
