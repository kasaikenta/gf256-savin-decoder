PDF=../output/pdf/basis_compressed_savin_gf2p.pdf

.PHONY: all clean

all: $(PDF)

$(PDF): main.tex references.bib
	mkdir -p build ../output/pdf
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
	cp build/main.pdf $(PDF)

clean:
	latexmk -C -outdir=build main.tex
	rm -rf build
