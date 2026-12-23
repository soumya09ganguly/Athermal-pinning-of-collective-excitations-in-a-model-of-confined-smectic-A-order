# Compilation and presentation verification

The source ZIP is freshly extracted and compiled using its own latexmkrc and
bundled runtime. Custom TeX input paths and user TeX trees are hidden.
The original research directory is not a compilation dependency.

The main uses the unchanged OUP General Template v1.5 and normal dimensions.
The standalone supplement uses a readable one-column 11-point article layout
with the same notation, numeric citation style and figure conventions.

The current OUP class reports unused options despite processing them and
substitutes standard available Computer Modern sans-serif font shapes.
It also reports an 11.38107-point overfull output box in first-page furniture.
The first-page header/footer was visually checked; no article text is clipped.
There are no body overfull boxes, unresolved references or missing glyphs.
The supplement has no overfull boxes.

On this minimal local TeX installation the copyright glyph uses an embedded
Type 3 font. All scientific figure lettering uses embedded scalable fonts.
This does not modify the OUP class or shrink text to meet the page limit.
Standard Overleaf TeX Live fonts may differ in this implementation detail.

Run python3 reproducibility/compile.py to compile both documents locally with
pdflatex, BibTeX and Perl installed. The project configuration is automatically
read by Overleaf's LatexMk when selecting main.tex or supplementary.tex.
Replotting the saved main figures additionally needs NumPy and Matplotlib;
run reproducibility/build_epl_figures.py. No original arrays or simulations are
needed for the packaged table-based replot.
