# Digital Communication: From First Principles to 6G
## Volume 3 -- Signals and Systems: The Language of Communication

One Overleaf/LaTeX project. It assumes only Volumes 1 and 2 (information and bits;
mathematics and physics for communication engineers) and teaches signals, systems and
Fourier methods from the beginning, so a chemical engineer can follow it.

**Status:** Volume 3: Chapters 1-33 drafted (plus the end-of-volume project still to come); Batch 5 (Chapters 28-33) complete. See [`docs/Outline.md`](docs/Outline.md).

## Build

- **Overleaf:** import this repository. The main document is `main.tex`
  (compiler: pdfLaTeX). `latexmkrc` is picked up automatically.
- **Locally:** `make` (or `latexmk -pdf main.tex`). `make clean` removes
  auxiliary files; `make release` copies the PDF to `releases/`.

## Layout

```
main.tex                 master file (title page, front matter, chapters, references)
preamble.tex             packages, typography, teaching boxes, notation macros
frontmatter/             titlepage.tex, preface.tex, notation.tex (notation register)
chapters/chapters.tex    the chapter list (\part line before the first chapter of each part)
chapters/chNN.tex        one file per chapter
code/                    Python labs used by the chapters (standard library only)
code/project/            end-of-volume project (Python verified, MATLAB mirror)
figures/                 images (diagrams are drawn in TikZ/pgfplots inside the chapters)
references/references.bib   BibTeX database
templates/chapter_template.tex   skeleton for a new chapter
tools/new_chapter.py     creates a chapter from the template
docs/                    Outline.md (chapter status) and Writing_Standards.md
releases/                published PDFs (the only place PDFs are tracked)
```

Volume 2 (Mathematics and Physics for Communication Engineers) lives in its own repository.
