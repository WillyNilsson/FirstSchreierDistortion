# Arbitrary distortion on the first Schreier family

Willy Nilsson · December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Bibliography](references.bib)

For 1 < p < ∞, arbitrary distortion of ℓp already occurs on the first Schreier family. The distortion norm is chosen first. After seeing a weakly null sequence one can pass to a subsequence and choose a finite length that works on every tuple of that length. This order of choices is what gives the first family.

## Scope of verification

The deduction uses the original indices of the blocks. The length can depend on the input sequence. This settles the questions on the index in Beanland, Causey and Motakis, Problems 1 and 3. The separate support-bound question in Gowers’s MathOverflow answer is outside this argument.

`verify.py` uses integer and rational arithmetic to compare finite recursions, check averages and entropy estimates, and exercise retained bands and selected coefficients. It includes controls for wrong grouping and indexing. Infinite Ramsey selection and the dimension-free estimates are written proofs.

## Finite checks

Run each program from the repository root with Python 3.12. All use the standard library and require no network. Run with assertions enabled.

```sh
python3.12 -IB verify.py
```

## Typesetting

The bibliography is embedded in the manuscript. The separate BibTeX file is for reference checking. With a current TeX Live installation, use

```sh
for pass in 1 2 3
do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex || exit 1
done
```

OpenAI ChatGPT and Codex provided substantial assistance with mathematics, writing, review and verification. The author is responsible for the article. The project makes no claim of historical priority.
