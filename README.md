# PRISM: exact checks and Figure 1

Code accompanying the article

> Fu W. *The Computational Complexity of Full Retention under Marginal and Joint Correctness Information with Positive Error Tolerance.* Submitted to *Journal of Combinatorial Optimization*.

Can a rule that sees only a signal retain every correct refinement while respecting error limits? The answer can depend on whether we know how often each refinement is correct separately or also how often they are correct together.

This repository reproduces the finite checks described in Section S4 of Online Resource 1 and Figure 1 of the article. The calculations ask whether at least one compatible population permits full retention. Success does not establish performance in the actual population.

## Run the checks

Use Python 3.11 or later from the repository root. The script generates its inputs and uses only the standard library. No installation, downloads or random seeds are needed. A run takes about 15 seconds.

```sh
python3 -I -S -B exact.py
```

A failed check raises an exception. A successful run ends with a line beginning `PASS 33160`; compare it with [the recorded output](results/expected.txt). On macOS or Linux you can compare the whole output automatically:

```sh
python3 -I -S -B exact.py > actual.txt && diff -u results/expected.txt actual.txt
```

A successful comparison prints nothing. The recorded run used CPython 3.12.16; the output has also been confirmed identical under CPython 3.13.

## What is checked

| Check | Comparisons | Reference calculation |
| --- | ---: | --- |
| Single branch | 33,160 | Vertex enumeration and dual prices |
| A, ordinary caps | 288 | Exact half sum |
| B, active cap added | 288 | Exact half sum |
| B, ordinary caps | 288 | Interval membership |

For one branch, the script enumerates integer partitions of totals 1 through 13, varies the success mass in half-unit steps and tests caps of 1/20, 1/5, 2/5 and 2/3.

For two branches, it crosses the 96 partitions of totals 1 through 9 with three caps (1/20, 1/5 and 2/5). The last three rows reuse those 288 inputs, giving 864 comparisons. Only the 1/20 slice uses the fixed tables in the article. In the printed summary line, "removed-cap intervals" is the row *B, ordinary caps* and "thinning" is the mixing identity of Online Resource 1, Sect. S4.2.

[exact.py](exact.py) also checks all twelve entries of that mixing identity and several auxiliary arithmetic examples, which are outside the comparison counts. The checks rely on Lemma 1 of the article and do not verify it independently. The program does not implement the full threshold or grouping procedures. See Section S4 of Online Resource 1 for the input definitions and scope.

## Rebuild Figure 1

[View the figure](figures/Fig1.pdf) or edit [its TikZ source](figures/Fig1.tex). The ordinary caps admit a subset mass of 0.04. The active cap forces 0.05, which neither 0.04 nor 0.06 attains.

Build with pdfLaTeX and the standalone, TikZ and Latin Modern packages. In a POSIX shell:

```sh
cd figures
export TZ=UTC FORCE_SOURCE_DATE=1 SOURCE_DATE_EPOCH=1797832800
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error Fig1.tex
```

The reference build used pdfTeX 1.40.26. Other distributions or font versions may produce different PDF bytes but the same picture.

## Contents

- `exact.py`: the exact rational-arithmetic checks
- `results/expected.txt`: recorded output
- `figures/Fig1.tex`, `figures/Fig1.pdf`: Figure 1 source and build
- `references.bib`: the 18 references cited in the article
- `CITATION.cff`: citation metadata

## Citation and licence

If you use this code, please cite the article above (GitHub's "Cite this repository" button gives the details). The code is released under the MIT licence; see [LICENSE](LICENSE).
