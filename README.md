# The slowest mode on a ring with local traps

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Proof](proof.pdf) · [Text](proof.md) · [Log](log.md) · [Selected actions](actions.jsonl)

The open question asks about convergence of the normalized optimal slowest decay rate for four static traps of independently adjustable strengths. The proof establishes the sharp exponent for every fixed number of traps on large odd rings, both for independently chosen strengths and under an equal-strength constraint.

## Checking the finite examples

Use Python 3. The integer verification uses only the standard library. The independent diagnostics additionally use NumPy, SciPy and python-flint. Tested versions are Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0.

~~~sh
python3 -B verify.py
python3 -m pip install numpy scipy python-flint
sh run.sh
~~~

Compare with [output.txt](output.txt). The direct diagonalizations are numerical diagnostics and can vary slightly across platforms.

Each row in [certificates.json](certificates.json) contains the ring length, the four locations, the integer $p$ from the table in Section 8, the upper-threshold witness and the ordered list of lower-threshold samples. Witnesses and samples are integers in units of $10^{-14}$. The strengths in site order are $1,1,1/16,1/64$.

[verify.py](verify.py) evaluates complex determinants using integer arithmetic. It checks strict sign alternation at the lower threshold and a strict derivative sign at the upper threshold, then tests four changes to each row. [independent.py](independent.py) checks the full matrices by numerical diagonalization and compares 15 determinants and derivatives by modular arithmetic. [run.sh](run.sh) runs both.

The examples give five finite feasible designs. The analytic argument for the asymptotic bounds in Sections 2–7 is independent of these checks.

## Typesetting

With Pandoc, pdfLaTeX, TeX Live, NewTX and Source Sans, rebuild from [proof.md](proof.md) and [layout.tex](layout.tex).

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, verification, computation and writing. The accompanying activity record is partial.
