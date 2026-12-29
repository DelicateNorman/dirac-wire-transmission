# Transmission through a wire of random signs

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Question and proof](proof.pdf) · [Text](proof.md) · [Development notes](log.md) · [Selected actions](actions.jsonl)

We derive a crossover law for positive moments of the transmission in a one-dimensional Bernoulli random-mass Dirac model at individual energies. We also give a distributional limit for the scaled logarithm. The proposed question asks about the next term in the mean at even square lengths.

## Reproduction

Run from this directory. We tested Python 3.12.3, python-flint 0.9.0 and mpmath 1.3.0.

~~~sh
python3 -m pip install python-flint mpmath
sh run.sh
~~~

Compare the results with [output.txt](output.txt). No numerical estimates are used in the proofs in Sections 1–7.

* [verify.py](verify.py) uses real balls at 224-bit precision to check [four bounds](bounds.json). An integer gives a lower endpoint in units of 10 to the power minus 25, and the upper endpoint is one unit higher. The transfer recursion enumerates all sign patterns at lengths 4 and 16. Twelve modified inputs are tested for rejection.
* [audit.py](audit.py) uses 54 decimal digits of working precision for complex transfer products and the dual Gaussian series. It calculates the two means independently from half-wires. It also enumerates discrete switching paths and compares two integer counts of confined walk endpoints.

To rebuild the paper, use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

The literature discussion explains the limits of source access. Text and data under CC BY 4.0. Code under Apache-2.0.
