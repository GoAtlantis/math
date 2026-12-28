# The second gap for closed minimal hypersurfaces in the unit sphere

This is a research manuscript with an explicit integer certificate. It has not been externally peer reviewed or formalized in a proof assistant. The author is Ye Zhu, School of Mathematical Sciences, Zhejiang University, Hangzhou 310058, China (ye.zhu@zju.edu.cn).

## Reading the argument

* [Manuscript](output/pdf/second-gap.pdf) and [self-contained LaTeX source](second-gap.tex).
* Theorem 1.1 concerns **closed minimal immersions** with constant squared norm of the second fundamental form in the unit sphere. Section 6 proves the conclusion from the inequality in Proposition 4.1. There is no cubic-trace hypothesis.
* Section 2 proves the geometric formulas. Section 3 exhibits the gradient term in a lower-order calculation. Section 4 defines every term of the full construction.
* Lemma 5.1 and Proposition 5.2 are the two computer-assisted claims. Section 5 then deduces the inequality (21). In particular, four rows in (25) give separate control of the fourth-trace defect, the cubic trace, its gradient, and the cubic equation for the shape operator.
* Section 7 gives a volume-growth restriction for complete immersions. The proof does not settle the gap for arbitrary complete noncompact immersions or discreteness of the entire Chern spectrum.
* Appendix A describes the finite calculation. Appendix B gives a further check using the sixth moment. [Notes on the individual checks](ancillary/CHECKS.md) explain the relationship of each file to the proof.

## Minimum verification

Only two files are required for the finite calculation in Section 5. Copy [verify.py](ancillary/verify.py) and [certificate.json](ancillary/certificate.json) together into any directory, or run them directly from the directory provided here. No intermediate output, internet connection, optimization software or third-party package is used.

Use a standard Python interpreter (version 3.10 or newer). Keep assertions enabled. Run the following commands **from the directory containing this README**. The absolute interpreter path below is the path used for the recorded run. On a different machine set the variable to that machine's absolute path to a Python interpreter.

~~~sh
PYTHON_BIN=/Users/zhuye/.cjpy/venv/bin/python
"$PYTHON_BIN" -I -B ancillary/verify.py
~~~

A successful run exits with code zero and ends with

~~~text
PASS: every Laurent coefficient of every contraction is zero.
~~~

The data are JSON integers, including many that cannot be represented exactly by a binary floating-point type. Do not re-export this file through a system that converts its numbers to floating point.

## Full replay

~~~sh
PYTHON_BIN=/Users/zhuye/.cjpy/venv/bin/python
"$PYTHON_BIN" -I -B ancillary/run_all.py
~~~

The launcher checks the identity of the table, rejects duplicate JSON keys and noninteger data leaves other than the metric tag, then runs seven checks in fresh processes. It exits on any failure. The final line should be

~~~text
PASS: all seven checks completed.
~~~

The [recorded transcript](ancillary/expected.txt) is supplied for comparison. It is never an input to the calculation. No program requires a writable current directory. No search for a feasible matrix is needed to verify the certificate.

## Building the paper

A standard TeX Live installation with the AMS classes, Latin Modern and the packages in the short preamble suffices. The bibliography is included in the source. There are no external figures, no shell escape and no BibTeX step.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error second-gap.tex
pdflatex -interaction=nonstopmode -halt-on-error second-gap.tex
pdflatex -interaction=nonstopmode -halt-on-error second-gap.tex
~~~

The resulting file is named **second-gap.pdf**. An already compiled copy is included under **output/pdf/**. With pdfTeX the source suppresses directory-dependent trailer IDs and automatically generated PDF dates. The recorded build uses TeX Live 2026 with SOURCE_DATE_EPOCH=1798329600 and FORCE_SOURCE_DATE=1. Other TeX versions can change page breaks and PDF bytes.

## Integrity and scope

The SHA-256 of the unmodified certificate is

~~~text
e985428a16223275faf7219a88f86d4f203e60e23f2177de0df0abe2ace4027b
~~~

[SHA256SUMS](SHA256SUMS) lists all supplied files other than the manifest itself. From this directory, a system with shasum can check the copies using

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

The two algebra implementations have different reduction algorithms and share the same geometric definitions. Their agreement is a consistency check. The geometry and the interpretation of the code still require mathematical review. The package contains the full verification input and code. The exploratory floating-point search is outside the verification and is not included.
