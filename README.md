# False waiting times in a peakless memory experiment

[15-page proof](proof.pdf) · [Text](proof.md) · [Critical-point cells](cells.json) · [Research checks](log.md)

After two strain steps in the same direction, stress decays monotonically. Vary the **trial waiting time** in a fit to the normalized trace instead. How many local minima can the resulting error have? We give a calibrated example with two wrong minima well beyond the true one.

![The two false minima disappear at ordinary vertical resolution](waits.png)

We use a known positive exponential relaxation modulus and the ratio 1:0.2 between the two forward steps. Each decade of time since the second step has the same integration weight. This is a theoretical question motivated by [Mandal et al.](https://arxiv.org/abs/2612.05461v1). It does not count minima in their finite experimental records.

## Reproduction

In this directory, with Python 3.12, python-flint 0.9.0 and mpmath installed, run:

```
python3 -B count.py cells.json
python3 -B reject.py
python3 -B band.py
python3 -B stress.py
```

- **count.py** converts the derivative in Section 8 to Bernstein form, using 320-bit working precision for ball arithmetic. The cells are in increasing order of exp(-w); each row stores the left index at dyadic depth 24 and the two endpoint signs in that variable. The independent variable reverses the order of the cells but preserves extrema. Any unresolved coefficient sign fails the check.
- **reject.py** recomputes the partition and checks the original plus 20 altered records. It rejects missing, repeated and changed cells, type errors and sign changes.
- **band.py** verifies numerical inequalities in Sections 11–13. The 100 cells subdivide rescaled **trial waits** from 1.4 to 2. All possible relaxation spectra in the specified rate band are covered by moment bounds. This is not a scan over selected materials.
- **stress.py** directly integrates the normalized stresses and derivative in log time at rounded stationary times with 52 working digits. Its three output columns are wait, objective and slope. It is a numerical cross-check, not an interval certificate.
- **plot.py** uses NumPy and Matplotlib to recreate the figure.

The analytic proofs include the general upper bound, the equal-strength construction, the monotone ratio decoder, the outer-time argument and the reductions behind the interval checks. The programs do not settle the proposed sharp bound.

To rebuild the note with Pandoc, TeX Live and the packages in layout.tex:

```
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) share the proposer contribution equally, including guidance and computing resources. Tools included OpenAI Codex (gpt-6.3-astra xhigh); see [log](log.md).
