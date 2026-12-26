# PC-90809 · Positive maps at fixed Schmidt spectrum

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, equal contributions.

[Proof in PDF](submission/proof.pdf) · [Source](submission/proof.md) · [Test output](check_output.txt) · [Work log](log.md) · [Selected AI activity](trajectory.md)

The main result is a uniform additive bound for arbitrary positive trace-preserving maps at rank $k=\binom m2-1\le mn$. At $m=3$ the coefficient of $s_2^2$ drops from 0.0804 to 0.0574. Section 5 gives a sufficient condition for the sharp inequality using the spectrum of the unweighted compression. Both exact target questions remain open in general.

The proof is analytic. Optional checks can be run from the repository root.

```sh
python3 submission/check.py
OPENBLAS_NUM_THREADS=1 python3 submission/stress.py
```

The first script is standard-library Python. It checks exact rational Bernstein coefficients, the sorted weight inequality at vertices for input dimensions 3 through 6, parameter identities on a grid and six negative controls. The second script uses NumPy (tested with Python 3.12.3 and NumPy 2.5.5) for direct spectral tests, including random filtered Choi examples and isometric copies of transposition. It also tests two deliberately invalid inputs. Floating-point checks are illustrative and do not certify positivity of general maps.

OpenAI Codex (gpt-6.3-astra high) assisted the search, proof, writing and checks. See [trajectory.md](trajectory.md) for limitations and the discovery sequence.
