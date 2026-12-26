# The weakest polarization of a pulsar array

The [research note](proof.pdf) asks for the sharp coefficient of the worst-direction power loss of an equal-noise pulsar timing array. The response uses the Earth term of a single tensor plane wave. We prove partial bounds using two local angular tests and an explicit latitude design. The constants differ.

## Reproduction

Run `sh run.sh` and compare with [output.txt](output.txt). Tested using Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1. Only python-flint is needed for the main ball calculations. Rebuild [sky.png](sky.png) via `python3 -B figure.py` with Matplotlib 3.11.2 and build the note with `latexmk -pdf proof.tex`. For timing and detail consider each component separately.

* dual.py bounds the integral of overlapping angular polynomials using a Taylor enclosure in polar coordinates.
* controls.py checks malformed and insufficient records.
* rings.py checks the constants in the latitude construction, including 13 interval estimates covering the limiting regimes. The first 11 rows cover fixed indices one through eleven, row twelve covers all larger fixed indices and row thirteen covers indices tending to infinity.
* second.py independently integrates the two-center bound on Cartesian slices and checks the ring reduction symbolically.
* direct.py generates finite arrays of every size from 28 upward, including all remainders under division by four. It compares direct sums with the ring formulas.

## Checking a new angular bound

Use `python3 -B dual.py your-file.json` on a trusted local record in the format of [dual.json](dual.json).

* amplitudes is a list of 2–32 integers for consecutive modes starting at three, all divided by the positive integer scale. The fourth-mode coefficient must equal one. The absolute coefficient sums weighted by 1, frequency, frequency squared must be at most 3, 15, 76, respectively.
* grid is an integer from 10 to 1024 for subdivisions along each coordinate. Large grids can be slow.
* target is an integer numerator-denominator pair giving a rational strictly above one half. Both integers must be positive.

Acceptance proves a strict lower bound above target conditional on the two-center derivation in the note. Rejection may reflect insufficient integration precision or the conservative derivative limits.

## Attribution and terms

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, computation, verification, figures and writing. See [audit.md](audit.md), [log.md](log.md) and [actions.jsonl](actions.jsonl).

Text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
