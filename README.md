# Is geometric resetting optimal for a Brownian search at unknown distance?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each. 26 December 2026.

[Question and partial results, ten pages](proof.pdf) · [Source](proof.tex) · [Verification notes](audit.md) · [Recorded output](check_output.txt) · [Development log](log.md) · [18 selected timestamped excerpts](actions.jsonl)

![Fixed and varying multipliers with the geometric cost curve](reset.png)

One duration sequence must work for every distance. The target stays fixed throughout the search. Only passage of time and failure to hit are available. The criterion is the large-distance limsup of the expected hitting time divided by the squared distance, with Brownian variance 2t.

We submit for review a reduction to finite lists repeated at larger scales with one uniform random phase. The unrestricted infimum is at least 1.6299. The optimum using one duration per block is strictly between 1.78891248 and 1.78891249. The equality question remains open in this work.

## Reproduction

In the repository root run `sh run.sh` with assertions enabled. We used Python 3.12.3. The first five checks use python-flint 0.9.0. Only the last three exploratory programs require NumPy 2.5.5, SciPy 1.18.1 or mpmath 1.3.0. The proof uses the analytical arguments in the paper together with the finite checks. Optimizer output plays no part in the bounds.

- [constants.py](constants.py) verifies the extreme gaps and the strip and tail comparisons.
- [lower.py](lower.py) bounds the primitive for the universal lower bound.
- [geometric.py](geometric.py) checks all adjacent intervals in [partition.txt](partition.txt) and the upper trial. The optional flag `--build` regenerates the partition.
- [word.py](word.py) checks a supplied list. [controls.py](controls.py) includes false-target and malformed-data checks, cyclic shifts, scaling and two quadrature methods.
- [direct.py](direct.py) integrates the survival law and propagates forward. [multitest.py](multitest.py) explores varying gaps. [independent.py](independent.py) reverses the order of integration for the lower comparison and tests the joining estimate on finite truncations.
- To regenerate the figure, use `python3 -B figure.py` with Matplotlib. To build the paper, use `latexmk -pdf proof.tex` with newtx and Helvetica installed.

## Trying a different duration list

Run `python3 -B word.py sample.json`. The [sample](sample.json) tests a geometric trial and should report no strict separation. The period and each list entry are quoted rational numbers representing **natural logarithms**. The period must be positive. For example, period "3/2" and logs ["0","-1/4"] give durations 1 and exp(−1/4) in the base block. Dilate by exp(3/2) between blocks and multiply the whole plan by the same random exp(3U/2) with U uniform on [0,1).

Use positive integers for bits of precision, phase nodes, number of past blocks and last future block index. Increase the truncations, phase nodes or precision if bounds are inconclusive. For a fixed rational input the printed lower and upper values are outward enclosures of two bounding expressions. Use the upper end of the upper ball for an upper bound, and the lower end of the lower ball for a lower bound. The default strict comparison tests against 1.78891248. A verified strict improvement would disprove geometric optimality. Failure to beat the threshold does not exclude smaller improvements.

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, programming, checks and writing. Original text and data CC BY 4.0. Original code Apache-2.0. External works retain their terms.
