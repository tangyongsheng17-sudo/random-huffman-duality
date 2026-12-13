# Random Kraft Duality Gaps in Prefix Coding

Research preprint draft on the gap between optimal integer prefix-code lengths and the separable relaxation obtained by dualizing the Kraft constraint. The manuscript states the proof assumptions, identifies open questions, and discloses AI assistance.

- [Read the paper](paper.pdf)
- [LaTeX source](main.tex)

Build with `pdflatex main.tex` twice.

## Separate notes on heap construction

**Latest candidate average-case lower-bound coefficient: `1.37021606` comparisons per key** (`1.370216060462` is the verified arithmetic endpoint). The previous candidate coefficient was `1.3700870553`. The finite checks were rerun; the mathematical argument remains a research draft.

**Constructive upper bound (unchanged):** `1.519609879019654` comparisons per key, from [Long's construction](https://hexagonmath.org/pdf/2612.00774v1).

- **Paper draft:** [PDF](heap-bounds/paper.pdf) · [Standalone LaTeX source](heap-bounds/paper.tex)
- [Candidate average-case bounds and verification code](heap-bounds/)
- [Seven-key closure: restricted optimality and exact checks](heap-bounds/seven-key-closure/)

The heap notes concern a different problem and do not change the Huffman manuscript. The seven-key result does not claim a new unrestricted upper bound.
