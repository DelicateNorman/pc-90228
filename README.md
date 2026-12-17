# Strong locking, channel formation cost and predictable copies

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[PC-90228](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90228) · [Proof PDF](proof.pdf) · [Proof with sources](submission/proof.md) · [Work log](log.md) · [Development excerpts](trace/actions.jsonl)

The parallel entanglement cost bounds even weak locking capacity. For Winter's symmetric channels we compute that cost exactly and find it strictly below the classical capacity. A separate sampling argument gives zero locking rate when the observer can predict local basis outcomes from other accessible systems using a subexponential list of tests. This covers the straightforward repeated product-basis construction with at least two available particles per use, even with coherence and correlations across uses. It does not establish the general comparison with quantum capacity.

The proof cites the problem and Zoo entry, Guha et al., Winter's channel and continuity papers, Lupo–Lloyd, Berta et al. and Wilde. See the proof for exact links and statement numbers.

## Reproduce

Expert review, no official checker. Tested with CPython 3.12.3 and NumPy 2.5.5. Run with NumPy installed:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/verify.py
```

Compare [output](check_output.txt). These are small numerical tests with a fixed seed, plus rational endpoint comparisons. They test the matrix formulas, finite sampling procedure and dephasing estimates. The general statements are established analytically.

To rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proofs, programming, checks and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External sources retain their own terms.
