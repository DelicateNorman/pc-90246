# PC-90246 · An inverse-square obstruction to coexistence

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2435) · [Proof PDF](proof.pdf) · [Proof and sources](submission/proof.md) · [Work log](log.md) · [Selected UTC actions and outputs](trace/actions.jsonl)

**Partial result.** On a rotated grid, maximal independent sets are encoded by unions of solid plaquettes. A heat bath on each disjoint four-bit cell can always make the cell solid. If there are multiple Gibbs laws at unit activity, for every n ≥ 5 there must be a feasible fixed exterior of an n by n square of cells with rate-one-per-cell gap at most 114/m², m = floor((n − floor(n/2) − 1)/2). One strict violation for the minimum gap would prove uniqueness for all Gibbs laws. No passing size is claimed.

The proof transfers a gap across overlapping slabs with a Chebyshev estimate that stays useful down to arbitrarily small gaps. It then compares two exteriors by conditioning on at most three solid cells. No density estimate or translation invariance is used.

### Reproduction

Optional finite diagnostics, Python 3.12.3, standard library and assertions enabled:

```sh
python3 -IBS submission/coding.py
python3 -IBS submission/strip.py
```

[Recorded output](check_output.txt). The first tests the two codes on a 32-vertex physical torus. The second uses one-cell-high strips with zero exterior except for a fixed cell at each end. The common two-bit row of an end cell is encoded as an integer from 0 to 3. It checks short propagation, pinning and rational positive definiteness, including negative controls. Neither program certifies a gap on large squares or tests all square collars.

Rebuild with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, verification and drafting. The trajectory contains selected technical excerpts and drafts; read the final files for the claims. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
