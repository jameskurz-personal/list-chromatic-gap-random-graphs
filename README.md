# The List Coloring Gap in Dense Random Graphs

**James Kurz** · Independent Researcher · [james.kurz@gmail.com](mailto:james.kurz@gmail.com) · [ORCID 0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675)

![The List Coloring Gap in Dense Random Graphs](assets/social-preview.png)

Giving each node in a dense random network its own private palette of colors (list coloring) adds very little overhead over ordinary coloring, whereas letting every link twist which colors clash across its endpoints (correspondence, or DP, coloring) previously had upper bounds thousands of times above the true chromatic number. We cut the additive gap between list coloring and ordinary coloring by nearly a full logarithmic factor, reduce the correspondence-coloring upper bound by more than 288x at edge density one-half, and prove exact structural barriers showing why standard random-cover and independent-shift arguments cannot separate DP-coloring from ordinary coloring.

[Read the paper (PDF)](paper/paper.pdf) · [LaTeX source](paper/paper.tex) · [Python verification suite](scripts/verify_list_chi_gap.py)

## Main results

- **Sharper list-chromatic gap (Theorem 1).** For every fixed $p \in (0, 1)$, there exists $C_p > 0$ such that with high probability
  $$0 \;\le\; \mathrm{ch}(G(n, p)) - \chi(G(n, p)) \;\le\; C_p \frac{n \ln\ln n}{(\ln n)^3},$$
  improving second-order greedy bounds of order $n/(\ln n)^2$ ($< 0.06352\, n/(\ln n)^2$ at $p = 1/2$). Every asymptotic expansion of $\chi(G)$ up to error $O_p(n\ln\ln n/(\ln n)^3)$ transfers directly to $\mathrm{ch}(G)$.
- **288x tighter DP-coloring upper constant (Theorem 2, relative to `arXiv:2612.27872v2`).** Re-optimizing the entropy-and-sampling framework of Chen, Liu, and Yan at $R = n^{1/25}$ reduces the upper-bound constant from $10^4/(1 - p)$ to $100h$ ($h = -\ln(1 - p)$), giving $\chi_{\mathrm{DP}}(G(n, p)) \le (200 + o(1))\chi(G(n, p))$ whp. At $p = 1/2$, the coefficient drops from $20{,}000$ to $100\ln 2 \approx 69.315$ (a factor of $288.54$ between upper bounds; the true ratio $\chi_{\mathrm{DP}}/\chi$ remains open).
- **Exact methodological barriers (Proposition 1.2, Theorem 3, and Proposition 4).**
  - *Injection barrier (Prop. 1.2):* Under a uniform random injection of an optimal coloring into a padded palette, admissible near-coincident list systems already leave a leftover subgraph requiring $\chi(G[R]) \ge g(1 + (1 - o(1))\ln L/L)$, so removing the $\ln\ln n$ factor requires list-dependent partitioning or recoloring outside $R$.
  - *Labelled first-moment barrier (Thm. 3):* For every random $k$-fold cover $\mathcal{H}$ independent of $G$, every $k$ passing $\mathbb{E}[Z] < 1$ lies uniformly below $\chi(G) - c n\ln L/L^3$ whp.
  - *Involution-shift obstruction (Prop. 4):* Independent pair-marking involutions dense enough to kill surviving relabellings of a balanced proper coloring still leave every deleted edge recoverable inside an independent $\lfloor \gamma \rfloor$-set of the thinned graph whp.

## Reproducing the checks

Run the zero-dependency Python 3 verifier (under 3 seconds), YAML check, and temporary-directory LaTeX build in one command:

```bash
./verify_all.sh
```

Or run only the Python verification script directly:

```bash
python3 -B -W error scripts/verify_list_chi_gap.py
```

<details>
<summary>What scripts/verify_list_chi_gap.py checks (7 deterministic test suites)</summary>

1. Exhaustive $4 \times 4$ incidence matrices up to row order ($15{,}504$ systems, $15{,}615$ paths, $101$ forced cascades) for historical-list Hall closure.
2. $83{,}204$ exact rational grid points (min ratio $3.61133 \ge 3.6$) and $200$ nested-block trials for Case 1 failed-support charging.
3. All $125{,}664$ ordered injections up to $N = 8$ ($240$ exact integer distributions) for Case 2 hypergeometric spare colors.
4. $12{,}000$ palette-splitting distributions ($C_* = 20$, $C = 2880$, min slack $5.55 \times 10^{-6}$) plus $9$ injection-barrier checks.
5. $6{,}000$ 65-digit decimal checks of the DP entropy identity, exact rational exponent margins ($39/25 < 40/25$), and $p = 1/2$ constant enclosures ($288.5390$).
6. $300$ exact small covers, $710$ multinomial occupancy identities, and $109$ Poissonization checks for Theorem 3.
7. $100$ exact involution cross-pair counts, $7$ 65-digit critical-exponent identities, and $498$ binomial reductions for Proposition 4.

</details>

## Repository Layout

- [`paper/paper.pdf`](paper/paper.pdf) and [`paper/paper.tex`](paper/paper.tex): 14-page manuscript (compiles with Tectonic with 0 warnings and 0 bad boxes).
- [`scripts/verify_list_chi_gap.py`](scripts/verify_list_chi_gap.py): Zero-dependency Python 3 verification suite.
- [`verify_all.sh`](verify_all.sh) and [`.github/workflows/verify.yml`](.github/workflows/verify.yml): Local and CI verification runners.
- [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE), [`paper/LICENSE.md`](paper/LICENSE.md), and [`assets/social-preview.png`](assets/social-preview.png).

## Program Context

List coloring and DP-coloring of dense random graphs live here under **Program I (Random-Graph Coloring & Independent Sets)** ([`program-random-graph-coloring`](https://github.com/jameskurz-personal?tab=repositories&q=topic:program-random-graph-coloring)).

Because the additive gap bound is $O_p(n\ln\ln n/(\ln n)^3)$, every asymptotic expansion of $\chi(G(n, p))$ proved in Paper I ([`chromatic-number-random-graphs`](https://github.com/jameskurz-personal/chromatic-number-random-graphs)) and Paper II ([`chromatic-number-dense-random-graphs`](https://github.com/jameskurz-personal/chromatic-number-dense-random-graphs)) up to that order carries directly to $\mathrm{ch}(G)$. Related work treats regular graphs ([`chromatic-number-random-regular-graphs`](https://github.com/jameskurz-personal/chromatic-number-random-regular-graphs)) and hypergraphs ([`chromatic-number-random-hypergraphs`](https://github.com/jameskurz-personal/chromatic-number-random-hypergraphs)); all six programs are indexed at [`jameskurz-personal`](https://github.com/jameskurz-personal/jameskurz-personal).

## About and Scope

This work was developed with AI assistance for proof discovery, independent cross-checking, verification scripts, and drafting. The author has not independently checked every line of every written proof by hand, and the manuscript has not undergone external human peer review. The Python script in [`scripts/verify_list_chi_gap.py`](scripts/verify_list_chi_gap.py) tests finite combinatorial lemmas, exact small-scale distributions, and rational or high-precision identities; it does not test the asymptotic high-probability theorems, which rest on the proofs in [`paper/paper.pdf`](paper/paper.pdf). Theorem 1 is purely asymptotic, Theorem 2 is proved relative to Chen, Liu, and Yan (`arXiv:2612.27872v2`), and neither a positive lower bound on $\mathrm{ch}(G) - \chi(G)$ nor a separation $\chi_{\mathrm{DP}}(G) > \mathrm{ch}(G)$ is established. Comments and corrections are welcome at [james.kurz@gmail.com](mailto:james.kurz@gmail.com).

- [Paper (PDF)](paper/paper.pdf) · [LaTeX source](paper/paper.tex)
- Citation metadata: [`CITATION.cff`](CITATION.cff) (MIT License for scripts and CI; CC BY 4.0 for manuscript, figures, and documentation).
- Archival records: [Zenodo Concept DOI 10.5281/zenodo.25776639](https://doi.org/10.5281/zenodo.25776639) and [Hexagon 2612.11939](https://hexagonmath.org/2612.11939).
