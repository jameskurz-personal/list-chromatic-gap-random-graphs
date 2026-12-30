# The List Coloring Gap in Dense Random Graphs

**James Kurz** · Independent Researcher · `james.kurz@gmail.com` · [ORCID 0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675)

![The List Coloring Gap in Dense Random Graphs](assets/social-preview.png)

For the dense random graph $G = G(n, p)$ with fixed edge probability $p \in (0, 1)$, ordinary colouring, list colouring, and correspondence (DP) colouring satisfy $\chi(G) \le \mathrm{ch}(G) \le \chi_{\mathrm{DP}}(G)$. Earlier work showed that $\mathrm{ch}(G)$ agrees with $\chi(G)$ to leading order ($\mathrm{ch}(G) = (1 + o(1))\chi(G)$) and that $\chi_{\mathrm{DP}}(G)$ has the same asymptotic scale $\Theta_p(n/\ln n)$ with upper-bound constant $10^4/(1 - p)$ (Chen, Liu, and Yan, `arXiv:2612.27872v2`).

This 14-page standalone manuscript proves an $O_p(n\ln\ln n/(\ln n)^3)$ additive upper bound on the list-colouring gap, cuts the correspondence-colouring upper constant by more than two orders of magnitude at $p = 1/2$, and establishes exact barriers explaining why standard random-cover and independent-shift arguments fail to separate $\chi_{\mathrm{DP}}(G)$ from $\chi(G)$.

## Main Results

- **Theorem 1 (Additive upper bound for the list-chromatic gap):** For every fixed $p \in (0, 1)$, there exists $C_p > 0$ such that with high probability
  $$0 \le \mathrm{ch}(G(n, p)) - \chi(G(n, p)) \le C_p \frac{n\ln\ln n}{(\ln n)^3}.$$
  This improves on second-order greedy bounds of order $n/(\ln n)^2$ ($< 0.06352 n/(\ln n)^2$ at $p = 1/2$). Any asymptotic expansion of $\chi(G)$ with remainder at least $O_p(n\ln\ln n/(\ln n)^3)$ transfers directly to $\mathrm{ch}(G)$ (it does not identify the coefficient at scale $n\ln\ln n/(\ln n)^3$ or preserve an $o_p(n\ln\ln n/(\ln n)^3)$ error). Any DP-cover forcing $\chi_{\mathrm{DP}}(G) - \chi(G) \gg n\ln\ln n/(\ln n)^3$ now separates $\chi_{\mathrm{DP}}(G)$ from $\mathrm{ch}(G)$.
- **Proposition 1.2 (Sharp injection barrier):** In the near-coincident list regime, under a uniformly random injection of an optimal colouring of $G$ into the padded palette $A^+$, there exist admissible list systems for which the leftover subgraph $G[R]$ already satisfies $\chi(G[R]) \ge g(1 + (1 - o(1))\ln L/L) > g + e$ with probability $1 - o(1)$, even after recovering all completely missed assigned colours. Removing the $\ln\ln n$ factor therefore requires a list-dependent initial partition, an exceptional injection, or recolouring outside $R$.
- **Theorem 2 (Sharpened DP-chromatic upper constant, relative to `arXiv:2612.27872v2`):** Re-optimizing the entropy-and-sampling framework of Chen, Liu, and Yan (Lemmas 4.2–4.4 and Section 5 of `arXiv:2612.27872v2`) at $R = n^{1/25}$ lowers the upper-bound constant from $10^4/(1 - p)$ to $100h$ ($h = -\ln(1 - p)$):
  $$\chi_{\mathrm{DP}}(G(n, p)) \le (100h + o(1))\frac{n}{\ln n} = (200 + o(1))\chi(G(n, p)) \quad \text{whp}.$$
  At $p = 1/2$, comparing the two upper bounds lowers the coefficient from $20{,}000$ to $100\ln 2 \approx 69.315$, a factor of $288.54$. This compares upper bounds and leaves the true ratio $\chi_{\mathrm{DP}}(G)/\chi(G)$ open.
- **Theorem 3 (Unconditional labelled first-moment barrier):** For every deterministic integer $k \ge 1$ and every random $k$-fold cover $\mathcal{H}$ of $K_n$ independent of $G$, the count $Z$ of labelled valid colourings satisfies $\mathbb{E}_G[Z \mid \mathcal{H}] \ge k^n (1 - p)^{\binom{n}{2}/k}$. Letting $r > 1$ solve $\lambda r\ln r = n$ ($\lambda = 2/h$), for every fixed $0 < c < 1/(2\lambda^2)$ we have $\chi(G) > r + c n\ln L/L^3$ whp, so every $k$ passing $\mathbb{E}[Z] < 1$ lies uniformly below $\chi(G) - c n\ln L/L^3$.
- **Proposition 4 (Independent-involution shift obstruction):** Marking pairs independently of $G$ at density $\delta = c/L$ and assigning a fixed point-free involution on marked pairs requires $c \ge h/(p\lambda)$ to drive the expected surviving relabellings of a balanced proper colouring to zero. At every such $c$, whp every deleted edge lies inside an independent $\lfloor\gamma\rfloor$-set of the thinned graph $J \sim G(n, p(1 - \delta))$ and is restored.

## Quick Verification

Run the zero-dependency Python 3 verification suite, `CITATION.cff` YAML check, and temporary-directory LaTeX build in one command:

```bash
./verify_all.sh
```

Or run only the Python verification script directly:

```bash
python3 -B -W error scripts/verify_list_chi_gap.py
```

The Python suite uses only the Python 3 standard library and finishes in under 3 seconds, testing:
1. All $4 \times 4$ incidence matrices up to row order ($15{,}504$ systems, $15{,}615$ paths, $1{,}589$ nonempty removals, $18$ late-rarity cases) and $101$ forced cascades for historical-list Hall closure.
2. $83{,}204$ exact rational grid points (minimum ratio $3.61133 \ge 3.6$) and $200$ nested-block stress trials for Case 1 failed-support charging.
3. All $125{,}664$ ordered injections up to $N = 8$ ($240$ full probability distributions checked in exact integers) for the Case 2 Hypergeometric spare-colour law.
4. $12{,}000$ palette-splitting distributions ($C_* = 20$, $C = 2880$, minimum slack $5.55 \times 10^{-6}$, retaining the $(1 - L^{-3})$ Chernoff factor) plus $9$ injection-barrier deficit checks.
5. $6{,}000$ 65-digit decimal checks of the sharp DP entropy identity, exact rational exponent margins ($39/25 < 40/25$), and $p = 1/2$ constant enclosures ($288.5390$, prior constant $< 0.06352$).
6. $300$ exact small covers ($q = 1/2$) for the Jensen inequality, $710$ exact multinomial occupancy identities, and $109$ Poissonization checks for Theorem 3.
7. $100$ exact involution cross-pair counts, $7$ 65-digit critical-exponent identities ($bc\lambda^2/2 = 1/q > 1$), and $498$ binomial reductions for Proposition 4.

## Repository Layout

- [`paper/paper.pdf`](paper/paper.pdf) and [`paper/paper.tex`](paper/paper.tex): 14-page manuscript (compiles with Tectonic with 0 warnings and 0 bad boxes).
- [`scripts/verify_list_chi_gap.py`](scripts/verify_list_chi_gap.py): Zero-dependency Python 3 verification suite.
- [`verify_all.sh`](verify_all.sh) and [`.github/workflows/verify.yml`](.github/workflows/verify.yml): Local and CI verification runners.
- [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE), [`paper/LICENSE.md`](paper/LICENSE.md), and [`assets/social-preview.png`](assets/social-preview.png).

## About and Scope

This work was developed with AI assistance for proof discovery, independent cross-checking, verification scripts, and drafting. The author has not independently checked every line of every written proof by hand, and the manuscript has not undergone external human peer review. The Python script in [`scripts/verify_list_chi_gap.py`](scripts/verify_list_chi_gap.py) tests finite combinatorial lemmas, exact small-scale distributions, and rational or high-precision identities; it does not test the asymptotic high-probability theorems, which rest on the proofs in [`paper/paper.pdf`](paper/paper.pdf). Theorem 1 is purely asymptotic, Theorem 2 is proved relative to Chen, Liu, and Yan (`arXiv:2612.27872v2`), and neither a positive lower bound on $\mathrm{ch}(G) - \chi(G)$ nor a separation $\chi_{\mathrm{DP}}(G) > \mathrm{ch}(G)$ is established. Comments and corrections are welcome at `james.kurz@gmail.com`.

- [Paper (PDF)](paper/paper.pdf) · [LaTeX source](paper/paper.tex)
- Citation metadata: [`CITATION.cff`](CITATION.cff) (MIT License for scripts and CI; CC BY 4.0 for manuscript, figures, and documentation).
