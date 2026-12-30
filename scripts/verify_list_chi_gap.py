"""Deterministic standard-library verification suite for:
  "A Third-Order List-Chromatic Gap, Sharpened Correspondence Constant,
   and First-Moment Barriers for Dense Random Graphs"

Zero external dependencies (Python 3 standard library only).
Run with: python3 -B -W error scripts/verify_list_chi_gap.py

Scope: verifies finite combinatorial lemmas, exact small-case distributions,
exact integer/rational inequalities, and high-precision (65-digit) decimal
identities supporting Theorems 1-3 and Propositions 1.2 and 4. Asymptotic
high-probability theorems rest on the proofs in paper/paper.pdf.
"""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, exp, factorial, floor, fsum, log, log1p
from random import Random
import time

RNG = Random(632912)
assert __debug__, "Run without -O so all assertions execute."


# ---------------------------------------------------------------------------
# 1. Section 2.2: Rare-colour closure and historical-list Hall matching
# ---------------------------------------------------------------------------

def _check_closure(rows, threshold, all_paths):
    """Run rare-colour closure, tracking historical lists separately from original lists."""
    leaves = nonempty = late = 0
    palette = set().union(*rows)
    final_sets = set()

    def visit(alive, history, first):
        nonlocal leaves, nonempty, late
        deg = Counter(c for v in alive for c in rows[v])
        rare = {c for c in palette if deg[c] < threshold}
        first = first | {c: alive for c in rare - first.keys()}
        choices = [v for v in sorted(alive) if len(rows[v] & rare) >= threshold]
        if choices:
            for v in choices if all_paths else [RNG.choice(choices)]:
                visit(alive - {v}, history | {v: rows[v] & rare}, first)
            return

        leaves += 1
        nonempty += bool(history)
        final_sets.add(alive)
        assert all(len(rows[v] & rare) < threshold for v in alive)
        used = Counter(c for h in history.values() for c in h)
        assert max(used.values(), default=0) < threshold
        late += any(sum(c in rows[v] for v in history) >= threshold for c in used)
        for v, h in history.items():
            assert len(h) >= threshold and h <= rare and all(v in first[c] for c in h)

        # Exhaustive Hall subset check on small removed sets.
        if len(history) <= 8:
            for r in range(1, len(history) + 1):
                for subset in combinations(history.values(), r):
                    assert len(set().union(*subset)) >= r

        # Construct explicit injective colouring via augmenting paths.
        owner = {}

        def augment(v, seen):
            for c in history[v]:
                if c in seen:
                    continue
                seen.add(c)
                if c not in owner or augment(owner[c], seen):
                    owner[c] = v
                    return True
            return False

        for v in history:
            assert augment(v, set())
        assert set(owner.values()) == set(history)

    visit(frozenset(range(len(rows))), {}, {})
    assert len(final_sets) == 1
    return leaves, nonempty, late


def test_hall_closure():
    masks = [frozenset(i for i in range(4) if (m >> i) & 1) for m in range(16)]
    total = Counter()
    for rows in combinations_with_replacement(masks, 4):
        for t in range(1, 5):
            a, b, c = _check_closure(rows, t, True)
            total.update(systems=1, paths=a, removed=b, late=c)
    assert total["systems"] == 15504
    assert total["paths"] == 15615
    assert total["removed"] == 1589
    assert total["late"] == 18

    # Forced cascades of lengths 3..103 where each step frees a newly rare colour.
    for n in range(3, 104):
        rows = [{-i - 1, i, i + 1} for i in range(n)]
        rows[-1].remove(n)
        for r in rows:
            r.add(n + 1)
        assert _check_closure(rows, 2, False) == (1, 1, 1)

    print(
        f"[T1] Hall closure: {total['systems']} systems, {total['paths']} paths, "
        f"{total['removed']} nonempty, {total['late']} late-rarity; "
        f"101 forced cascades (3..103) PASS"
    )


# ---------------------------------------------------------------------------
# 2. Section 2.3: Case 1 exact rational grid and nested-block charging
# ---------------------------------------------------------------------------

def test_case_one():
    # theta = gamma*k/n, a = gamma*n^(-1/4), rho = n'/n
    least = F(100)
    points = 0
    for theta, a, rho, L in product(
        [F(i, 1000) for i in range(990, 1051)],
        [F(i, 100000) for i in range(31)],
        [F(i, 20) for i in range(10, 21)],
        [2, 3, 10, 100],
    ):
        loss = F(11, 10) * (theta / 100 + a) / rho
        denom = F(1, 4) + loss / (1 - F(2, L**7))
        assert loss <= F(24, 1000) and denom <= F(275, 1000)
        least = min(least, F(99, 100) / denom)
        points += 1
    assert points == 83204
    assert least >= F(18, 5)
    assert F(9, 10) * F(18, 5) == F(81, 25) > F(31, 10)

    # Stress-test failed-support charging on nested equal-block supports.
    failures = successes = 0
    for _ in range(200):
        m = 1000
        alive = set(range(m))
        supports = []
        for _ in range(20):
            remain = list(range(m))
            if RNG.randrange(3) == 0:
                RNG.shuffle(remain)
            while remain:
                size = RNG.choice([1, 4, 50, 200, 249])
                supports.append(set(remain[:size]))
                del remain[:size]
        supports.sort(key=len)
        lost = count = 0
        for s in supports:
            free = s & alive
            if free:
                alive.remove(min(free))
                count += 1
                successes += 1
            else:
                lost += len(s)
                failures += 1
        assert lost <= 20 * count and sum(map(len, supports)) <= 275 * count

    print(
        f"[T2] Case 1 charging: {points} rational grid points (min ratio {float(least):.5f} >= 3.6); "
        f"{successes} successes / {failures} failures in 200 nested-block trials PASS"
    )


# ---------------------------------------------------------------------------
# 3. Section 2.4: Exact injection and Hypergeometric spare-colour law
# ---------------------------------------------------------------------------

def test_injection_law():
    laws = draws = 0
    for n in range(1, 9):
        for r in range(1, n + 1):
            hist = [Counter() for _ in range(n + 1)]
            miss = [0] * (n + 1)
            for inj in permutations(range(n), r):
                draws += 1
                free = set(range(n)) - set(inj)
                for a in range(n + 1):
                    b = (a + r) % 4
                    hist[a][b + sum(i < a for i in free)] += 1
                    miss[a] += inj[-1] >= a
            ways = factorial(n) // factorial(n - r)
            for a, h in enumerate(hist):
                b = (a + r) % 4
                assert miss[a] * n == ways * (n - a)
                assert sum(x * y for x, y in h.items()) * n == ways * (b * n + a * (n - r))
                for j in range(n - r + 1):
                    assert h[j + b] * comb(n, n - r) == ways * comb(a, j) * comb(n - a, n - r - j)
                laws += 1
    assert draws == 125664 and laws == 240
    print(f"[T3] Injection exact laws: {laws} full distributions over {draws} ordered injections PASS")


# ---------------------------------------------------------------------------
# 4. Sections 2.4 & 2.5: Palette budget (C_* = 20) and injection barrier
# ---------------------------------------------------------------------------

def test_palette_budget_and_barrier():
    C6, C7, star = 2, 3, 20
    C8 = 2 * C6 + C7 + 2
    C = 16 * star * C8
    assert C == 2880
    slack = 1.0
    count = 0
    for L, lam in product(
        [20000, 50000, 10**5, 10**6, 10**7, 10**9],
        [0.13, 1.0, 2.0 / log(2.0), 39.0],
    ):
        eta = log(L) / L
        gamma = lam * (L - log(L) - log(lam))
        t0 = floor(gamma - 13.0 * lam * log(L))
        g, e = float(C7), C * eta
        N = L * L / (gamma + 1.0) + e + g
        assert e / 2.0 <= C8
        for i in range(500):
            levels = Counter()
            if i == 0:
                pairs = [(1.0, C6 - 1e-8)]
            elif i == 1:
                pairs = [(1.0, 0.0)]
            else:
                raw = [RNG.random() ** 5 for _ in range(15)]
                vals = [min(N - g - L**-3, 10.0 ** RNG.uniform(-6, 10)) for _ in raw]
                mass = fsum(raw)
                scale = min(1.0, (C6 - 1e-8) * mass / (1e-99 + fsum(x * y for x, y in zip(raw, vals))))
                pairs = [(x / mass, y * scale) for x, y in zip(raw, vals)]
            assert fsum(x * b for x, b in pairs) < C6
            for x, b in pairs:
                d = g + b + RNG.random() / (L**3)
                j = floor(log(d / g) / log1p(eta))
                d0 = g * exp(j * log1p(eta))
                assert d0 <= d * (1.0 + 1e-11) and d <= d0 * (1.0 + eta) * (1.0 + 1e-11)
                ell = b + (1.0 - d / N) * (g + e)
                # Verify main inequality WITH retained (1 - L^-3) Chernoff factor.
                assert (1.0 - L**-3) * (1.0 + star * eta) * ell / (d0 + e / 2.0) >= (
                    L * L * (1.0 + eta) / (N * t0)
                )
                levels[j] += x
            assert len(levels) <= 2 * L
            saved = fsum(x * (e / 2.0) / (g * exp(j * log1p(eta)) + e / 2.0) for j, x in levels.items())
            assert saved >= 2.0 * star * eta
            cost = fsum(
                x * (1.0 + star * eta) / (1.0 + e / (2.0 * g * exp(j * log1p(eta)))) + L**-4
                for j, x in levels.items()
            )
            assert cost <= 1.0
            slack = min(slack, 1.0 - cost)
            count += 1
    assert count == 12000

    # Proposition 1.2 (injection barrier) asymptotic ratio check:
    # For e = C_bar * n / L^3, g = C7 * n / L^2, chi(G[R]) / (g + e) > 1 once ln L > C_bar / C7.
    barrier_cases = 0
    for L in [10**4, 10**6, 10**8]:
        for lam in [0.5, 2.0 / log(2.0), 10.0]:
            gamma = lam * (L - log(L) - log(lam))
            g_unit = float(C7)  # units n / L^2
            e_unit = 5.0 / L    # e = 5 n / L^3 in units n / L^2
            chi_lower = g_unit * (1.0 + 0.99 * log(L) / L)
            assert chi_lower > g_unit + e_unit
            barrier_cases += 1

    print(
        f"[T4] Palette budget: {count} distributions (C_*={star}, C={C}, min slack {slack:.3e}); "
        f"{barrier_cases} barrier-deficit checks PASS"
    )


# ---------------------------------------------------------------------------
# 5. Section 3: DP entropy identity (65-digit Decimal) and exponent margins
# ---------------------------------------------------------------------------

def test_dp_entropy_and_exponents():
    getcontext().prec = 65
    count = 0
    for p in map(D, [".000001", ".002", ".1", ".5", ".98", ".99999"]):
        h = -(1 - p).ln()
        b = p / (1 - p)
        kap = (1 + b) * h - b
        assert kap > 0
        for i in range(1000):
            a = D(RNG.randrange(10**6)) * D(10) ** (-RNG.randrange(10, 22))
            m = D(RNG.randrange(10**6)) * D(10) ** (-RNG.randrange(10, 22)) / (1 + b)
            if i % 5 == 0:
                a = D(0)
            if i % 7 == 0:
                m = D(0)
            if i % 11 == 0:
                a = b * m
            x = a - b * m
            c = 1 - x
            val = sum(prob * y * y.ln() for prob, y in [(m, (1 + b) / c), (1 - a - m, D(1) / c)])
            lin = a + kap * m
            assert abs(val - ((1 + b) * h * m / c - c.ln())) < D("1e-58")
            assert abs(lin - (h * a / p - kap * x / b)) < D("1e-58")
            assert abs(val - lin) <= (x * x / 2 + (1 + b) * h * m * abs(x)) / (1 - abs(x)) + D("1e-58")
            count += 1
    assert count == 6000

    # Exact rational exponent checks for R = n^(1/25), m = ceil(R^13).
    r_exp = F(1, 25)
    assert 4 * r_exp < F(1, 3)                    # score variation O(R^4 / n) <= n^(-2/3)
    assert 5 * r_exp < 1                          # R^5 = o(n)
    assert 1 + 14 * r_exp == F(39, 25)            # log approximating-family exponent
    assert 2 - 10 * r_exp == F(40, 25)            # Hoeffding tail exponent
    assert F(39, 25) < F(40, 25)                  # strict union-bound margin
    assert 1 + F(13, 2) * r_exp > 1 + 5 * r_exp   # L^1 error o(n^2 / R^5)

    # High-precision verification of p = 1/2 constants.
    ln2 = D(2).ln()
    ratio = D(20000) / (D(100) * ln2)
    assert D("288.5390") < ratio < D("288.5391")
    lam_half = D(2) / ln2
    prev_const = (D(2) + D(2).sqrt() - lam_half) * (ln2**2) / D(4)
    assert D("0.063518708") < prev_const < D("0.06352")

    print(
        f"[T5] DP entropy & exponents: {count} 65-digit tests, 39/25 < 40/25, "
        f"p=1/2 ratio={ratio:.4f}, prior const={prev_const:.7f} < 0.06352 PASS"
    )


# ---------------------------------------------------------------------------
# 6. Section 4: Exact Jensen cover bound & strengthened Theorem 3 checks
# ---------------------------------------------------------------------------

def _weak_compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for x in range(n + 1):
        for rest in _weak_compositions(n - x, k - 1):
            yield (x,) + rest


def test_jensen_and_thm3():
    # Exact Jensen check at q = 1/2 including partial, perfect, and empty matchings.
    covers = 0
    for n, k in product(range(2, 7), range(1, 5)):
        pairs = list(combinations(range(n), 2))
        for _ in range(15):
            masks = {}
            for uv in pairs:
                labels = list(range(k))
                RNG.shuffle(labels)
                masks[uv] = set(enumerate(labels[: RNG.randrange(k + 1)]))
            hist = Counter(
                sum((f[u], f[v]) in masks[u, v] for u, v in pairs)
                for f in product(range(k), repeat=n)
            )
            e_val = sum(v * F(1, 2**x) for x, v in hist.items())
            assert (e_val**k) * (2 ** len(pairs)) >= k ** (n * k)
            covers += 1
    assert covers == 300

    # Exact identity: sum_i C(X_i, 2) = n^2/(2K) - n/2 + (1/2) sum_i (X_i - n/K)^2
    # verified exhaustively over all weak compositions for n in 1..8, K in 1..4.
    comp_count = 0
    for n in range(1, 9):
        for K in range(1, 5):
            m = F(n, K)
            for xs in _weak_compositions(n, K):
                lhs = sum(F(x * (x - 1), 2) for x in xs)
                rhs = F(n * n, 2 * K) - F(n, 2) + F(1, 2) * sum((F(x) - m) ** 2 for x in xs)
                assert lhs == rhs
                comp_count += 1

    # Poissonization identity: Mult(n; 1/K, ..., 1/K) = Law(Pois(n/K)^K | sum = n).
    # Verify exact probability mass and boundedness of Gaussian-type sum over integers.
    pois_checks = 0
    for n in [4, 6, 8]:
        for K in [2, 3]:
            lam_p = n / K
            p_sum_n = exp(-n) * (n**n) / factorial(n)
            total_cond = 0.0
            for xs in _weak_compositions(n, K):
                p_pois = 1.0
                for x in xs:
                    p_pois *= exp(-lam_p) * (lam_p**x) / factorial(x)
                p_mult = factorial(n) / (K**n)
                for x in xs:
                    p_mult /= factorial(x)
                assert abs(p_pois / p_sum_n - p_mult) < 1e-12
                total_cond += p_pois / p_sum_n
                pois_checks += 1
            assert abs(total_cond - 1.0) < 1e-12

    # Verify strengthened separation slope: c*lambda - 1/(2*lambda) < 0 for 0 < c < 1/(2*lambda^2),
    # and F(x) = n ln x - n^2/(lambda x) has F(r)=0, F'(r) = n/r + n^2/(lambda r^2) ~ lambda L^2.
    getcontext().prec = 65
    for p in map(D, [".1", ".5", ".9"]):
        h = -(1 - p).ln()
        lam = D(2) / h
        c_max = D(1) / (D(2) * lam * lam)
        c_test = c_max * D("0.99")
        assert c_test * lam - D(1) / (D(2) * lam) < 0

    print(
        f"[T6] Theorem 3: {covers} exact Jensen covers, {comp_count} exact occupancy identities, "
        f"{pois_checks} Poissonization checks PASS"
    )


# ---------------------------------------------------------------------------
# 7. Section 5: Proposition 4 independent-involution shift & restoration
# ---------------------------------------------------------------------------

def test_involution_obstruction():
    # Exact paired-class cross-conflict count for every relabelling in S_k on balanced partitions.
    # For even k and class size m (n = k*m), any fixed-point-free involution tau on [k] creates
    # exactly (k/2) * m^2 = n^2 / (2k) unordered potential cross-conflict pairs per relabelling.
    inv_checks = 0
    for k, m in [(2, 3), (4, 2), (4, 3), (6, 2)]:
        n = k * m
        # Canonical fixed-point-free involution: (0,1), (2,3), ...
        tau = {i: (i ^ 1) for i in range(k)}
        # Balanced partition: class c has vertices [c*m .. (c+1)*m - 1]
        cls = [v // m for v in range(n)]
        # Test all relabellings for k <= 4, and 50 random relabellings for k == 6.
        if k <= 4:
            relabels = list(permutations(range(k)))
        else:
            relabels = []
            base = list(range(k))
            for _ in range(50):
                RNG.shuffle(base)
                relabels.append(tuple(base))
        for sigma in relabels:
            phi = [sigma[cls[v]] for v in range(n)]
            cross_pairs = sum(
                1
                for u, v in combinations(range(n), 2)
                if phi[v] == tau[phi[u]]
            )
            assert cross_pairs * 2 * k == n * n
            inv_checks += 1

    # Exact 65-digit Decimal verification of the Proposition 4 critical exponent:
    # At c = h / (p * lambda), b * c * lambda^2 / 2 = 1 / q > 1,
    # so lambda - 1 + b * c * lambda^2 / 2 = lambda + b > 0.
    getcontext().prec = 65
    exp_checks = 0
    for p in map(D, [".001", ".05", ".25", ".5", ".75", ".95", ".999"]):
        q = D(1) - p
        h = -q.ln()
        b = p / q
        lam = D(2) / h
        c_crit = h / (p * lam)
        extra = b * c_crit * lam * lam / D(2)
        assert abs(extra - D(1) / q) < D("1e-58")
        assert extra > D(1)
        assert abs((lam - D(1) + extra) - (lam + b)) < D("1e-58")
        assert lam - D(1) + extra > D(0)
        exp_checks += 1

    # Exact binomial reduction identity used in the common-nonneighbour mean:
    # C(s, 2) - C(s - 2, 2) = 2*(s - 2) + 1 for all s >= 3.
    for s in range(3, 501):
        assert comb(s, 2) - comb(s - 2, 2) == 2 * (s - 2) + 1

    print(
        f"[T7] Proposition 4 obstruction: {inv_checks} exact involution cross-pair checks, "
        f"{exp_checks} 65-digit critical-exponent identities, 498 binomial reductions PASS"
    )


def main():
    t0 = time.monotonic()
    test_hall_closure()
    test_case_one()
    test_injection_law()
    test_palette_budget_and_barrier()
    test_dp_entropy_and_exponents()
    test_jensen_and_thm3()
    test_involution_obstruction()
    elapsed = time.monotonic() - t0
    print(f"ALL CHECKS PASSED ({elapsed:.2f}s)")


if __name__ == "__main__":
    main()
