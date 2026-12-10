#!/usr/bin/env python3
"""Standalone exact-rational verifier for width-4 boundary closure, 1-row PPT barrier,
all-N >= 212 derangement bounds, and exact n = 212 surviving bulk metrics.

Zero ast.Assert nodes; standard library only; byte-identical output under
both `python3 -I -B` and `python3 -O`.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import comb, factorial, isqrt, log10, perm, prod
from random import Random


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def rise(x, k):
    return prod(x + j for j in range(k))


def fall(x, k):
    return prod(x - j for j in range(k))


def R_binom(q, r, b, i):
    if i == 0:
        return F(1)
    return F(rise(r, i) * fall(q + b - 2, i), fall(q, i) * fall(r + 2 * q + b - 2, i))


def ordinary_binom_passes(q, r, b):
    return q >= r + 1 and R_binom(q, r, b, 2 * (b // 2)) <= 1


def durfee_rank(lam):
    return sum(1 for i, x in enumerate(lam) if x >= i + 1)


def durfee_core(lam):
    d = durfee_rank(lam)
    return tuple(lam[i] + sum(1 for x in lam if x >= i + 1) - d for i in range(d))


def boundary_closed(lam):
    """Unconditional all-n boundary closure: Durfee rank d<=13 / n<=211 + C_new=4 & hereditary (Q,B,r)."""
    c = durfee_core(lam)
    d = len(c)
    if d <= 13 or sum(lam) <= 211:
        return True
    q, b, r = c[0], c[1], d - 1
    return q >= 4 * r or ordinary_binom_passes(q, r, b)


def parts(n, cap=None):
    if n == 0:
        yield ()
        return
    hi = n if cap is None else min(n, cap)
    for k in range(hi, 0, -1):
        for rest in parts(n - k, k):
            yield (k,) + rest


def cells(lam):
    return {(i, j) for i, x in enumerate(lam) for j in range(x)}


def is_horizontal_strip(nu, beta):
    cnu, cb = cells(nu), cells(beta)
    if not cb <= cnu:
        return False
    z = cnu - cb
    return len({j for _, j in z}) == len(z)


@lru_cache(None)
def f_dim(lam):
    if not lam:
        return 1
    n = sum(lam)
    conj = [sum(1 for row in lam if row >= j) for j in range(1, lam[0] + 1)]
    hooks = prod((row - j) + (conj[j] - i) - 1 for i, row in enumerate(lam) for j in range(row))
    return factorial(n) // hooks


def skew_dim(beta, mu):
    beta = tuple(r for r in beta if r > 0)
    mu_pad = tuple(mu) + (0,) * (len(beta) - len(mu))
    if any(mu_pad[i] > beta[i] for i in range(len(beta))):
        return 0
    memo = {}

    def dp(st):
        if st == beta:
            return 1
        if st in memo:
            return memo[st]
        tot = 0
        for i in range(len(beta)):
            if st[i] < beta[i] and (i == 0 or st[i] < st[i - 1]):
                nxt = list(st)
                nxt[i] += 1
                tot += dp(tuple(nxt))
        memo[st] = tot
        return tot

    return dp(mu_pad)


def subdiagrams(beta, k):
    def rec(i, rem, cap):
        if rem == 0:
            yield ()
            return
        if i == len(beta):
            return
        for v in range(min(rem, cap, beta[i]), -1, -1):
            if v * (len(beta) - i) < rem:
                break
            for rest in rec(i + 1, rem - v, v):
                yield (v,) + rest

    for p in rec(0, k, beta[0]):
        yield tuple(x for x in p if x > 0)


@lru_cache(None)
def mn_char(lam, cyc):
    """Exact Murnaghan-Nakayama rule on zero-based diagrams."""
    if not cyc:
        return 1 if not lam else 0
    k, tail = cyc[0], cyc[1:]
    ca = cells(lam)
    val = 0
    for e in parts(sum(lam) - k):
        ce = cells(e)
        if not ce <= ca:
            continue
        z = ca - ce
        if any({(i + 1, j), (i, j + 1), (i + 1, j + 1)} <= z for i, j in z):
            continue
        seen = {next(iter(z))}
        todo = list(seen)
        while todo:
            i, j = todo.pop()
            for v in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
                if v in z and v not in seen:
                    seen.add(v)
                    todo.append(v)
        if seen == z:
            val += ((-1) ** (len({i for i, _ in z}) - 1)) * mn_char(e, tail)
    return val


def cycletype(p):
    todo = set(range(len(p)))
    sizes = []
    while todo:
        j = next(iter(todo))
        k = 0
        while j in todo:
            todo.remove(j)
            k += 1
            j = p[j]
        sizes.append(k)
    return tuple(sorted(sizes, reverse=True))


def cmul(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def verify_call1_algebraic_box():
    """Verify C_new = 4 rational proof, heredity, 1-row PPT barrier, and PSD Gram tests."""
    # 1. Exact rational inequalities for C_new = 4
    require(F(2**8 * 5**5 * 9**9, 13**13) < 1 + F(12, 500), "exp(4 f(1/4)) bound")
    require(F(98, 112) ** 3 > F(2, 3) and F(92, 103) ** 3 > F(2, 3), "binomial mode neighbor ratio")
    for q in range(4, 500):
        require(R_binom(q, q // 4, q, q) <= 1, f"small q={q} ordinary PPT failed")
    v = lambda x: F(5, 4) / ((1 + x) * (F(9, 4) + x))
    require(
        (F(1, 4) - F(1, 500)) * sum(v(F(t, 4)) for t in range(1, 5)) - v(0) / 500 > F(275, 1000),
        "average v(x) bound",
    )
    require((F(6, 275) + F(1, 2000)) / F(499, 500) < F(9, 400), "m_bar bound")
    p = lambda x: (1 - x) * (F(499, 500) - x) / ((1 + x) * (F(1, 4) + x))
    lhs = prod(p(F(t, 40)) for t in range(1, 9)) ** 50
    rhs = 2**4 * F(409, 400) ** 2045 / (F(9, 400) ** 45 * F(1, 500) ** 4 * F(499, 500) ** 1996)
    require(lhs > rhs, "L-matching credit vs tail cost rational comparison")

    # 2. Finite counterexample to uniform 1.20 r at b = r + 1
    require(R_binom(6000, 5000, 5001, 5000) > 1, "counterexample (5000,6000,5001)")

    # 3. Verify heredity monotonicity on all r in 2..20
    for r in range(2, 21):
        for q in range(r + 1, 4 * r + 3):
            for b in range(1, q + 1):
                if ordinary_binom_passes(q, r, b):
                    require(ordinary_binom_passes(q + 1, r, b), f"q-mono fail {(q,r,b)}")
                    if r >= 2:
                        require(ordinary_binom_passes(q, r - 1, b), f"r-mono fail {(q,r,b)}")
                    if b >= 2:
                        require(ordinary_binom_passes(q, r, b - 1), f"b-mono fail {(q,r,b)}")

    # 4. Verify 1-row PPT obstruction (Eq. 10-11) on even rectangles at r = 2, 3, 4, 5, 13
    #    and witness first r where q = 4r fails 1-row PPT (r = 246, q = 984)
    ppt_fail_summary = {}
    for r in (2, 3, 4, 5, 13):
        fails = [q for q in range(r + 1, 5 * r + 1) if q % 2 == 0 and R_binom(q, r, q, q) > 1]
        ppt_fail_summary[r] = fails
        # Check Eq. (11) a_j formula & unimodality on first failing q if any
        for q in fails[:2]:
            aj = [
                F(rise(r + 2 * q - 1, j) * fall(1 - q, q - j), rise(r, j) * fall(q, q - j))
                for j in range(q + 1)
            ]
            require(aj[0] > 0 and aj[q] > 0, "endpoint positivity")
            require(aj[0] / aj[q] == R_binom(q, r, q, q), "a_0/a_q == R_q")
            for j in range(1, q + 1):
                require(aj[j] < aj[0], f"obstruction violated at {(r,q,j)}")
    first_4r_ppt_fail = None
    for r in range(1, 260):
        if R_binom(4 * r, r, 4 * r, 4 * r) > 1:
            first_4r_ppt_fail = r
            break
    require(first_4r_ppt_fail == 246, f"expected first q=4r PPT failure at r=246, got {first_4r_ppt_fail}")
    r246_val = R_binom(984, 246, 984, 984)
    require(r246_val > 1, "r=246, q=984 must fail 1-row PPT")

    # 5. Verify B_i(gamma) bound Eq. (5) on all partitions up to size 10
    b_checked = 0
    for m in range(1, 11):
        for gam in parts(m):
            b0 = gam[0]
            conj = [sum(1 for row in gam if row >= j) for j in range(1, b0 + 1)]
            factor = prod(F(b0 - j + 1 + conj[j - 1] - 1, b0 - j + 1) for j in range(1, b0 + 1))
            fg = f_dim(gam)
            for i in range(1, b0 + 1):
                bi_exact = F(comb(m, i) * sum(f_dim(eta) for eta in parts(m - i) if is_horizontal_strip(gam, eta)), fg)
                bi_bound = comb(b0, i) * factor
                require(bi_exact <= bi_bound, f"Eq. (5) failed on gam={gam}, i={i}")
                b_checked += 1

    # 6. Complex PSD Gram tests (full-rank, half-rank, rank-1, and zero matrices)
    def make_gram(n, k, rng):
        V = [
            [
                (0, 0)
                if j < i
                else (1, 1)
                if j == i
                else (rng.randrange(-2, 3), rng.randrange(-2, 3))
                for j in range(n)
            ]
            for i in range(k)
        ]

        def dot(i, j):
            zs = [cmul((row[i][0], -row[i][1]), row[j]) for row in V]
            return (sum(a for a, _ in zs), sum(b for _, b in zs))

        return [[dot(i, j) for j in range(n)] for i in range(n)]

    def audit_gram(A):
        n = len(A)
        tab = {}
        for perm_p in permutations(range(n)):
            val = (1, 0)
            for i, j in enumerate(perm_p):
                val = cmul(val, A[i][j])
            ct = cycletype(perm_p)
            a, b = tab.get(ct, (0, 0))
            tab[ct] = (a + val[0], b + val[1])
        require(all(b == 0 for _, b in tab.values()), "Hermitian cycle-type sum not real")
        all_p = list(parts(n))
        imms = {g: F(sum(mn_char(g, ct) * re for ct, (re, _) in tab.items()), f_dim(g)) for g in all_p}
        perA = imms[(n,)]
        require(all(0 <= x <= perA for x in imms.values()), "dominance failed on Gram matrix")
        drops_checked = 0
        for g in all_p:
            if len(g) == 1:
                continue
            q, e = g[0], g[1:]
            r, b = len(e), e[0]
            if not (q >= 4 * r or ordinary_binom_passes(q, r, b)):
                continue
            W = {}
            for nu in all_p:
                if len(nu) > r or not is_horizontal_strip(nu, e):
                    continue
                Z = cells(nu) - cells(e)
                W[nu] = F(f_dim(nu) * prod(r + j - i for i, j in Z), comb(n, q) * f_dim(e) * rise(r, q))
            require(sum(W.values()) == 1 and min(W.values()) >= 0, "Pieri weights invalid")
            require(imms[g] <= sum(w * imms[nu] for nu, w in W.items()), f"height drop failed at {g}")
            drops_checked += 1
        # Check conjugate-pair / nonsplit A_n bound
        for g in all_p:
            gc = tuple(sum(1 for row in g if row >= j) for j in range(1, g[0] + 1))
            require((imms[g] + imms[gc]) / 2 <= perA, "nonsplit A_n bound failed")
        return drops_checked

    rng = Random(7391)
    gram_matrices = 0
    total_drops = 0
    for n in range(1, 8):
        for k in sorted({1, n, max(1, n // 2)}):
            total_drops += audit_gram(make_gram(n, k, rng))
            gram_matrices += 1
    total_drops += audit_gram([[(0, 0)] * 4 for _ in range(4)])
    gram_matrices += 1

    print(
        f"PASS Width-4 & Boundary Closure: small q=4..499, tail q>=500, heredity r=2..20, "
        f"B_i checks={b_checked}, Gram matrices={gram_matrices} (singular+full-rank), "
        f"height-drop checks={total_drops}"
    )
    print(
        f"  1-row PPT obstruction: r=13 fails at even q={ppt_fail_summary[13]}; "
        f"first q=4r failure at r=246, q=984 (R_q={float(r246_val):.6f} > 1)"
    )


def verify_call2_derangement_and_local():
    """Verify exact small-k formulas, Naruse rectangle domination, all-N>=212 derangement & local dominance."""
    # 1. Exact character identities Eq. (3) and connected b_2, b_3, b_4 Eq. (22) on all partitions of n=4..7
    id_checks = 0
    for n in range(4, 8):
        L = comb(n, 2)
        for lam in parts(n):
            fl = f_dim(lam)
            cs = [j - i for i, row in enumerate(lam) for j in range(row)]
            p1 = sum(cs)
            p2 = sum(c * c for c in cs)
            p3 = sum(c * c * c for c in cs)
            r2 = F(mn_char(lam, (2,) + (1,) * (n - 2)), fl)
            r3 = F(mn_char(lam, (3,) + (1,) * (n - 3)), fl)
            r4 = F(mn_char(lam, (4,) + (1,) * (n - 4)), fl)
            r22 = F(mn_char(lam, (2, 2) + (1,) * (n - 4)), fl)
            require(r2 == F(p1, L), f"r(2) mismatch {lam}")
            require(r3 == F(p2 - L, 2 * comb(n, 3)), f"r(3) mismatch {lam}")
            require(r4 == F(p3 - (2 * n - 3) * p1, 6 * comb(n, 4)), f"r(4) mismatch {lam}")
            require(r22 == F(p1 * p1 - 3 * p2 + 2 * L, 6 * comb(n, 4)), f"r(2,2) mismatch {lam}")
            id_checks += 1

    # 2. Exact Naruse rectangle domination Eq. (14) on non-rectangular & rectangular shapes
    naruse_checks = 0
    for beta in [(4, 3, 2), (5, 4, 2, 1), (6, 4, 3, 2), (4, 4, 4)]:
        N = sum(beta)
        q, h = beta[0], len(beta)
        fb = f_dim(beta)
        is_rect = all(row == q for row in beta)
        for k in range(1, min(N, 7)):
            fall_nk = perm(N, k)
            for mu in subdiagrams(beta, k):
                a_mu = F(skew_dim(beta, mu), fb)
                fm = f_dim(mu)
                lhs = a_mu / fm
                num = prod((h + (j - i)) * (q - (j - i)) for i, row in enumerate(mu) for j in range(row))
                rhs1 = F(num, factorial(k) * fall_nk)
                rhs2 = F((q + h) ** (2 * k), (4**k) * factorial(k) * fall_nk)
                if is_rect:
                    require(lhs == rhs1, f"rectangle identity failed {beta} {mu}")
                else:
                    require(lhs <= rhs1 <= rhs2, f"Naruse rect domination failed {beta} {mu}")
                naruse_checks += 1

    # 3. Exact rational verification of m! e^{m-1} / m^m >= 2 for m >= 5 (used in Eq. 24)
    require(factorial(5) * F(27, 10) ** 4 > 2 * (5**5), "m=5 factorial bound")

    # 4. Exact rational certification of All-N >= 212 Derangement Theorem (Eq. 17-18, 26)
    t = F(61, 25)
    require(t**6 <= 212, "t^6 <= 212")
    D0 = F(11, 2)

    def certify_derang(label, W, H, G0, F_val, th, eta, c_val, C_target):
        w = max(W, H)
        # Verify G0 >= (e/2)(W+H) using rational upper bound e < 27183/10000
        e_up = F(27183, 10000)
        # Check e < 27183/10000 via partial sum through 1/9! + geometric tail 1/(9!*9)
        e_series_up = sum(F(1, factorial(k)) for k in range(10)) + F(1, factorial(9) * 9)
        require(e_series_up < e_up, "rational upper bound for e")
        require(G0 >= (e_up / 2) * (W + H), f"{label}: G0 bound")
        A0 = (G0 / th) ** 2
        require(max(F(1, 14), A0 * c_val**2 / t**2) <= 1 - F_val ** (-2), f"{label}: K/N bound")
        require(
            D0 * F_val * max(w * c_val / t, c_val / (2 * t), A0 * c_val**3 / 2) <= eta,
            f"{label}: eta bound",
        )
        P_val = (W**2 + H**2) / 3
        V_val = max(P_val, F(1, 2))
        J_val = w**3 / 4 + w + max(3 * P_val, F(1)) / 28
        C_pre = (
            F_val**2 * w / 2
            + V_val * F_val**3 * (c_val / t)
            + J_val * F_val**4 * (c_val / t) ** 2
            + (D0 * F_val**2 * w / 10) * eta**3 / (1 - eta)
        )
        # Range III tail: for K >= 14 (since N >= 212 => floor(sqrt(N)) >= 14)
        tail_c = G0**2 * (th**13) / (1 - th)
        C_tot = C_pre + tail_c
        require(C_tot < C_target, f"{label}: C_tot={float(C_tot)} not < {C_target}")
        return C_pre, tail_c, C_tot

    # Certify W=1019/250 box, sharpened W=4 box, and exact n=212 surviving-core box W=8/5
    r_kun = certify_derang("W=1019/250, c=1/16", F(1019, 250), F(1), F(7), F(15, 14), F(1, 2), F(5, 8), F(1, 16), F(17, 4))
    r_w4_a = certify_derang("W=4, c=1/20", F(4), F(1), F(34, 5), F(15, 14), F(1, 2), F(1, 2), F(1, 20), F(31, 10))
    r_w4_b = certify_derang("W=4, c=1/16", F(4), F(1), F(34, 5), F(15, 14), F(1, 2), F(61, 100), F(1, 16), F(4))
    r_w4_c = certify_derang("W=4, c=7/100", F(4), F(1), F(34, 5), F(15, 14), F(3, 5), F(17, 25), F(7, 100), F(26, 5))
    r_w4_d = certify_derang("W=4, c=2/25", F(4), F(1), F(34, 5), F(15, 14), F(7, 10), F(39, 50), F(2, 25), F(19, 2))
    # Verify exact n=212 core box: max_q = 22 <= (8/5) * sqrt(212) since 22^2 * 25 = 12100 <= 64 * 212 = 13568
    require(22 * 22 * 25 <= 64 * 212, "22 <= (8/5) * sqrt(212)")
    r_212_a = certify_derang("n=212 W=8/5, c=1/10", F(8, 5), F(1), F(18, 5), F(15, 14), F(1, 2), F(2, 5), F(1, 10), F(11, 10))
    r_212_b = certify_derang("n=212 W=8/5, c=1/8", F(8, 5), F(1), F(18, 5), F(15, 14), F(3, 5), F(1, 2), F(1, 8), F(13, 10))
    r_212_c = certify_derang("n=212 W=8/5, c=3/20", F(8, 5), F(1), F(18, 5), F(15, 14), F(3, 4), F(3, 5), F(3, 20), F(14, 5))

    # Verify exact support-cut table K = floor((49/64) N^{2/3}) at u = N^{1/3}/16 via exact integer cubing
    cut_table = [(212, 14, 27), (500, 22, 48), (1000, 31, 76), (10000, 100, 355), (1000000, 1000, 7656)]
    for n_val, k_min, k_cap in cut_table:
        require(isqrt(n_val) == k_min, f"isqrt mismatch at N={n_val}")
        require((64 * k_cap) ** 3 <= (49**3) * (n_val**2) < (64 * (k_cap + 1)) ** 3, f"K_cap mismatch at N={n_val}")

    # 5. Exact rational verification of All-N >= 212 Local Matrix Dominance Eq. (2)
    # (a) Frobenius ball u <= 1/3
    u_frob = F(1, 3)
    rem_frob = F(2, 3) * u_frob + F(3, 4) * u_frob**2 / (1 - u_frob)
    require(rem_frob == F(25, 72), "Frobenius remainder exact")
    require((1 - F(1019, 250) / 14) / 2 > rem_frob, "Frobenius ball dominance W=1019/250")
    require((1 - F(4, 14)) / 2 > rem_frob, "Frobenius ball dominance W=4")

    # (b) Operator ball |||R|||_op <= 1/100
    a_op = F(1, 100)
    b_op = 1 + a_op**2 / (1 - a_op)
    d_op = F(1, b_op) - a_op / (1 - a_op)
    require(d_op > 0, "d_op > 0")
    perm_exp = d_op / (2 * (1 + d_op * a_op**2))
    require(perm_exp >= F(49, 100), "operator ball permanent lower bound >= 49/100")
    # Small N <= 6^6: a_op * sqrt(N) <= N^{1/3}/16 iff N^{1/6} <= 100/16 = 6.25 (6 <= 6.25)
    require(F(17, 4) / 14 < F(49, 100), "operator ball small N <= 6^6")
    # Large N >= 6^6: prefix K' = 4095, F = 15/14, w = 1019/250
    F_val = F(15, 14)
    w_box = F(1019, 250)
    require(F(4095, 6**6) < 1 - F_val ** (-2), "op-ball K'/N")
    require(D0 * F_val * max(w_box / 100, F(4095, 200 * 216)) < F(5, 8), "op-ball eta")
    s_tail = F(7, 8)
    require(F(17, 4 * 216) + s_tail**2 / (2 * (1 - s_tail * a_op)) < F(49, 100), "op-ball large N dominance")

    # 6. Check Eq. (27)-(28) permanent induction & local dominance on complex Hermitian matrices (n=5,6)
    rng = Random(2026)
    local_tested = 0
    op_tested = 0
    for n in (5, 6):
        for rank in (2, n):
            # Construct correlation matrix close to I: A = (1 - eps) I + eps * (V^* V normalized)
            V = [[complex(rng.randrange(-2, 3), rng.randrange(-2, 3)) for _ in range(n)] for _ in range(rank)]
            G_raw = [[sum(V[r][i].conjugate() * V[r][j] for r in range(rank)) for j in range(n)] for i in range(n)]
            if any(G_raw[i][i].real == 0 for i in range(n)):
                continue
            for eps, mode in ((0.08, "frob"), (0.002, "op")):
                A = [
                    [
                        1.0 + 0j
                        if i == j
                        else eps * G_raw[i][j] / ((G_raw[i][i].real * G_raw[j][j].real) ** 0.5)
                        for j in range(n)
                    ]
                    for i in range(n)
                ]
                u2 = sum(abs(A[i][j]) ** 2 for i in range(n) for j in range(n) if i != j)
                if mode == "frob" and u2 > (1 / 3) ** 2:
                    continue
                if mode == "op":
                    # Gershgorin upper bound on |||R|||_op
                    row_max = max(sum(abs(A[i][j]) for j in range(n) if j != i) for i in range(n))
                    if row_max > 0.01:
                        continue
                tab = {}
                for p_perm in permutations(range(n)):
                    v_p = 1.0 + 0j
                    for i, j in enumerate(p_perm):
                        v_p *= A[i][j]
                    ct = cycletype(p_perm)
                    tab[ct] = tab.get(ct, 0.0 + 0j) + v_p
                per_val = sum(v.real for v in tab.values())
                for lam in parts(n):
                    fl = f_dim(lam)
                    imm_val = sum(mn_char(lam, ct) * v.real for ct, v in tab.items()) / fl
                    require(imm_val <= per_val + 1e-12, f"local PSD test failed {n} {lam} {mode}")
                if mode == "frob":
                    local_tested += 1
                else:
                    # Also verify Eq. (28) permanent lower bound per(I+R) >= exp(0.49 * u^2)
                    import math

                    require(per_val >= math.exp(0.49 * u2) - 1e-12, f"Eq. (28) perm lb failed {n}")
                    op_tested += 1

    print(
        f"PASS All-N>=212 Derangement & Local Dominance: character identities={id_checks}, Naruse rect checks={naruse_checks}, "
        f"frob PSD tests={local_tested}, op-ball PSD+perm tests={op_tested}"
    )
    print(f"  Certified W=1019/250, c=1/16:   C_tot={float(r_kun[2]):.6f} < 17/4  = 4.25 (tail={float(r_kun[1]):.6f})")
    print(f"  Certified W=4,        c=1/20:   C_tot={float(r_w4_a[2]):.6f} < 31/10 = 3.10")
    print(f"  Certified W=4,        c=1/16:   C_tot={float(r_w4_b[2]):.6f} < 4     = 4.00 (tail={float(r_w4_b[1]):.6f})")
    print(f"  Certified W=4,        c=7/100:  C_tot={float(r_w4_c[2]):.6f} < 26/5  = 5.20")
    print(f"  Certified W=4,        c=2/25:   C_tot={float(r_w4_d[2]):.6f} < 19/2  = 9.50")
    print(f"  Certified n=212 W=8/5 c=1/10:   C_tot={float(r_212_a[2]):.6f} < 11/10 = 1.10")
    print(f"  Certified n=212 W=8/5 c=1/8:    C_tot={float(r_212_b[2]):.6f} < 13/10 = 1.30")
    print(f"  Certified n=212 W=8/5 c=3/20:   C_tot={float(r_212_c[2]):.6f} < 14/5  = 2.80")


def verify_bulk_impact_212():
    """Compute exact surviving bulk cores, min f^lam, and max character ratios at n = 212, 225, 250, plus concave dim bound."""
    def gen_cores(n, h):
        rem = n - h * h
        if rem < 0:
            return

        def rec(r, maxp, k):
            if r == 0:
                yield (0,) * k
                return
            if k == 0:
                return
            for v in range(min(r, maxp), -1, -1):
                if v * k < r:
                    break
                for rest in rec(r - v, v, k - 1):
                    yield (v,) + rest

        for p in rec(rem, rem, h):
            yield tuple(h + x for x in p)

    # Full exact scan of all surviving cores at n = 212
    n = 212
    surv212 = []
    for h in range(14, isqrt(n) + 1):
        for lam in gen_cores(n, h):
            if not boundary_closed(lam):
                surv212.append(lam)
    require(len(surv212) == 74, f"expected 74 surviving cores at n=212, got {len(surv212)}")

    L = comb(n, 2)
    min_f = None
    min_f_lam = None
    max_r2 = F(0)
    max_r3 = F(0)
    max_r4 = F(0)
    max_r22 = F(0)
    max_q = 0
    for lam in surv212:
        if lam[0] > max_q:
            max_q = lam[0]
        fl = f_dim(lam)
        if min_f is None or fl < min_f:
            min_f = fl
            min_f_lam = lam
        cs = [j - i for i, row in enumerate(lam) for j in range(row)]
        p1 = sum(cs)
        p2 = sum(c * c for c in cs)
        p3 = sum(c * c * c for c in cs)
        r2 = abs(F(p1, L))
        r3 = abs(F(p2 - L, 2 * comb(n, 3)))
        r4 = abs(F(p3 - (2 * n - 3) * p1, 6 * comb(n, 4)))
        r22 = abs(F(p1 * p1 - 3 * p2 + 2 * L, 6 * comb(n, 4)))
        if r2 > max_r2:
            max_r2 = r2
        if r3 > max_r3:
            max_r3 = r3
        if r4 > max_r4:
            max_r4 = r4
        if r22 > max_r22:
            max_r22 = r22

    # Check exact filtered-core optimization formula Eq. (5)-(6) for n = 212, 225, 250
    def exact_filtered_max_p1(n_val):
        best_p1 = -1
        best_q = 0
        for h in range(14, isqrt(n_val) + 1):
            s = n_val - h * h
            q_cap = min(n_val - h * (h - 1), 4 * (h - 1) - 1)
            for q in range(h, q_cap + 1):
                for b in range(h, q + 1):
                    if ordinary_binom_passes(q, h - 1, b):
                        continue
                    x1, x2 = q - h, b - h
                    t_rem = s - x1 - x2
                    if t_rem < 0 or t_rem > (h - 2) * x2:
                        continue
                    # Pack t_rem into rows 3..h (indices 2..h-1) with cap x2
                    xs = [x1, x2]
                    rem_left = t_rem
                    for _ in range(h - 2):
                        take = min(x2, rem_left)
                        xs.append(take)
                        rem_left -= take
                    p1_val = sum((h - (i + 1)) * x + x * (x + 1) // 2 for i, x in enumerate(xs))
                    if p1_val > best_p1:
                        best_p1 = p1_val
                    if q > best_q:
                        best_q = q
        return best_p1, best_q

    p1_212, q_212 = exact_filtered_max_p1(212)
    p1_225, q_225 = exact_filtered_max_p1(225)
    p1_250, q_250 = exact_filtered_max_p1(250)
    require(p1_212 == 272 and q_212 == 22, f"n=212 filtered p1 mismatch: {(p1_212, q_212)}")
    require(max_r2 == F(272, comb(212, 2)), "n=212 exact max_r2 mismatch")
    require(p1_225 == 572 and q_225 == 28, f"n=225 filtered p1 mismatch: {(p1_225, q_225)}")
    require(p1_250 == 1287 and q_250 == 38, f"n=250 filtered p1 mismatch: {(p1_250, q_250)}")

    # Verify AM-GM dimension lower bound Eq. (10) on all 74 surviving cores at n=212
    for lam in surv212:
        q, h = lam[0], len(lam)
        lb = F(factorial(n), F(q + h, 2) ** n)
        require(f_dim(lam) >= lb, f"Eq. (10) failed on {lam}")

    # Verify Eq. (11) concave vertex lower bound at n=212 for W=4, H=1 (Q=58, D=14 -> actually Q_212=22, D=14)
    def concave_vertex_min_log10(n_val, Q, D):
        import math

        def log_G(x):
            m = math.floor(x)
            frac = x - m
            return math.lgamma(m + 1) + frac * math.log(m + 1)

        best = 1e18
        log_nf = math.lgamma(n_val + 1)
        for a in range(0, D + 1):
            rem = n_val - a * Q
            if rem < 0:
                break
            if rem == 0:
                ys = [float(Q)] * a + [0.0] * (D - a)
                ls = [ys[i] + D - (i + 1) for i in range(D)]
                lv = sum(math.log(ls[i] - ls[j]) for i in range(D) for j in range(i + 1, D))
                val = (log_nf + lv - sum(log_G(x) for x in ls)) / math.log(10)
                if val < best:
                    best = val
            else:
                for b_cnt in range(1, D - a + 1):
                    t_val = rem / b_cnt
                    if 0.0 < t_val < float(Q):
                        ys = [float(Q)] * a + [t_val] * b_cnt + [0.0] * (D - a - b_cnt)
                        ls = [ys[i] + D - (i + 1) for i in range(D)]
                        lv = sum(math.log(ls[i] - ls[j]) for i in range(D) for j in range(i + 1, D))
                        val = (log_nf + lv - sum(log_G(x) for x in ls)) / math.log(10)
                        if val < best:
                            best = val
        return best

    v_lb_212_filt = concave_vertex_min_log10(212, 22, 14)
    v_lb_212_box4 = concave_vertex_min_log10(212, 52, 14)
    min_f_log10 = log10(min_f)
    require(v_lb_212_filt <= min_f_log10 + 1e-9, "concave vertex lower bound violated")

    print(
        f"PASS Bulk at n=212 (74 surviving cores, h=14, max_q={max_q} = {max_q/212:.4f}n):\n"
        f"  exact min log10(f^lam) = {min_f_log10:.4f} at {min_f_lam}\n"
        f"  concave vertex lb (Q=22,D=14) = {v_lb_212_filt:.4f}; (Q=52,D=14) = {v_lb_212_box4:.4f}\n"
        f"  exact max |r((12))|     = {max_r2} = {float(max_r2):.6f}\n"
        f"  exact max |r((123))|    = {max_r3} = {float(max_r3):.6f}\n"
        f"  exact max |r((1234))|   = {max_r4} = {float(max_r4):.6f}\n"
        f"  exact max |r((12)(34))| = {max_r22} = {float(max_r22):.6f}\n"
        f"  exact filtered core p1 max: n=212 -> {p1_212} (q<={q_212}); n=225 -> {p1_225} (q<={q_225}); n=250 -> {p1_250} (q<={q_250})"
    )


def main():
    verify_call1_algebraic_box()
    verify_call2_derangement_and_local()
    verify_bulk_impact_212()
    print("ALL WIDTH-4, DERANGEMENT, AND BULK-212 CHECKS PASSED")


if __name__ == "__main__":
    main()
