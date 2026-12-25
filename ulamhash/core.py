"""Exact small-scale census and seeded Monte Carlo for LSH distortion of
Ulam similarity (normalised longest common subsequence of two rankings).

Only the abstract of arXiv:2612.40672 was read.  The hash families here are
the lab's own formalisations (trivial / position / k-subset order /
record scan / cut partition / parity / first element / prefix set, and
mixtures of them), not the paper's alternating record-scan construction,
whose definition needs the full text.  Standard library only; collision
probabilities in the census are exact ``Fraction`` values.
"""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
import math
import random


# ---------------------------------------------------------------- basics

def lis_length(sigma):
    """Length of the longest increasing subsequence of a permutation."""
    tails = []
    for x in sigma:
        i = bisect_left(tails, x)
        if i == len(tails):
            tails.append(x)
        else:
            tails[i] = x
    return len(tails)


def lis_length_dp(sigma):
    """O(n^2) DP oracle for lis_length (independent implementation)."""
    best = [1] * len(sigma)
    for i in range(len(sigma)):
        for j in range(i):
            if sigma[j] < sigma[i]:
                best[i] = max(best[i], best[j] + 1)
    return max(best) if best else 0


def relative_perm(pi, sigma):
    """Relabel sigma by positions in pi; LCS(pi, sigma) = LIS of this."""
    pos = [0] * len(pi)
    for i, e in enumerate(pi):
        pos[e] = i
    return tuple(pos[e] for e in sigma)


def ulam_similarity(pi, sigma):
    """Normalised LCS length, exact Fraction."""
    return Fraction(lis_length(relative_perm(pi, sigma)), len(pi))


def similarity_vs_identity(sigma):
    return Fraction(lis_length(sigma), len(sigma))


def parity(sigma):
    inv = sum(1 for i in range(len(sigma)) for j in range(i + 1, len(sigma))
              if sigma[i] > sigma[j])
    return inv % 2


# ------------------------------------------------------- record-scan hash

def record_sequence(order, prio):
    """Left-to-right minima of prio along order (the record scan)."""
    out = []
    best = None
    for e in order:
        if best is None or prio[e] < best:
            best = prio[e]
            out.append(e)
    return tuple(out)


def record_hash(order, prio, depth=1):
    """Alternating record scans reusing the *same* priorities.

    Depth >= 2 collapses to the single global-minimum element: the record
    sequence has decreasing priorities, so a right-to-left record scan of
    it keeps only its last element.  This is a property of this lab
    formalisation, recorded as an ablation, not a claim about the paper.
    """
    cur = list(order)
    for d in range(depth):
        if d % 2 == 1:
            cur = list(reversed(record_sequence(list(reversed(cur)), prio)))
        else:
            cur = list(record_sequence(cur, prio))
        if len(cur) <= 1:
            break
    return tuple(cur)


def fresh_record_collision(sigma, depth, trials, seed):
    """Monte Carlo collision prob. of alternating record scans with fresh
    independent priorities at every depth (seed shared between rankings)."""
    n = len(sigma)
    rng = random.Random(seed)
    identity = tuple(range(n))
    hits = 0
    for _ in range(trials):
        prios = []
        for _d in range(depth):
            p = list(range(n))
            rng.shuffle(p)
            prios.append(p)

        def h(order):
            cur = list(order)
            for d in range(depth):
                if d % 2 == 1:
                    cur = list(reversed(
                        record_sequence(list(reversed(cur)), prios[d])))
                else:
                    cur = list(record_sequence(cur, prios[d]))
                if len(cur) <= 1:
                    break
            return tuple(cur)

        hits += h(identity) == h(sigma)
    return hits / trials


# ------------------------------------------------- exact family census

def family_vectors(n):
    """Exact collision probabilities vs the identity ranking, per family.

    Returns (perms, lis_dict, {family_name: {sigma: Fraction}}).
    Feasible for n <= 6 (720 permutations, seed spaces enumerated).
    """
    perms = list(permutations(range(n)))
    lis = {s: lis_length(s) for s in perms}
    fams = {}
    fams["trivial"] = {s: Fraction(1) for s in perms}
    fams["position"] = {
        s: Fraction(sum(1 for i, e in enumerate(s) if e == i), n)
        for s in perms}
    for k in range(2, n + 1):
        subsets = list(combinations(range(n), k))
        vec = {}
        for sigma in perms:
            pos = [0] * n
            for i, e in enumerate(sigma):
                pos[e] = i
            agree = sum(
                1 for sub in subsets
                if all(pos[sub[i]] < pos[sub[i + 1]] for i in range(k - 1)))
            vec[sigma] = Fraction(agree, len(subsets))
        fams[f"ksub{k}"] = vec
    coll = Counter()
    for prio in perms:
        hid = record_hash(tuple(range(n)), prio, 1)
        for sigma in perms:
            if record_hash(sigma, prio, 1) == hid:
                coll[sigma] += 1
    fams["record1"] = {s: Fraction(coll[s], len(perms)) for s in perms}
    subsets = [frozenset(c) for r in range(n + 1)
               for c in combinations(range(n), r)]
    vec = {}
    for sigma in perms:
        pos = [0] * n
        for i, e in enumerate(sigma):
            pos[e] = i
        cnt = 0
        for sub in subsets:
            ok = True
            for part in (sub, frozenset(range(n)) - sub):
                sp = sorted(part)
                if any(pos[sp[i]] > pos[sp[i + 1]]
                       for i in range(len(sp) - 1)):
                    ok = False
                    break
            cnt += ok
        vec[sigma] = Fraction(cnt, len(subsets))
    fams["cutpartition"] = vec
    fams["parity"] = {s: Fraction(1 if parity(s) == 0 else 0) for s in perms}
    fams["first"] = {s: Fraction(1 if s[0] == 0 else 0) for s in perms}
    for m in range(1, n):
        fams[f"prefixset{m}"] = {
            s: Fraction(1 if set(s[:m]) == set(range(m)) else 0)
            for s in perms}
    return perms, lis, fams


def family_stats(n, vec, lis):
    """Violations of p <= s, zero-collision count, ratio range s/p."""
    ratios = []
    viol = zero = 0
    worst = None
    for sigma, p in vec.items():
        s = Fraction(lis[sigma], n)
        if p > s:
            viol += 1
        if p == 0:
            zero += 1
        else:
            r = s / p
            ratios.append(r)
            if worst is None or r > worst[0]:
                worst = (r, sigma)
    return {
        "violations": viol,
        "zeros": zero,
        "min_ratio": min(ratios),
        "max_ratio": max(ratios),
        "worst_sigma": worst[1],
        # distortion after optimal rescaling p -> c*p with c = min s/p
        "scaled_distortion": max(ratios) / min(ratios),
    }


# ------------------------------------------------------------- mixtures

# Rational mixture weights found by LP exploration (scipy/HiGHS, float)
# and verified exactly below with Fractions.  D = distortion achieved:
# s/D <= p_mix(sigma) <= s for every sigma in the census.
MIXTURES = {
    3: ({"trivial": Fraction(1, 3), "ksub2": Fraction(1, 2),
         "parity": Fraction(1, 6)}, Fraction(1)),
    4: ({"trivial": Fraction(1, 4), "ksub2": Fraction(3, 8),
         "ksub3": Fraction(1, 8), "ksub4": Fraction(1, 4)}, Fraction(8, 5)),
    5: ({"trivial": Fraction(1, 5), "ksub2": Fraction(1, 3),
         "ksub3": Fraction(1, 3), "ksub4": Fraction(2, 15)}, Fraction(9, 5)),
    6: ({"trivial": Fraction(1, 6), "ksub2": Fraction(1, 4),
         "ksub3": Fraction(1, 3), "ksub4": Fraction(7, 30),
         "parity": Fraction(1, 60)}, Fraction(2)),
}


def mixture_collision(weights, fams, sigma):
    return sum(w * fams[name][sigma] for name, w in weights.items())


def mixture_distortion(n, weights, perms, lis, fams):
    """Exact (min s/p, max s/p, argmax sigma); p>0 everywhere required."""
    ratios = {}
    for sigma in perms:
        p = mixture_collision(weights, fams, sigma)
        assert p > 0, sigma
        ratios[sigma] = Fraction(lis[sigma], n) / p
    worst = max(ratios, key=ratios.get)
    return min(ratios.values()), max(ratios.values()), worst


# ------------------------------------------- large-n structured rankings

def inc_subseq_count(sigma, k):
    """Exact number of increasing subsequences of length k (BIT DP)."""
    n = len(sigma)
    if k == 1:
        return n
    cur = [1] * n
    for _length in range(2, k + 1):
        bit = [0] * (n + 2)

        def bit_add(i, v):
            i += 1
            while i < len(bit):
                bit[i] += v
                i += i & -i

        def bit_sum(i):  # sum over values < i
            total = 0
            while i > 0:
                total += bit[i]
                i -= i & -i
            return total

        new = [0] * n
        for pos, x in enumerate(sigma):
            new[pos] = bit_sum(x)
            bit_add(x, cur[pos])
        cur = new
    return sum(cur)


def ksub_collision(sigma, k):
    """Exact k-subset-order collision probability vs identity."""
    return Fraction(inc_subseq_count(sigma, k), math.comb(len(sigma), k))


def structured_sigmas(n):
    out = {
        "reverse": tuple(range(n - 1, -1, -1)),
        "blockswap": tuple(list(range(n // 2, n)) + list(range(n // 2))),
        "rotation": tuple(list(range(1, n)) + [0]),
        "evens-odds": tuple(list(range(0, n, 2)) + list(range(1, n, 2))),
        "decblocks4": tuple(
            e for b in range(0, n, 4)
            for e in range(min(b + 4, n) - 1, b - 1, -1)),
    }
    m = math.isqrt(n)
    if m * m == n:
        out["grid-transpose"] = tuple((i % m) * m + i // m for i in range(n))
    return out


def random_sigma(n, seed):
    rng = random.Random(seed)
    s = list(range(n))
    rng.shuffle(s)
    return tuple(s)
