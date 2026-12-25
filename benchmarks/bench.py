"""Benchmark tables for ulamhash-lab.  Run: python3 -m benchmarks.bench"""
from collections import Counter
from fractions import Fraction
from itertools import permutations
import math

from ulamhash.core import (
    MIXTURES, family_stats, family_vectors, fresh_record_collision,
    ksub_collision, lis_length, mixture_distortion, random_sigma,
    structured_sigmas,
)


def table1_lis_census():
    print("== 1. LIS census (s = LIS/n vs identity) ==")
    for n in range(2, 9):
        dist = Counter(lis_length(s) for s in permutations(range(n)))
        mean = sum(k * v for k, v in dist.items()) / math.factorial(n)
        print(f"n={n} dist={sorted(dist.items())} E[LIS]={mean:.4f} "
              f"E[s]={mean / n:.4f}")


def table2_family_stats_n6():
    print("\n== 2. Family census at n=6 (p vs s=LIS/6) ==")
    perms, lis, fams = family_vectors(6)
    for name, vec in fams.items():
        st = family_stats(6, vec, lis)
        print(f"{name:14s} viol={st['violations']:4d} zero={st['zeros']:4d} "
              f"s/p in [{float(st['min_ratio']):.4f},"
              f"{float(st['max_ratio']):.4f}] "
              f"scaledD={float(st['scaled_distortion']):.4f} "
              f"worst={st['worst_sigma']}")


def table3_scaled_distortion_by_n():
    print("\n== 3. Scaled distortion / violations by n ==")
    for n in range(2, 7):
        perms, lis, fams = family_vectors(n)
        row = []
        for name in ("position", "ksub2", "ksub3", "record1",
                     "cutpartition", "trivial"):
            if name not in fams:
                continue
            st = family_stats(n, fams[name], lis)
            row.append(f"{name}:D={float(st['scaled_distortion']):.3f}"
                       f"/v{st['violations']}/z{st['zeros']}")
        print(f"n={n} " + "  ".join(row))


def table4_record1_support():
    print("\n== 4. record1 support and ratio range ==")
    for n in range(2, 7):
        perms, lis, fams = family_vectors(n)
        support = [s for s in perms if fams["record1"][s] > 0]
        st = family_stats(n, fams["record1"], lis)
        print(f"n={n} support={len(support)}/{len(perms)} "
              f"(all sigma0=0: {all(s[0] == 0 for s in support)}) "
              f"s/p in [{st['min_ratio']}, {st['max_ratio']}] "
              f"viol={st['violations']}")


def table5_mixtures():
    print("\n== 5. Exact mixture distortion (LP-found rational weights) ==")
    for n, (weights, d) in sorted(MIXTURES.items()):
        perms, lis, fams = family_vectors(n)
        lo, hi, worst = mixture_distortion(n, weights, perms, lis, fams)
        wtxt = ", ".join(f"{k}={v}" for k, v in weights.items())
        print(f"n={n} D={d}={float(d):.4f} s/p in [{lo}, {hi}] "
              f"worst={worst} weights: {wtxt}")


def table6_ksub_large_structured():
    print("\n== 6. k-subset order hash, structured sigma, exact p ==")
    for n in (16, 64, 256, 1024):
        for name, sigma in structured_sigmas(n).items():
            s = Fraction(lis_length(sigma), n)
            cells = []
            for k in (2, 3, 4, 5, 6):
                p = ksub_collision(sigma, k)
                cells.append(f"k{k}:s/p={float(s / p):.2f}" if p else
                             f"k{k}:p=0")
            print(f"n={n:5d} {name:15s} s={float(s):.4f} " + " ".join(cells))


def table7_random_sigma():
    print("\n== 7. Random sigma (seeded): LIS and exact ksub p ==")
    for n in (64, 256, 1024):
        for seed in (7, 8, 9):
            sigma = random_sigma(n, seed)
            s = Fraction(lis_length(sigma), n)
            cells = []
            for k in (2, 3, 4, 5):
                p = ksub_collision(sigma, k)
                cells.append(f"k{k}:p={float(p):.4f},s/p={float(s / p):.2f}")
            print(f"n={n:5d} seed={seed} LIS={lis_length(sigma)} "
                  f"s={float(s):.4f} " + " ".join(cells))


def table8_fresh_record_mc():
    print("\n== 8. Fresh-priority alternating record scans (MC, n=64) ==")
    n = 64
    for name, sigma in structured_sigmas(n).items():
        s = lis_length(sigma) / n
        ps = [fresh_record_collision(sigma, d, 4000, seed=42 + d)
              for d in (1, 2, 3, 4, 6)]
        ratios = [round(s / p, 2) if p else None for p in ps]
        print(f"{name:15s} s={s:.4f} p(depth1,2,3,4,6)="
              f"{[round(p, 4) for p in ps]} s/p={ratios}")


def table9_ablations_large():
    print("\n== 9. Ablations at large n: position / trivial / parity ==")
    for n in (64, 256, 1024):
        for name, sigma in structured_sigmas(n).items():
            s = Fraction(lis_length(sigma), n)
            fixed = sum(1 for i, e in enumerate(sigma) if e == i)
            p_pos = Fraction(fixed, n)
            print(f"n={n:5d} {name:15s} s={float(s):.4f} "
                  f"position p={float(p_pos):.4f} "
                  f"trivial scaledD={n} (p=1/n after scaling)")


def table10_hard_pairs():
    print("\n== 10. Hard pairs at n=256: who breaks k-subset hashes ==")
    n = 256
    cands = dict(structured_sigmas(n))
    cands["random7"] = random_sigma(n, 7)
    for name, sigma in cands.items():
        s = Fraction(lis_length(sigma), n)
        # smallest k with p_k <= s (no violation) and s/p_k there
        chosen = None
        for k in range(2, 9):
            p = ksub_collision(sigma, k)
            if p and p <= s:
                chosen = (k, float(s / p))
                break
        print(f"{name:15s} s={float(s):.4f} first k with p_k<=s: {chosen}")


if __name__ == "__main__":
    table1_lis_census()
    table2_family_stats_n6()
    table3_scaled_distortion_by_n()
    table4_record1_support()
    table5_mixtures()
    table6_ksub_large_structured()
    table7_random_sigma()
    table8_fresh_record_mc()
    table9_ablations_large()
    table10_hard_pairs()
