#!/usr/bin/env python3
"""Finite regressions for 'Arbitrary distortion on the first Schreier family'.

Run with python3 -I -B early-schreier-check.py. Only standard library modules
are used. All comparisons use integers or fractions, including the implicit
norm bounds. We test flat vectors, a finite model of profile selection,
two entropy estimates, and the conversion of grouped probabilities to block
coefficients. None of these tests proves general norm bounds, entropy estimates,
infinite Ramsey selection or the claimed distortion result.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


UNIT = 10**10           # units for vector norms
WEIGHT = 10**20         # units for squared profile weights
SIZE = 384


def ceildiv(x, y):
    return -(-x // y)


def weights(upper):
    """Directed bounds for alpha_j^2 and the *entire* remaining tail."""
    last = SIZE.bit_length()
    stop = 32768
    div = ceildiv if upper else int.__floordiv__
    one = [0] + [div(WEIGHT, (64*j)**2) for j in range(1, last+1)]
    # Integral remainder for sum_{j > stop} 1/j^2 lies in [1/(stop+1),1/stop].
    tail = div(WEIGHT, 64**2*(stop + int(not upper)))
    tail += sum(div(WEIGHT, (64*j)**2) for j in range(last+1, stop+1))
    rest = [0]*(last+2)
    rest[last+1] = tail
    for j in reversed(range(1, last+1)):
        rest[j] = rest[j+1] + one[j]
    return one, rest


def flat(upper):
    """Directed norm table for initial segments of the constant vector 1.

    Every test extends to a consecutive partition. Splitting pieces only
    increases the tested sum, so exactly min(h,d) pieces suffice. For h >= 2
    and d > h the two half-partitions use strictly shorter vectors. Thus
    the implicit equation can be evaluated directly by increasing d.
    """
    a, tail = weights(upper)
    sigma = [[0]*(SIZE+1) for _ in range(SIZE.bit_length()+1)]
    norms = sigma[0]
    for d in range(1, SIZE+1):
        begin = max(1, (d-1).bit_length())
        total = tail[begin] * (d*UNIT)**2
        for j in range(1, begin):
            half = 1 << (j-1)
            prev = sigma[j-1]
            best = max(prev[i]+prev[d-i] for i in range(half, d//2+1))
            sigma[j][d] = best
            total += a[j] * best**2
        for j in range(begin, len(sigma)):
            sigma[j][d] = d*UNIT
        root = isqrt(total // WEIGHT)
        if upper and root**2 * WEIGHT < total:
            root += 1
        norms[d] = max(UNIT, root)
    # Independent first-piece recursion, with no equal-half splitting.
    prev = norms
    for h in range(2, 17):
        cur = [d*UNIT if d <= h else
               max(norms[i]+prev[d-i] for i in range(1, d-h+2))
               for d in range(SIZE+1)]
        if h & (h-1) == 0:
            assert cur == sigma[h.bit_length()-1]
        prev = cur
    return sigma, tail


def check_flat():
    low, tail_lo = flat(False)
    high, tail_hi = flat(True)
    assert 4*tail_hi[1] < WEIGHT
    assert all(lo <= hi for u, v in zip(low, high) for lo, hi in zip(u, v))
    first = next(d for d in range(1, SIZE+1) if low[0][d] > UNIT)
    assert all(v == UNIT for v in high[0][1:first])
    assert low[1][SIZE] > 2*UNIT  # the recursive norm affects two-piece tests
    count = 0
    for d in range(1, SIZE+1):
        assert high[0][d]-low[0][d] < UNIT//10**6
        # At J = ceil(log2 d), J/2 <= log2(1+d) <= J+1.
        J = max(1, (d-1).bit_length())
        assert tail_lo[J]*100**2*J >= 2*WEIGHT
        assert tail_hi[J]*32**2*(J+1) <= WEIGHT
        for j in range(1, len(high)):
            assert tail_hi[j] * high[j][d]**2 <= WEIGHT * low[0][d]**2
        for m in range(2, d+1):
            if d % m or m*high[0][d//m] > 2*low[0][d]:
                continue
            for j in range(1, len(high)):
                assert m*high[j][d] <= 2*(m+2**j)*low[0][d]
                count += 1
    assert count > 1000
    print("Flat lengths 1 through", SIZE, "first norm above one at", first)
    print("Norm at", SIZE, "lies in", [low[0][SIZE], high[0][SIZE]], "/", UNIT)
    print("Certified m-average inequalities:", count)
    return first


def minus_log_lower(x):
    """Rational lower bound on -log(x) using the atanh series and its tail."""
    z = (x-1)/(x+1)
    part = sum(z**i/i for i in range(1, 16, 2))
    return -2*(part+abs(z)**17/(17*(1-z*z)))


def check_entropy(first):
    # Below 'first', the all-ones vector has norm 1. Monotonicity then
    # identifies the restricted primal norm with linfinity. Its positive dual
    # unit ball consists of subprobabilities, and h itself maximizes E(h,.).
    # For dyadic entries, E(h)/log(2) is rational.
    def entropy2(h):
        assert sum(h) == 1 and len(h) < first
        assert all(x.numerator == 1 and x.denominator & (x.denominator-1) == 0 for x in h)
        return -sum(x*(x.denominator.bit_length()-1) for x in h)

    def mean(rows):
        return tuple(x/len(rows) for row in rows for x in row)

    for m, depth in [(2, 5), (4, 2)]:
        rows = [(F(1, 2), F(1, 4), F(1, 4)) if i % 2 else (F(1),)
                for i in range(m**depth)]
        defect = sum(map(entropy2, rows))/len(rows) - entropy2(mean(rows))
        total = F(0)
        for _ in range(depth):
            groups = [rows[i:i+m] for i in range(0, len(rows), m)]
            total += sum(sum(map(entropy2, g))/m - entropy2(mean(g))
                         for g in groups)/len(groups)
            rows = list(map(mean, groups))
        assert total == defect == depth*(m.bit_length()-1)

    # Test the entropy comparison with subprobabilities g=h*r^2. The
    # associated h/g_h vector is identically 1. Include ratios above one.
    h = (F(1, 2), F(1, 4), F(1, 4))
    count = mixed = 0
    for ratios in product([F(i, 8) for i in range(5, 12)], repeat=3):
        g = tuple(x*r*r for x,r in zip(h, ratios))
        if sum(g) > 1:
            continue
        hellinger2 = sum(x*(1-r)**2 for x,r in zip(h, ratios))
        defect_lower = sum(x*minus_log_lower(r*r) for x,r in zip(h, ratios))
        err = sum(abs(x-y) for x,y in zip(h,g))
        assert err*err <= 4*hellinger2 <= 4*defect_lower
        count += 1
        mixed += int(min(ratios) < 1 < max(ratios))
    assert mixed > 0
    print("Two entropy trees and", count, "subprobability comparisons passed.")


def check_bands():
    """A synthetic model with overlapping errors and escaping coordinates."""
    # Columns 1..13 represent j with 2^j restrictions. All endpoints matter.
    m = (3, 5, 9, 17, 33)
    J = (6, 8, 10, 12, 14)
    eps = F(1, 16)
    union = set()
    discarded = []
    for i in range(4):
        limit = {i+2: F(1, 2), 6: eps/2}
        sample = dict(limit)
        sample[5 if i < 3 else 4] = eps/2
        sample[J[i]+1] = F(1, 3)
        sample[J[i+1]] = F(1, 4)
        sample[15] = eps/2
        assert sum(x*x for x in sample.values()) <= 1
        assert sum(x*x for j, x in limit.items() if 2**j > m[i+1]) < eps**2
        assert sum((sample.get(j, 0)-limit.get(j, 0))**2
                   for j in range(1, J[i]+1)) < eps**2
        assert sum(x*x for j, x in sample.items() if j > J[i+1]) < eps**2
        keep = {j for j in range(1, 16) if
                m[i] < 2**j <= m[i+1] or J[i] < j <= J[i+1]}
        assert not union.intersection(keep)
        union.update(keep)
        e = {j: x for j, x in sample.items() if 2**j > m[i] and j not in keep}
        assert sum(x*x for x in e.values()) <= (3*eps)**2
        discarded.append(e)
    assert sum(sum(e.values()) for e in discarded) <= 1
    assert all(15 in e for e in discarded)  # errors need not be disjoint
    assert 8 in union and 14 in union
    print("Profile mask and error checks passed for four synthetic profiles.")


def check_coefficients():
    """Check all tuples in a finite thinning, using squared moduli at p=2."""
    positions = (7, 11, 12, 15, 21, 33, 48, 57, 78)
    # The first three blocks can start at arbitrary late coordinates, but
    # their positions 1,2,3 are inadmissible. A sparse thinning stays indexed
    # in the original sequence when selecting the final union.
    early = (1, 2, 3)
    assert len(early) > min(early) and len(early) <= min(1000*s for s in early)
    # Unit blocks have disjoint support and rational squared moduli.
    prob = {s: {2*s: F(1, s+1), 2*s+1: F(s, s+1)} for s in positions}
    cases = 0
    for lengths in [(1, 2), (2, 3), (2, 1, 3)]:
        n = sum(lengths)
        for selected in combinations(positions, n):
            assert n <= min(selected)
            flat = {}
            target = {}
            offset = 0
            for size in lengths:
                group = selected[offset:offset+size]
                offset += size
                squared_coefficient = F(1, size*len(lengths))
                for s in group:
                    for j, mass in prob[s].items():
                        flat[j] = mass*squared_coefficient
                for j in flat.keys() - target.keys():
                    target[j] = sum(prob[s].get(j, 0) for s in group)/size/len(lengths)
            assert flat == target and sum(flat.values()) == 1
            # A single uniform coefficient for all groups fails here.
            assert any(mass/n != flat[j] for s in selected for j,mass in prob[s].items())
            cases += 1
    assert cases == 294
    print("Grouped coefficient and block-index checks passed on", cases, "tuples.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run these checks.")
    check_entropy(check_flat())
    check_bands()
    check_coefficients()
    print("Finite checks only. The infinite selection and distortion claims are analytic.")
