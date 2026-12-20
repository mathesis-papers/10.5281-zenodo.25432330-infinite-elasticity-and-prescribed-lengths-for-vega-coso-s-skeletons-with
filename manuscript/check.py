"""Exact checks for the Laurent construction and the orbit intervals."""
from collections import defaultdict
from itertools import combinations
from math import comb


def times(a, b):
    product = defaultdict(int)
    for i, c in a.items():
        for j, d in b.items():
            product[i+j] += c*d
    return {i: c for i, c in product.items() if c}


def check(n, facets):
    full = (1 << n) - 1
    masks = range(full + 1)
    faces = {s for s in masks if any(s & f == s for f in facets)}
    forbidden = [s for s in masks if s not in faces and
                 all(s ^ (1 << i) in faces for i in range(n) if s >> i & 1)]
    base = 4 * max(2, len(forbidden)) + 1
    u, z = base**(n+1), base**n
    w = {0: 1, u: 1, -u: 1}
    for j, s in enumerate(forbidden, 1):
        for a in (j*z, -j*z):
            w[a] = -1
            for i in range(n):
                if s >> i & 1:
                    w[a + base**i] = w[a - base**i] = 1
    products = {0: {0: 1}}
    signed = {}
    for s in masks:
        if s:
            i = s.bit_length()-1
            products[s] = times(products[s ^ (1 << i)], {0: 1, base**i: 1, -base**i: 1})
        p = signed[s] = times(products[s], w)
        assert all(p[-i] == c for i, c in p.items())
        assert sum(p.values()) % 2
        assert (min(p.values()) > 0) == (full ^ s in faces)
    # Enumerate every split of each admissible squarefree prime product.
    high = 1 << n
    allowed = {s for s in masks if s} | {s | high for s in masks if min(signed[s].values()) > 0}
    atoms = {s for s in allowed if not any(t & s == t and s ^ t in allowed for t in allowed)}
    def partitions(s, low):
        if not s:
            yield ()
        for a in atoms:
            if a >= low and s & a == a:
                for tail in partitions(s ^ a, a):
                    yield (a,) + tail
    actual = list(partitions(full | high, 1))
    expected = [tuple([1 << i for i in range(n) if f >> i & 1] + [high | (full ^ f)])
                for f in facets]
    assert sorted(actual) == sorted(expected)
    for f in facets:
        assert times(signed[full ^ f], products[f]) == signed[full]
    return len(masks)


count = tests = 0
for n in range(1, 5):
    subsets = range(1, 1 << n)
    for size in range(1, comb(n, n//2)+1):
        for fs in combinations(subsets, size):
            if any(a & b in (a, b) for a, b in combinations(fs, 2)):
                continue
            if any(all(not (f >> i & 1) for f in fs) for i in range(n)):
                continue
            tests += check(n, fs)
            count += 1
print(count, "labelled complexes,", tests, "signed products")
for n in range(2, 202):
    lengths = {n}
    for i in range(1, (n-1)//2+1):
        assert comb(2*i, i) >= 2 and comb(2*i, i) % 2 == 0
        lengths.add(1 + n - 2*i)
        if n - 2*i >= 3:
            lengths.add(2 + n - 2*i - 2)
    lower = 2 if n == 2 or n % 2 else 3
    assert lengths == set(range(lower, n+1))
print("200 orbit intervals for positive orbit parameter")

