"""Exact integer path counts in the periodic blockade-constrained PXP chain."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations


def rotate(word, n):
    return ((word << 1) & ((1 << n) - 1)) | (word >> (n - 1))


def roots(n):
    return (word for word in range(1 << n) if not word & rotate(word, n))


@lru_cache(maxsize=4096)
def flips(word, n):
    left = rotate(word, n)
    right = (word >> 1) | ((word & 1) << (n - 1))
    available = ((1 << n) - 1) & ~(left | right)
    bits = []
    while available:
        bit = available & -available
        bits.append(bit)
        available ^= bit
    return tuple(bits)


def step(layer, root, n, forward):
    following = defaultdict(int)
    for word, amplitude in layer.items():
        for bit in flips(word, n):
            if bool((word ^ root) & bit) != forward:
                following[word ^ bit] += amplitude
    return dict(following)


def local_weights(word, n):
    available = flips(word, n)
    result = {}
    for bit in available:
        i = bit.bit_length() - 1
        empty_two_away = 2 - ((word >> ((i - 2) % n)) & 1) - ((word >> ((i + 2) % n)) & 1)
        shift = empty_two_away if word & bit else -2 * empty_two_away
        result[word ^ bit] = 2 * (len(available) - 1) + shift
    return result


def predicted(root, n):
    patterns = ('0', '10', '100', '10100')
    for pattern in patterns:
        if n % len(pattern):
            continue
        word = int(pattern * (n // len(pattern)), 2)
        for _ in range(len(pattern)):
            if root == word:
                return pattern
            word = rotate(word, n)
    return None


def exhaustive(n):
    counts = defaultdict(int)
    tested = 0
    for root in roots(n):
        tested += 1
        first = step({root: 1}, root, n, True)
        second = step(first, root, n, True)
        back = step(second, root, n, False)
        assert set(back) == set(first)
        assert back == local_weights(root, n)
        exact = len(set(back.values())) == 1
        family = predicted(root, n)
        assert exact == bool(family), (n, root, back)
        if exact:
            counts[family] += 1
    return {'length': n, 'tested': tested, 'seeds_per_family': dict(sorted(counts.items()))}


def leakage(root, n, depth):
    """Squared norm of the component of H^- v_depth orthogonal to v_(depth-1)."""
    layer = {root: 1}
    for _ in range(depth):
        previous = layer
        layer = step(layer, root, n, True)
    back = step(layer, root, n, False)
    previous_norm = sum(a * a for a in previous.values())
    layer_norm = sum(a * a for a in layer.values())
    inner = sum(a * back.get(word, 0) for word, a in previous.items())
    assert inner == layer_norm
    back_norm = sum(a * a for a in back.values())
    return Fraction(back_norm, layer_norm) - Fraction(inner**2, layer_norm * previous_norm)


def graph_check(neighbors, root):
    """Check the local rule against a direct walk on a general blockade graph."""
    n = len(neighbors)
    def sites(word):
        return [i for i, adj in enumerate(neighbors) if not adj & word]
    first = sites(root)
    layer = defaultdict(int)
    for i in first:
        word = root ^ (1 << i)
        for j in sites(word):
            if j != i:
                layer[word ^ (1 << j)] += 1
    counts = {i: 0 for i in first}
    for second, weight in layer.items():
        for i, j in combinations((k for k in range(n) if (root ^ second) & (1 << k)), 2):
            if i in counts:
                counts[i] += weight
            if j in counts:
                counts[j] += weight
    addable = sum(1 << i for i in first if not root & (1 << i))
    expected = {}
    for i in first:
        if root & (1 << i):
            correction = sum(1 for adj in neighbors if adj & root == 1 << i)
        else:
            correction = -2 * (neighbors[i] & addable).bit_count()
        expected[i] = 2*(len(first)-1) + correction
    assert counts == expected
    return len(set(counts.values())) == 1


def check_graph_families():
    graph_count = seed_count = 0
    for n in range(1, 6):
        possible = list(combinations(range(n), 2))
        for mask in range(1 << len(possible)):
            adjacent = [0] * n
            for e, (i, j) in enumerate(possible):
                if mask & (1 << e):
                    adjacent[i] |= 1 << j
                    adjacent[j] |= 1 << i
            graph_count += 1
            for root in range(1 << n):
                if all(not (root & (1 << i) and root & a) for i, a in enumerate(adjacent)):
                    graph_check(adjacent, root)
                    seed_count += 1
    open_cases = []
    for n in range(5, 17):
        adj = [((1 << (i+1)) | ((1 << i) >> 1)) & ((1 << n)-1) for i in range(n)]
        total = exact = 0
        for root in range(1 << n):
            if root & (root << 1):
                continue
            total += 1
            occupied = [i for i in range(n) if root & (1 << i)]
            predicted_exact = False
            if occupied:
                gaps = [j-i for i,j in zip(occupied, occupied[1:])]
                if occupied[0] <= 1 and occupied[-1] >= n-2 and all(g <= 3 for g in gaps):
                    flags = [occupied[0], *(g-2 for g in gaps), n-1-occupied[-1]]
                    predicted_exact = all(a == b for a,b in zip(flags,flags[2:]))
            actual = graph_check(adj, root)
            assert predicted_exact == actual, (n, root)
            exact += int(actual)
        open_cases.append({'length': n, 'tested': total, 'seeds': exact})
    return {'labelled_graphs': graph_count, 'graph_seed_pairs': seed_count, 'paths': open_cases}


def run(max_length):
    tests = [exhaustive(n) for n in range(5, max_length + 1)]
    samples = []
    for n in (10, 12, 15, 16, 18, 20, 24, 30):
        for motif in ('0', '10', '100', '10100'):
            if n % len(motif) == 0:
                root = int(motif * (n // len(motif)), 2)
                third = leakage(root, n, 3)
                if motif == '10':
                    m = n//2
                    assert third == Fraction(2*(m-3), (m-1)*(3*(m-1)*(m-2)+2))
                elif motif == '100':
                    m = n//3
                    assert third == Fraction(m-1, m*(3*m*m-1))
                elif motif == '10100':
                    m = 2*n//5
                    assert third == Fraction(2*(2*m-3), (2*m-1)*(6*m*m-9*m+5))
                else:
                    assert third == Fraction(6, (n-3)*(n-4))
                samples.append({'length': n, 'motif': motif,
                                'layer_2': str(leakage(root, n, 2)),
                                'layer_3': str(third)})
    return {'exhaustive': tests, 'total_seeds_tested': sum(t['tested'] for t in tests),
            'squared_leakage': samples, 'independent_graph_checks': check_graph_families()}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-length', type=int, default=18)
    args = parser.parse_args()
    print(json.dumps(run(args.max_length), indent=2, sort_keys=True))
