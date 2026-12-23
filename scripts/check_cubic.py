"""Finite check of the normal cubic boundary diagrams. Python 3, no dependencies."""
from functools import lru_cache
from itertools import product


def canonical(items):
    """Forget the choice of vertex and orientation of the cycle."""
    return min(t[i:] + t[:i] for t in (items, items[::-1]) for i in range(len(t)))


def cycles(initial, n):
    diagrams = {canonical(initial)}
    for _ in range(n - 2):
        following = set()
        for k in diagrams:
            for i in range(len(k)):
                p, q, *tail = k[i:] + k[:i]
                following.add(canonical((p + 1, 1, q + 1, *tail)))
        diagrams = following
    return diagrams


def exponents(b, budget=6, least=1):
    yield ()
    for e in range(least, b):
        weight = e * (b - e)
        if weight <= budget:
            for other in exponents(b, budget - weight, e):
                yield (e,) + other


@lru_cache(None)
def at_vertex(b, mu):
    return tuple((sum(e * (b - e) for e in seq), seq)
                 for seq in exponents(b) if sum(seq) == mu)


def classify():
    results = set()
    for family, ranks in (('D', range(5, 11)), ('E', range(6, 9))):
        for rank in ranks:
            initial = (0, rank - 4) if family == 'D' else (1, rank - 5)
            for n in range(2, max(2, 11 - rank) + 1):
                for k in cycles(initial, n):
                    for b in product(range(3, 15 if n == 2 else 8), repeat=n):
                        mu = tuple(b[i - 1] + b[(i+1) % n] - k[i] * b[i] for i in range(n))
                        if min(mu) < 0 or sum(mu) > 6:
                            continue
                        if n >= 3 and any(a == 1 and m == 0 for a, m in zip(k, mu)):
                            continue
                        options = [at_vertex(bi, m) for bi, m in zip(b, mu)]
                        for choice in product(*options):
                            if sum(weight for weight, _ in choice) == 6:
                                diagram = canonical(tuple((a, bi, seq)
                                                          for a, bi, (_, seq) in zip(k, b, choice)))
                                results.add((family + str(rank), diagram))
    return results


if __name__ == '__main__':
    answers = classify()
    for name, vertices in sorted(answers):
        print(name, vertices)
    print(len(answers), 'diagrams, modulo the dihedral action')
