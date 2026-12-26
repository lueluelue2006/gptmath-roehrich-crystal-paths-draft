"""Finite exact checks of Lemma 3.2 and Theorem 3.3, independent of global-basis expansions.

Run with Python >= 3.10. No third-party packages are needed.
Paths are tuples (length of interval, root coordinates of highest weight minus slope).
Lowering words are stored in chronological order. The empty tuple denotes the
highest word, and None denotes an undefined lowering operation.

This is a sanity check, not an ingredient of either proof. All pairs of a given
total depth up to the stated cutoff are tested; the word for w used in each pair
is obtained from the initial direction of the right-hand LS path.
"""
from collections import Counter
from fractions import Fraction
from functools import cache


def shift(d, i, amount):
    return d[:i] + (d[i] + amount,) + d[i+1:]


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def verify(name, cartan, mu, nu, cutoff):
    rank = len(cartan)
    indices = range(rank)
    zero = (0,) * rank
    highest = ((Fraction(1), zero),)
    big = (cutoff + 1,) * rank
    lam = add(mu, nu)

    @cache
    def pairing(weight, i, d):
        return weight[i] - sum(a * b for a, b in zip(cartan[i], d))

    @cache
    def profile(weight, path, i):
        v = bottom = index = 0
        for k, (t, d) in enumerate(path):
            v += t * pairing(weight, i, d)
            if v <= bottom:
                bottom = v
                index = k + 1
        assert int(v) == v and int(bottom) == bottom
        return -int(bottom), int(v - bottom), index

    @cache
    def lower(weight, path, i):
        # Reflect the first unit after the last occurrence of the global minimum.
        _, phi, index = profile(weight, path, i)
        if phi == 0:
            return None
        out = list(path[:index])
        needed = Fraction(1)
        for t, d in path[index:]:
            if needed:
                slope = pairing(weight, i, d)
                assert slope > 0
                dt = min(t, needed / slope)
                needed -= dt * slope
                out.append((dt, shift(d, i, slope)))
                t -= dt
            if t:
                out.append((t, d))
        assert not needed
        result = []
        for t, d in out:
            if result and result[-1][1] == d:
                t += result.pop()[0]
            result.append((t, d))
        return tuple(result)

    @cache
    def degree(word):
        return tuple(word.count(i) for i in indices)

    @cache
    def large_path(word):
        if not word:
            return highest
        p = lower(big, large_path(word[:-1]), word[-1])
        assert p is not None
        return p

    @cache
    def psi(word, j):
        # Evaluate the strict one-step Kashiwara embedding. This uses only
        # ordinary LS operators at a sufficiently large highest weight.
        if not word:
            return (), 0
        d, a = psi(word[:-1], j)
        i = word[-1]
        if i == j:
            phi_inf = profile(big, large_path(d), i)[0] + pairing(zero, i, degree(d))
            if phi_inf <= a:
                return d, a + 1
        return d + (i,), a

    @cache
    def strip(word, js):
        params = []
        for j in js:
            word, a = psi(word, j)
            params.append(a)
        return tuple(params), word

    @cache
    def right_key(slope_difference):
        # Reduce a weight in W nu back to nu by successive left descents.
        d = slope_difference
        seq = []
        while d != zero:
            j = next(i for i in indices if pairing(nu, i, d) < 0)
            seq.append(j)
            d = shift(d, j, pairing(nu, j, d))
            assert min(d) >= 0
        return tuple(reversed(seq))

    @cache
    def extremal(js):
        d, exponents = zero, []
        for j in js:
            m = pairing(mu, j, d)
            assert m >= 0
            d = shift(d, j, m)
            exponents.append(m)
        return tuple(exponents), d

    def crystal(weight):
        words = {highest: ()}
        layers = [[highest]]
        for _ in range(cutoff):
            new = []
            for p in layers[-1]:
                for i in indices:
                    q = lower(weight, p, i)
                    if q is not None and q not in words:
                        words[q] = words[p] + (i,)
                        new.append(q)
            layers.append(new)
        return words, layers

    # This construction of the Cartan component uses the ordinary tensor rule.
    left, levels_l = crystal(mu)
    right, levels_r = crystal(nu)
    source, _ = crystal(lam)
    by_path, by_pair, parent = {}, {}, {}
    for p, word in source.items():
        if word:
            l, r = by_path[parent[word[:-1]]]
            i = word[-1]
            if profile(mu, l, i)[1] > profile(nu, r, i)[0]:
                l = lower(mu, l, i)
            else:
                r = lower(nu, r, i)
            assert l is not None and r is not None
        else:
            l = r = highest
        assert (l, r) not in by_pair
        parent[word] = p
        by_path[p], by_pair[l, r] = (l, r), word

    counts = Counter()
    for hl in range(cutoff + 1):
        for hr in range(cutoff + 1 - hl):
            for l in levels_l[hl]:
                for r in levels_r[hr]:
                    counts['pairs'] += 1
                    js = right_key(r[0][1])
                    m, d = extremal(js)
                    al, dl = strip(left[l], js)
                    ar, dr = strip(right[r], js)
                    assert dr == ()
                    # Q_w^mu(l) = (mu - w mu) + deg(D_w l) - deg(l).
                    q = tuple(u + v - z for u, v, z in zip(d, degree(dl), degree(left[l])))
                    assert min(q) >= 0
                    assert (q == zero) == (al == m) == ((l, r) in by_pair)
                    if q != zero:
                        continue
                    counts['Cartan'] += 1
                    ab, db = strip(by_pair[l, r], js)
                    assert ab == add(m, ar)
                    assert large_path(db) == large_path(dl)
                    if hl + hr == cutoff:
                        continue
                    # Check the adjacent lowering case of Lemma 5.1 as well.
                    for i in indices:
                        eps, phi, _ = profile(mu, l, i)
                        if phi == 0:
                            continue
                        assert eps == profile(big, large_path(db), i)[0]
                        l2 = lower(mu, l, i)
                        assert (l2, r) in by_pair
                        ac, dc = strip(by_pair[l2, r], js)
                        assert ac == ab and large_path(dc) == lower(big, large_path(db), i)
                        counts['moves'] += 1
    assert counts['Cartan'] == len(source)
    if name in {'A2', 'A3', 'B3', 'D4', 'F4', 'G2'}:
        assert not levels_l[-1] and not levels_r[-1]
        assert counts['pairs'] == len(left)*len(right)
        assert all(len(word) < cutoff for word in source.values())
    result = counts['pairs'], counts['Cartan'], counts['moves']
    print(f'{name:17s} {cutoff:5d} {result[0]:10d} {result[1]:10d} {result[2]:10d}', flush=True)
    return counts


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled. Run Python without -O.')
    cases = [
        ('A2', ((2,-1),(-1,2)), (2,1), (2,2), 18),
        ('A3', ((2,-1,0),(-1,2,-1),(0,-1,2)), (1,0,1), (1,1,1), 24),
        ('B3', ((2,-1,0),(-1,2,-1),(0,-2,2)), (0,1,0), (1,0,1), 32),
        ('D4', ((2,-1,0,0),(-1,2,-1,-1),(0,-1,2,0),(0,-1,0,2)),
         (1,0,0,0), (0,1,0,1), 36),
        ('F4', ((2,-1,0,0),(-1,2,-1,0),(0,-2,2,-1),(0,0,-1,2)),
         (1,0,0,0), (0,0,0,1), 64),
        ('G2', ((2,-1),(-3,2)), (1,1), (1,0), 32),
        ('affine A1', ((2,-2),(-2,2)), (0,1), (1,0), 17),
        ('affine A2', ((2,-1,-1),(-1,2,-1),(-1,-1,2)), (1,0,0), (0,1,0), 12),
        ('affine A2 twisted', ((2,-1),(-4,2)), (1,0), (0,1), 17),
        ('indefinite (3,3)', ((2,-3),(-3,2)), (1,0), (1,1), 12),
        ('indefinite (1,5)', ((2,-1),(-5,2)), (0,1), (1,0), 17),
    ]
    total = Counter()
    print('Type              Depth      Pairs     Cartan      Moves')
    for case in cases:
        total.update(verify(*case))
    print('PASS', dict(total))
