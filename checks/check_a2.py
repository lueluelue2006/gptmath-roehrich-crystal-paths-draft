"""Independent type A2 checks of the matrix entries in Röhrich 3.8 and 3.14.

Only the Python standard library is needed. Use Python 3.10+ without -O.
Laurent polynomials are sparse dictionaries {power of q: integer}. A tensor
word stores a basis vector of the vector representation (1, 2, 4) or its
second quantum exterior power (3, 5, 6), as bit masks for subsets of {1,2,3}.
The calculations use no right strings, cut theorem, or cached manuscript data.
"""
from collections import Counter, deque
from fractions import Fraction as Q
from functools import cache
from itertools import combinations

ROOTS = ((2, -1), (-1, 2))
ONE = {0: 1}


def add_scaled(p, r, shift, factor=1):
    for power, a in r.items():
        key = power + shift
        p[key] = p.get(key, 0) + factor*a
        if not p[key]:
            del p[key]


@cache
def qbinom(n, k):
    if k < 0 or k > n:
        return {}
    if k == 0:
        return ONE
    out = {}
    add_scaled(out, qbinom(n-1, k), k)
    add_scaled(out, qbinom(n-1, k-1), k-n)
    return out


def pairing(mask, i):
    return ((mask >> i) & 1) - ((mask >> (i+1)) & 1)


def act(vector, i, n, raising=False):
    """Apply F_i^(n) or E_i via the coproduct, in a pure tensor basis.

    F_i acts with K_i on earlier factors. For a fixed n-subset of sites,
    the q-weights of the n! orders sum to [n]! times the initial prefix
    factor times q^(-n(n-1)/2). E_i uses the inverse K_i on later factors.
    """
    assert not raising or n == 1
    result = {}
    for word, poly in vector.items():
        h = [pairing(m, i) for m in word]
        sites = [j for j, a in enumerate(h) if a == (-1 if raising else 1)]
        for chosen in combinations(sites, n):
            power = (-sum(h[chosen[0]+1:]) if raising else
                     sum(sum(h[:j]) for j in chosen) - n*(n-1)//2)
            v = list(word)
            for j in chosen:
                v[j] ^= 3 << i
            add_scaled(result.setdefault(tuple(v), {}), poly, power)
    return result


def canonical(a, b):
    """Use the A2 canonical monomials from Lusztig, §14.5.

    Act on the tensor of a copies of v_1 and b copies of v_12. Test survival
    by the actual resulting vector, including singular highest weights.
    """
    highest = (1,)*a + (3,)*b
    basis = {}
    for i in range(2):
        for r in range(a+b+1):
            for s in range(r+1):
                if i == 1 and r == s:  # the two parametrizations coincide
                    continue
                for k in range(s+1):
                    v = {highest: ONE}
                    for root, n in ((1-i, k), (i, r), (1-i, s-k)):
                        v = act(v, root, n)
                    if not v:
                        continue
                    pivot = max(v)
                    assert pivot not in basis and v[pivot] == ONE
                    assert all(min(p) > 0 for w, p in v.items() if w != pivot)
                    basis[pivot] = v
    assert len(basis) == (a+1)*(b+1)*(a+b+2)//2
    return highest, basis


def expand(vector, basis):
    """Eliminate pure tensors in descending order over Z[q,q^(-1)]."""
    result = {}
    while vector:
        top = max(vector)
        c = dict(vector[top])
        assert c == {-k: a for k, a in c.items()}
        assert all(a > 0 for a in c.values())
        result[top] = c
        for word, p in basis[top].items():
            dst = vector.setdefault(word, {})
            for exponent, scalar in c.items():
                add_scaled(dst, p, exponent, -scalar)
            if not dst:
                del vector[word]
    return result


def crystal_step(word, i):
    """Ordinary tensor crystal rule for minuscule factors."""
    stack = []
    for j, mask in enumerate(word):
        h = pairing(mask, i)
        if h == 1:
            stack.append(j)
        elif h == -1 and stack:
            stack.pop()
    if not stack:
        return None
    j = stack[0]
    return word[:j] + (word[j] ^ (3 << i),) + word[j+1:]


def module(a, b):
    highest, basis = canonical(a, b)
    lowering, raising = {}, {}
    for w, v in basis.items():
        for i in range(2):
            raising[w, i] = expand(act(v, i, 1, True), basis)
            for n in range(1, a+b+1):
                lowering[w, i, n] = expand(act(v, i, n), basis)
    return highest, basis.keys(), lowering, raising


def reflect(v, i):
    return tuple(x - v[i]*y for x, y in zip(v, ROOTS[i]))


@cache
def orbit(shape):
    distance = {shape: 0}
    queue = deque([shape])
    while queue:
        v = queue.popleft()
        for i in range(2):
            u = reflect(v, i)
            if u not in distance:
                queue.append(u)
                distance[u] = distance[v] + 1
    return distance


# Paths are lists of (end time, slope), with one unit of time per factor.
# Never merge across a factor boundary. Slopes are Dynkin coordinates.
def heights(path, i):
    h = [Q(0)]
    start = Q(0)
    for end, v in path:
        h.append(h[-1] + (end-start)*v[i])
        start = end
    return h


def append_segment(out, t, v):
    if out and out[-1][1] == v and out[-1][0].denominator != 1:
        out[-1] = (t, v)
    else:
        out.append((t, v))


def raise_first(path, i):
    """Reflect the last unit before the left end of the first minimum."""
    k = next((j for j, (_, v) in enumerate(path) if v[i] > 0), len(path))
    while k and path[k-1][1][i] == 0:
        k -= 1
    if not k:
        return None
    needed = Q(1)
    j = k
    while needed > 0:
        assert j > 0
        j -= 1
        end, v = path[j]
        assert v[i] < 0
        start = path[j-1][0] if j else Q(0)
        cut = max(start, end + needed/v[i])
        needed += (end-cut)*v[i]
    out = list(path[:j])
    if cut > start:
        append_segment(out, cut, v)
    for t, w in path[j:k]:
        append_segment(out, t, reflect(w, i))
    for t, w in path[k:]:
        append_segment(out, t, w)
    return tuple(out)


def lower(path, i, modified=False):
    h = heights(path, i)
    if modified:
        k = next((j for j, (_, v) in enumerate(path) if v[i] > 0), len(path))
    else:
        low = min(h)
        k = max(j for j, y in enumerate(h) if y == low)
    start = path[k-1][0] if k else Q(0)
    out = []

    for t, v in path[:k]:
        append_segment(out, t, v)
    needed = Q(1)
    for end, v in path[k:]:
        if needed:
            if v[i] <= 0:
                assert modified
                return None
            t = min(end, start + needed/v[i])
            append_segment(out, t, reflect(v, i))
            needed -= (t-start)*v[i]
            start = t
        if start < end:
            append_segment(out, end, v)
        start = end
    return None if needed else tuple(out)


def labels(shapes, highest, words):
    paths = {highest: tuple((Q(j+1), v) for j, v in enumerate(shapes))}
    queue = deque([highest])
    while queue:
        word = queue.popleft()
        for i in range(2):
            w = crystal_step(word, i)
            p = lower(paths[word], i)
            assert (p is None) == (w is None)
            if w is None:
                continue
            if w in paths:
                assert paths[w] == p
            else:
                paths[w] = p
                queue.append(w)
    assert paths.keys() == words and len(set(paths.values())) == len(words)
    return paths


def support(shapes, path, other, i, n, counts):
    """Check all closed intervals of common linearity, with exact endpoints.

    In S3 any two elements of different lengths are Bruhat comparable.
    For the shortest coset representative, a zero pairing is a left ascent.
    At n=0 we check E_i, including the first actual difference.
    """
    u = v = 0
    start = Q(0)
    slack = [Q(0), Q(0)]
    slack[i] = Q(n)
    pending = {i} if n else {0, 1}
    separated = False
    while u < len(path):
        t1, old = path[u]
        t2, new = other[v]
        end = min(t1, t2)
        dx, dy = new[0]-old[0], new[1]-old[1]
        delta = (Q(2*dx+dy, 3), Q(dx+2*dy, 3))
        if old != new:
            lengths = orbit(shapes[int(start)])
            a, b = lengths[old], lengths[new]
            if not separated and not n:
                assert b < a
            separated = True
            for j in tuple(pending):
                if delta[1-j]:
                    assert b < a + int(old[j] >= 0)
                    if not any(slack):
                        assert b < a
                        counts['strict_zero'] += 1
                    counts['departures'] += 1
                    pending.remove(j)
        for j in range(2):
            slack[j] += (end-start)*delta[j]
            assert slack[j] >= 0
        start = end
        u += t1 == end
        v += t2 == end
    assert v == len(other) and separated
    assert slack[i] == (0 if n else 1) and slack[1-i] == 0


def check(shapes, data, counts):
    highest, words, lowering, raising = data
    paths = labels(shapes, highest, words)
    inv = {p: w for w, p in paths.items()}
    bound = sum(map(sum, shapes))
    counts['models'] += 1
    counts['labels'] += len(paths)
    for word, path in paths.items():
        for i in range(2):
            for target in raising[word, i]:
                support(shapes, path, paths[target], i, 0, counts)
                counts['E'] += 1
            h = heights(path, i)
            k = next((j for j, (_, v) in enumerate(path) if v[i] > 0), len(path))
            end = next((j for j in range(k, len(path)) if path[j][1][i] < 0), len(path))
            p, rise = -h[k], int(h[end]-h[k])
            assert p.denominator == 1 and p >= 0
            up = path
            for _ in range(int(p)):
                up = raise_first(up, i)
                assert up in inv
                counts['raising_steps'] += 1
            assert raise_first(up, i) is None
            modified = path
            for n in range(1, bound+1):
                entries = lowering[word, i, n]
                for target in entries:
                    support(shapes, path, paths[target], i, n, counts)
                    counts['F'] += 1
                if n <= rise:
                    modified = lower(modified, i, True)
                    assert modified in inv
                    target = inv[modified]
                    assert entries[target] == qbinom(int(p)+n, n)
                    counts['coefficient'] += 1
                    if any(slope[i] == 0 for _, slope in path[:k]):
                        counts['flat_prefix'] += 1
                    if p != -min(h):
                        counts['non_global'] += 1
                    if n > 1:
                        counts['higher_power'] += 1


def decompositions(a, b):
    if not (a or b):
        yield ()
        return
    for i in range(a+1):
        for j in range(b+1):
            if i or j:
                for rest in decompositions(a-i, b-j):
                    yield ((i, j),) + rest


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions by running Python without -O.")
    counts = Counter()
    for height in range(1, 7):
        for a in range(height+1):
            b = height-a
            data = module(a, b)
            for shapes in decompositions(a, b):
                check(shapes, data, counts)
        print(f"Completed a+b = {height}", flush=True)
    for key in sorted(counts):
        print(f"{key:>16}  {counts[key]:,}")
    print('PASS')
