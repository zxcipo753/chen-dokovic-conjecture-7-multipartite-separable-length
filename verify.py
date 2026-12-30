"""Exact finite checks for The critical length of multipartite complex separable states.

Run with Python 3.9 or later, with assertions enabled. No files or packages
are needed. A fixed seed specifies coordinates, never a probabilistic test.
The proof uses the arithmetic tests, direct ranks and subcritical lifts.
The four filling lifts and the coordinate checks are independent controls.
"""

from itertools import combinations_with_replacement, product
from math import isqrt, prod
from random import Random


# Physical dimensions: (critical number of terms, ambient vector dimension).
DIRECT = {
    (3, 4): (14, 144),
    (3, 6): (22, 324),
    (3, 7): (26, 441),
    (3, 8): (31, 576),
    (3, 9): (35, 729),
    (3, 10): (40, 900),
    (4, 5): (27, 400),
    (4, 6): (34, 576),
    (2, 2, 2): (10, 64),
    (2, 2, 5): (31, 400),
    (2, 2, 6): (39, 576),
    (2, 2, 7): (47, 784),
    (2, 2, 2, 2): (29, 256),
    (2, 2, 2, 3): (53, 576),
}

# Independence at the floor. The other exceptional cases use the induced map.
LOW_DIRECT = ({(3, L) for L in range(4, 11)} |
              {(4, 5), (4, 6), (2, 3, 3), (2, 3, 4), (2, 2, 2), (2, 2, 4)})
LOW_LIFTS = {
    (4, 14): (21, 22), (5, 7): (15, 22), (5, 13): (33, 34),
    (7, 7): (25, 26), (7, 8): (32, 36), (7, 10): (40, 42),
    (8, 8): (35, 42),
    **{(2, 2, L): (4*L-18, 2*L+15) for L in range(8, 17)},
}

# Additional controls at the ceiling: (source nullity, sink deficit).
LIFTS = {
    (5, 5): (16, 12),
    (5, 7): (24, 10),
    (5, 9): (16, 16),
    (2, 2, 17): (50, 49),
}


def ceildiv(a, b):
    assert b > 0
    return -(-a // b)


def rank(columns, p=1009):
    """Modular column rank. Each pivot stores its normalized trailing entries."""
    basis = {}
    n = None
    for col in columns:
        if n is None:
            n = len(col)
        assert len(col) == n
        v = [x % p for x in col]
        for i in range(n):
            a = v[i]
            if not a:
                continue
            if i not in basis:
                inv = pow(a, -1, p)
                basis[i] = [x*inv % p for x in v[i+1:]]
                break
            v[i+1:] = [(x-a*y) % p for x, y in zip(v[i+1:], basis[i])]
    return len(basis)


def tensor(factors):
    v = [1]
    for f in factors:
        v = [a*b for a in v for b in f]
    return v


def unit(n, i):
    return [int(j == i) for j in range(n)]


def tangents(points):
    for xs in points:
        yield tensor(xs)
        for j, x in enumerate(xs):
            assert x[0] == 1
            for i in range(1, len(x)):
                yield tensor(xs[:j] + [unit(len(x), i)] + xs[j+1:])


def parameters(dims):
    D = prod(dims)
    n = D*D
    s = 1 + 2*sum(d-1 for d in dims)
    return n, s, ceildiv(n, s)


def witness(dims, seed=41):
    n, s, r = parameters(dims)
    rng = Random(seed)
    points = [[[1] + [rng.randrange(1009) for _ in range(d-1)]
               for d in dims + dims] for _ in range(r)]
    cols = list(tangents(points))
    assert len(cols) == r*s and len(cols[0]) == n
    got = rank(cols)
    assert (r, n) == DIRECT[dims] and got == n, (dims, got, n)
    return got


def local(v, w=None):
    # Coordinates of w v* + v w*, or v v* itself when w is omitted.
    def entry(i, j):
        a, b = v[i]
        c, d = v[j]
        if w is None:
            return a*c+b*d, b*c-a*d
        e, f = w[i]
        g, h = w[j]
        return e*c+f*d+a*g+b*h, f*c-e*d+b*g-a*h
    out = [entry(i, i)[0] for i in range(len(v))]
    for i in range(len(v)):
        for j in range(i):
            out.extend(entry(i, j))
    return out


def physical(dims, r):
    rng = Random(132)
    cols = []
    for _ in range(r):
        vs = [[(1, 0)] + [(rng.randint(-8, 8), rng.randint(-8, 8))
                           for _ in range(d-1)] for d in dims]
        base = [local(v) for v in vs]
        cols.append(tensor(base))
        for j, v in enumerate(vs):
            for i in range(1, len(v)):
                for z in ((1, 0), (0, 1)):
                    w = [(0, 0)]*len(v)
                    w[i] = z
                    u = local(v, w)
                    a, b = (local([(x[0]+sign*y[0], x[1]+sign*y[1])
                                   for x, y in zip(v, w)]) for sign in (1, -1))
                    assert [2*t for t in u] == [x-y for x, y in zip(a, b)]
                    cols.append(tensor(base[:j]+[u]+base[j+1:]))
    return cols


def split(t):
    rng = Random(113)
    cols = []
    for i in range(16):
        u = [1, 0, 0] if i < 5 else [t*int(i == 5), 1, rng.randint(1, 29)]
        xs = [[1] + [rng.randint(-20, 20) for _ in range(d-1)]
              for d in (2, 2, 2, 2, 3)]
        cols.extend(tensor([unit(3, j)]+xs) for j in range(3))
        for j, x in enumerate(xs):
            for a in range(1, len(x)):
                cols.append(tensor([u]+xs[:j]+[unit(len(x), a)]+xs[j+1:]))
    return cols


def determinant(rows):
    """Laplace expansion for small integer controls."""
    if not rows:
        return 1
    return sum(pow(-1, j) * x * determinant([v[:j]+v[j+1:] for v in rows[1:]])
               for j, x in enumerate(rows[0]))


def adjugate_gradient(rows):
    # Cofactors by explicit signed triples.
    def det(m):
        return sum(m[0][i]*(m[1][(i+1)%3]*m[2][(i+2)%3]
                            - m[1][(i+2)%3]*m[2][(i+1)%3]) for i in range(3))
    return [[pow(-1, i+j)*det([row[:j]+row[j+1:]
                              for row in rows[:i]+rows[i+1:]])
             for j in range(4)] for i in range(4)]


def controls():
    assert parameters((2, 2, 3)) == (144, 9, 16)
    caps = [min(48, 16+6*p)+min(96, 32+6*(16-p)) for p in range(17)]
    assert max(caps) == caps[5] == 142
    a, b = split(0), split(1)
    v = [[y-x for x, y in zip(u, w)] for u, w in zip(a, b)]
    assert len(a) == len(b) == 144
    assert sum(map(any, v)) == 6
    assert split(2) == [[x+2*y for x, y in zip(u, w)] for u, w in zip(a, v)]
    lift = [u+w for u, w in zip(a, v)] + [[0]*144+u for u in a]
    assert (rank(a), rank(b), rank(lift), rank(split(2))) == (142, 144, 286, 144)
    assert {p for p in range(17) if 16+6*p >= 48} == set(range(6, 17))
    assert {p for p in range(17) if 32+6*(16-p) >= 96} == set(range(6))
    c = physical((2, 2, 3), 16)
    assert (rank(c[:-9]), rank(c)) == (135, 144)
    assert [rank(physical(d, r)) for d, r in
            [((2, 2), 3), ((2, 2), 4), ((3, 3), 9)]] == [14, 16, 81]
    # Generic three-term upper bound from two flattening determinants.
    idx = list(product(range(2), repeat=4))
    pts = [(1, 0), (0, 1), (1, 1)]
    vals = [sum(prod(v[i] for i in w) for v in pts) for w in idx]
    assert vals == [1 + int(len(set(word)) == 1) for word in idx]
    grads = []
    for a1, b1, c1, d1 in [(0, 1, 2, 3), (0, 2, 1, 3)]:
        places = [(2*w[a1]+w[b1], 2*w[c1]+w[d1]) for w in idx]
        mat = [[0]*4 for _ in range(4)]
        for (i, j), val in zip(places, vals):
            mat[i][j] = val
        cof = adjugate_gradient(mat)
        assert determinant(mat) == 0
        grad = [cof[i][j] for i, j in places]
        # An independent evaluation by multilinearity in each matrix entry.
        for (i, j), entry in zip(places, grad):
            mat[i][j] += 1
            assert determinant(mat) == entry
            mat[i][j] -= 1
        alt = [(w[a1]-w[b1])*(w[c1]-w[d1]) for w in idx]
        assert grad == alt or grad == [-x for x in alt]
        grads.append(grad)
    assert rank(grads) == 2
    for v in pts:
        for i, j in product(range(4), range(2)):
            col = tensor([v]*i + [unit(2, j)] + [v]*(3-i))
            assert all(sum(x*y for x, y in zip(col, f)) == 0 for f in grads)
    # Recover the two chart coordinates, clearing the factors of two.
    for x, y in product(range(-4, 5), repeat=2):
        u, w = (x, y), (x, -y)
        assert (u[0]+w[0], u[1]+w[1]) == (2*x, 0)
        assert (u[1]-w[1], w[0]-u[0]) == (2*y, 0)
        assert (u[0]*w[0]-u[1]*w[1], u[0]*w[1]+u[1]*w[0]) == (x*x+y*y, 0)
    assert rank(physical((2, 2), 1)*4) == 5
    # A small modular rank gives no upper bound over the rationals.
    assert rank([[1, 0], [0, 1009]]) == 1
    assert determinant([[1, 0], [0, 1009]]) == 1009
    # The lift criterion is sufficient only. Here det(J+tV)=-t^2.
    assert rank([[1, 0], [0, 0]]) == 1
    assert rank([[1, 0, 0, 1], [0, 0, 1, 0], [0, 0, 1, 0], [0]*4]) == 2
    assert rank([[1, 1], [1, 0]]) == 2
    for t in (-2, -1, 0, 1, 2):
        assert determinant([[1, t], [t, 0]]) == -t*t
    for ds in ((3, 3), (2, 2, 3), (3, 39), (5, 9)):
        n, s, r = parameters(ds)
        assert r*s == n and r >= prod(ds)
        for sides in product((0, 1), repeat=2*len(ds)):
            size = prod(d for d, keep in zip(ds+ds, sides) if keep)
            assert min(size, n//size) <= prod(ds)


def three_legs():
    # Pair blocks in the x-leg, with a possible triple block.
    exceptions = set()
    for x in range(3, 24):
        for L in range(x, 8192):
            p = ceildiv(x*L*L, 2*L+2*x-3)
            a = (L*L-p)//(L-1)
            pairs = x//2
            assert 2 <= a <= L and p >= 2*pairs and p-1 <= (L-1)*(L-1)
            if p <= pairs*a + x % 2:
                continue
            assert x % 2
            b = p-(pairs-1)*a
            c = ceildiv(p-b, L//2)
            if not (L-c >= 3 and 2 <= b and 2*b <= 3*(L-c-1)):
                exceptions.add((x, L))
    assert exceptions == {(3, L) for L in (4, 6, 8, 10)} | {(5, 12)}
    # In 5 x 12 x 12 split the middle leg into six pairs with four points each.
    assert ceildiv(5*12*12, 2*12+2*5-3) == 24
    assert 4*(5+12)+2*20 <= 2*5*12
    for L in (4, 6, 8, 10):
        assert ceildiv(3*L*L, 2*L+5) <= 3*(L-1)//2
    for x in range(3, 24):
        assert x*pow(2*x-3, 2) < 4*(2*8192+2*x-3)
    assert 3*9 < 2*8192+3
    # The bound for A-2p/x has its minimum at x=L=24 in this range.
    assert (24-1)*24*23-16*24 >= 5*4*24*23
    # Check the starting thresholds of the peeling inequalities.
    for x in (3, 4):
        for L in range(x, 9):
            for count in range(6):
                for tail in combinations_with_replacement(range(2, x+1), count):
                    R = prod(tail)
                    A = 2*L+2*x-3+sum(u-1 for u in tail)
                    M = x*R*L*L
                    if count == 5:
                        assert A*(A+x-1) <= M*(x-1)
                    for d in range(2, x+1):
                        a = A-x+d
                        assert a*ceildiv(M, a+x-1) <= M
        A = 2*9+2*x-3
        assert A*(A+x-1) <= x*9*9*(x-1)


def one_leg_check(x, L, B=1, w=0, *, lower=False):
    M = x*B*L*L
    h = 2*L+x+w-3
    s = h+x
    if lower and x*M % s == 0:
        return True   # Filling is independence.
    r = x*M//s if lower else ceildiv(x*M, s)
    q, b = divmod(M-r, h)
    c = r-x*q
    assert q >= 1 and r <= M and (lower or c >= 0)
    assert q + int(b > 0) <= ceildiv(M, s)
    if lower and c <= 0:
        assert ceildiv(r, x) <= q
        return True
    if not lower and (not b or c >= x):
        return True
    d, e, t = x-c, h-b, r-2*q-1
    assert 0 < c < x and 0 < b < h
    assert c*e-d*b == r*s-x*M
    assert (c*e < d*b) == lower
    if t < e:
        return False
    if B == 1:
        if r <= (x+1)*L-2:
            return False
        if r <= L*L+x-2 and q-x+1 < L:
            return False
    else:
        for C in range(2, isqrt(M)+1):
            if M % C or r > C+M//C-2:
                continue
            H = h+2-C
            assert H > 0
            if 2*C*H*(q-C+2) <= 2*M+C*H*h:
                return False
    if lower:
        # A relation with v parameters would need too small a rank on F.
        for v in range(1, e+1):
            limit = (c*v-1)//d
            assert 0 <= limit < b
            if q >= e and v > limit:
                continue
            if q > e-1+limit and t > e-1+2*limit:
                continue
            return False
        return True
    # Check the two exclusions for every possible dimension u.
    for u in range(1, b+1):
        limit = (d*u-1)//c
        assert 0 <= limit < e
        if limit < q and u > b-e+limit:
            continue
        # Strict inequality leaves at least two independent multipliers.
        if q > limit+b-u and t > 2*b+limit-2*u:
            continue
        return False
    return True


def single_ranges():
    failed = set()
    for x in range(3, 11):
        for L in range(x, 50):
            if not one_leg_check(x, L):
                failed.add((x, L))
    assert failed == {(3, 4), (3, 6), (3, 7), (3, 8), (3, 9),
                      (4, 5), (4, 6), (6, 7)}
    # Split the other factor at (6,7). Seven groups of eleven fill.
    assert parameters((6, 7)) == (7*252, 23, 77)
    assert 77+11*16 >= 252 and 7*11 == 77
    # Independence on (7,6,6) by three pairs and an empty line.
    counts = (4, 4, 3)
    assert sum(counts) == 11 and 11 <= 6*6
    for j in counts:
        assert 2 <= j <= 6 and j*12+2*(11-j) <= 2*6*6
    failed.remove((6, 7))
    for x in range(3, 8):
        for L in range(x, 20):
            for B, w in [(4, 2), (9, 4)]:
                assert one_leg_check(x, L, B, w)
    # Lower bounds for z/h at the tail endpoints.
    for x, L in [(5, 50), (10, 50), (11, 11)]:
        assert x*L*L >= (2*L+x-3)*(2*L+2*x-3)
    for x, L, B, w in [(3, 3, 16, 6), (8, 8, 4, 2),
                         (3, 20, 4, 2), (7, 20, 4, 2)]:
        h = 2*L+x+w-3
        assert 4*x*B*L*L >= 9*h*(h+x)
    # Check the rounded formulas at the starting values of both parities.
    for L in (50, 51):
        for x in (3, 4):
            n, s, r = parameters((x, L))
            h = s-x
            q, b = divmod(n//x-r, h)
            c = r-x*q
            if x == 3 and L % 2 == 0:
                assert (r, q, c) == (9*L//2-6, 3*L//2-3, 3)
                continue
            if x == 3:
                assert (r, q, b) == ((9*L-13)//2, (3*L-5)//2, (L+13)//2)
            else:
                assert (r, q, b) == (8*L-19, 2*L-5, 24)
            assert c == 1 and min(q, h-b) >= (x-1)*b
            assert r-2*q-1 >= h-b and one_leg_check(x, L)
    # At (5,5) the eight functionals sum to zero on an eight-space.
    assert parameters((5, 5)) == (625, 17, 37)
    assert divmod(125-37, 12) == (7, 4)
    assert 8*13 + 29 - 125 == 8
    # The weaker triple estimates also require (3,10) on the direct list.
    reduced = {(3, L) for L in (4, 6, 8, 10)}
    return failed | reduced


def binary_ranges():
    # Bounds for peeling at i = 2,3,4, and the initial value at i = 5.
    for i in (2, 3, 4, 5):
        j = max(i, 4)
        L = 5 if i < 5 else 2
        U = pow(2, j-i+1)
        assert ((j-i+2)*pow(2, i-1)*L*L*U >=
                (2*L+i-1)*(2*L+j+1)*(U+1))
    for i in (2, 3, 4):
        for L, j in [(2, 6), (3, 4), (4, 4)]:
            s = 2*L+j+1
            cap = ceildiv(pow(2, j)*L*L+2*s, s*pow(2, j-i+1))
            assert (2*L+i-1)*cap <= pow(2, i-1)*L*L
    for L, j in [(5, 4), (2, 6)]:
        h = 2*L+j-2
        assert pow(2, j)*L*L >= 2*h*(h+3)
    assert parameters((2, 2, 2, 4)) == (1024, 13, 79)
    assert divmod(79, 4) == (19, 3) and 19 == 2*(13-3)-1
    # Two binary parties and one L, bounded range.
    small = set()
    for L in range(3, 17):
        _, s, r = parameters((2, 2, L))
        h = 2*L
        M = 4*L*L
        assert s == h+3
        if r % 2:
            small.add((2, 2, L))
            continue
        p = r//2
        y = ceildiv(p, 2)
        assert p+y*h <= M
        assert y+ceildiv(y, 2)*(h-1) <= M//2 and ceildiv(y, 2) <= L
    assert small == {(2, 2, L) for L in (5, 6, 7)}
    # L = 2 has even r but the intermediate pure split is too small.
    assert parameters((2, 2, 2)) == (64, 7, 10)
    assert 5+4*ceildiv(5, 2) > 16
    # At the first value of the last infinite range both tuple bounds hold.
    assert 0 < 36 < 2*17+3
    h = 2*17
    assert h+15 <= 2*(h-9) and h+8+3 <= 2*(h-9)
    assert 6*17-9 > 5*17-2
    for A in (17, 2*17, 4*17):
        assert A+4*17*17//A-2 <= 5*17-2
    return small | {(2, 2, 2), (2, 2, 2, 2), (2, 2, 2, 3)}


def lower_ranges():
    failed = {(x, L) for x in range(3, 11) for L in range(x, 50)
              if not one_leg_check(x, L, lower=True)}
    even = {(3, L) for L in range(36, 50, 2)}
    failed |= {(3, L) for L in (4, 6, 8, 10)}
    assert failed == even | {(3, L) for L in range(4, 11)} | {
        (4, 5), (4, 6), (4, 14), (5, 7), (5, 13), (7, 7),
        (7, 8), (7, 10), (8, 8)}
    failed -= even
    for x in range(3, 8):
        for L in range(x, 20):
            for y in (2, 3):
                if not one_leg_check(x, L, y*y, 2*y-2, lower=True):
                    failed.add((y, x, L))
    # First even L requiring the sharper contact estimate.
    for L in range(36, 52, 2):
        n, s, _ = parameters((3, L))
        r = n//s
        q, b = divmod(n//3-r, 2*L)
        e = 2*L-b
        assert (r, q, b) == (9*L//2-7, 3*L//2-3, 3*L//2+7)
        assert r > 4*L-2 and q >= L+2 and r-2*q-1 == q+1
        assert q > 3*e-2 and 2*(q+1) > 2*(3*e-2)+5
    # Remaining small first dimensions admit equal allocations.
    for x, L in ((3, 51), (4, 50), (4, 51)):
        n, s, _ = parameters((x, L))
        r = n//s
        q = (n//x-r)//(s-x)
        assert r == x*q and q == ((3*L-5)//2 if x == 3 else 2*L-5)
    # At j=4, L=2,3 the floor order admits an even split.
    for L in (2, 3):
        M, h = 16*L**2, 2*L+2
        r = 4*M//(h+3)
        assert r % 2 == 0
        p = r//2
        count = ceildiv(p, 2)
        assert p+h*count <= M
        for i in (4, 3, 2):
            count = ceildiv(count, 2)
            assert (2*L+i-1)*count <= 2**(i-1)*L**2
        assert count <= L
    for L in range(2, 17):
        M, h = 4*L**2, 2*L
        r = 4*M//(h+3)
        if r*(h+3) == 4*M:
            continue
        p, y = r//2, ceildiv(r, 4)
        if (r % 2 == 0 and p+h*y <= M and
                y+(h-1)*ceildiv(y, 2) <= M//2 and ceildiv(y, 2) <= L):
            continue
        failed.add((2, 2, L))
    assert not LOW_DIRECT.intersection(LOW_LIFTS)
    assert failed == LOW_DIRECT | set(LOW_LIFTS)


def fold_slots(x, mask):
    """Two folds using 128 = 1 modulo 127, in separate 16-bit slots."""
    y = (x & mask) + ((x >> 7) & mask)
    return (y & mask) + ((y >> 7) & mask)


def null_relations(columns):
    """Independent elimination over F_127, carrying all column operations.

    Use 16-bit slots, least significant first. A residue is in [0,127]
    with 127 also representing 0. In v + a*w, 0<=a<=126, the largest
    possible slot is 127 squared, below 16384. Two Mersenne folds suffice, since
    the first is <= 252 and the second <= 127. No inter-slot carries.
    """
    n = len(columns[0])
    k = len(columns)
    mask = 127*((1 << (16*(n+k))) - 1)//65535
    pivots, relations = {}, []
    buf = bytearray(2*n)
    for no, col in enumerate(columns):
        assert len(col) == n and 0 <= min(col) and max(col) < 127
        buf[::2] = bytes(col)
        v = int.from_bytes(buf, 'little') + (1 << (16*(n+no)))
        for i in range(n):
            a = (v & 127) % 127
            if a:
                if i not in pivots:
                    pivots[i] = (v, pow(a, -1, 127))
                    break
                w, inv = pivots[i]
                v += (-a*inv % 127)*w
                v = fold_slots(v, mask)
            v >>= 16
        else:
            u = [x % 127 for x in v.to_bytes(2*k, 'little')[::2]]
            assert u[no] == 1 and not any(u[no+1:])
            # Replay every relation on the original, unpacked columns.
            nz = [(a, c) for a, c in zip(u, columns) if a]
            assert all(sum(a*c[i] for a, c in nz) % 127 == 0 for i in range(n))
            relations.append(u)
    return relations


def chart_columns(shape, count, rng):
    # Point and coordinate partials, independently generated by indexing rows.
    # Use nonzero coordinates so each partial is a masked rescaling.
    words = list(product(*(range(d) for d in shape)))
    jets = []
    for _ in range(count):
        x = [[1]+[rng.randrange(1, 127) for _ in range(d-1)] for d in shape]
        base = [prod(v[i] for v, i in zip(x, w)) % 127 for w in words]
        block = [base]
        for j, v in enumerate(x):
            for i in range(1, len(v)):
                inv = pow(v[i], -1, 127)
                block.append([a*inv % 127 if w[j] == i else 0
                              for a, w in zip(base, words)])
        jets.append(block)
    return jets


def bridge(dims, seed=202, *, lower=False):
    """Compute the induced map in (1) on a single-leg or two-binary split."""
    rng = Random(seed)
    n, s, r = parameters(dims)
    if lower:
        r = n//s
        assert r*s < n
    x, L = dims[-2:]
    if x >= 3:
        shape = (x, L, L)
        h = s-x
        q, b = divmod(n//x-r, h)
        c = r-x*q
        counts = [q+1]*c+[q]*(x-c)
        outside = [set(range(x))-{i} for i in range(x)]
    else:
        shape = (2, 2, L, L)
        h = s-3
        q, w = divmod(r, 4)
        assert w == 1
        c, counts = 2, [q+1, q+1, q-1, q]
        outside = [{2, 3}, {2, 3}, {0, 1}, {0, 1}]
    assert sum(counts) == r and min(counts) >= 1
    assert sorted(shape) == sorted(list(dims)*2)[(1 if x >= 3 else 2):]
    assert 0 < c < len(counts)
    assert all(len(adj) == s-h-1 for adj in outside)
    assert prod(shape)*len(counts) == n and sum(d-1 for d in shape) == h
    groups = [chart_columns(shape, a, rng) for a in counts]
    kernels, duals = [], []
    for i, points in enumerate(groups):
        cols = [col for block in points for col in block]
        cols.extend(y[0] for j in sorted(outside[i]) for y in groups[j])
        assert all(len(block) == h+1 for block in points)
        excess = len(cols)-prod(shape)
        if i < c:
            K = null_relations(cols)
            assert len(K) == excess > 0  # Full row rank of this source.
            kernels.append(K)
        else:
            F = null_relations(list(zip(*cols)))
            assert len(F) == -excess > 0  # Full column rank of this sink.
            duals.append(F)
    velocities = []
    for i, K in enumerate(kernels):
        cols = [[] for _ in K]
        for F in duals:
            speeds = [rng.randrange(127) for _ in groups[i]]
            for f in F:
                per_point = []
                for j, block in enumerate(groups[i]):
                    gradients = [sum(a*b for a, b in zip(f, col)) % 127
                                 for col in block[1:]]
                    start = j*(h+1)+1
                    per_point.append([sum(a*b for a, b in zip(gradients, k[start:start+h]))
                                      % 127 for k in K])
                if x >= 3:
                    assert all(sum(y) % 127 == 0 for y in zip(*per_point))
                for col, y in zip(cols, zip(*per_point)):
                    col.append(sum(a*b for a, b in zip(speeds, y)) % 127)
        velocities.extend(cols)
    got = rank(velocities, 127)
    sizes = len(velocities), sum(map(len, duals))
    assert sizes[0]-sizes[1] == r*s-n
    expected = LOW_LIFTS if lower else LIFTS
    assert sizes == expected[dims] and got == min(sizes), (dims, sizes, got)
    print("Lower lift" if lower else "Lift", dims, "source", sizes[0], "target", sizes[1], "rank", got, flush=True)


def arithmetic_controls():
    for prime in (127, 1009):
        assert all(prime % i for i in range(2, isqrt(prime)+1))
    # Check even the slightly wider bound obtained by allowing a multiplier 127.
    for x in range(127*128+1):
        y = fold_slots(x, 127)
        assert 0 <= y <= 127 and y % 127 == x % 127
    rng = Random(712)
    for n in (1, 2, 7, 17, 30, 61):
        cols = [[rng.randrange(127) for _ in range(n)] for _ in range(2*n)]
        # Tall, square, wide, and deliberately dependent systems.
        for test in (cols[:max(1, n//2)], cols[:n], cols, cols[:n]+cols[:n]):
            assert rank(test, 127) == len(test)-len(null_relations(test))


def row_witness(dims):
    n, s, r = parameters(dims)
    shape = tuple(d for d in dims for _ in range(2))
    jets = chart_columns(shape, r, Random(709))
    rows = list(zip(*(v for block in jets for v in block)))
    assert len(rows) == n and len(rows[0]) == r*s
    got = n-len(null_relations(rows))
    assert got == n, (dims, got, n)
    return got


def lower_witness(dims):
    n, s, _ = parameters(dims)
    count = n//s
    assert count*s < n
    shape = tuple(d for d in dims for _ in range(2))
    blocks = chart_columns(shape, count, Random(709))
    columns = [v for block in blocks for v in block]
    assert len(columns) == count*s and len(columns[0]) == n
    assert not null_relations(columns), dims
    print("Lower direct", dims, "terms", count, "rank mod 127", count*s, flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run without optimization so that all assertions are active.")
    arithmetic_controls()
    controls()
    print("Prime, elimination, perturbation and physical coordinate checks passed.", flush=True)
    three_legs()
    assert single_ranges() | binary_ranges() == set(DIRECT)
    lower_ranges()
    assert len(LOW_DIRECT) == 13 and len(LOW_LIFTS) == 16
    assert len(DIRECT) == 14 and len(LIFTS) == 4
    print("Finite ranges, endpoints and exception lists passed.", flush=True)
    for dims, (count, size) in DIRECT.items():
        a = witness(dims)
        b = row_witness(dims)
        assert a == b == size
        print("Direct", dims, "r", count, "rank mod 1009", a, "rank mod 127", b, flush=True)
    for dims in LIFTS:
        bridge(dims)
    for dims in sorted(LOW_DIRECT):
        lower_witness(dims)
    for dims in LOW_LIFTS:
        bridge(dims, lower=True)
    print("Passed 14 filling ranks, 4 controls, 13 independence ranks and 16 independence lifts.")


if __name__ == "__main__":
    main()
