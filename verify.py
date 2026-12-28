#!/usr/bin/env python3
"""Finite exact-arithmetic checks for the band calculation. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial as fac, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def transpose(m):
    return list(map(list, zip(*m)))


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)] for row in a]


def add(a, b, scale=1):
    return [[x+scale*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def diag(*d):
    return [[Q(int(i == j)*x) for j in range(len(d))] for i, x in enumerate(d)]


def eye(n):
    return diag(*([1]*n))


def solve(a, b):
    """Gauss-Jordan, returning determinant and X for A X = B."""
    n = len(a)
    rows = [list(map(Q, x+y)) for x, y in zip(a, b)]
    det = Q(1)
    for i in range(n):
        k = next((j for j in range(i, n) if rows[j][i]), None)
        if k is None:
            return Q(0), None
        if k != i:
            rows[k], rows[i] = rows[i], rows[k]
            det *= -1
        p = rows[i][i]
        det *= p
        rows[i] = [x/p for x in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return det, [row[n:] for row in rows]


def inv(a):
    d, x = solve(a, eye(len(a)))
    assert d and mul(a, x) == eye(len(a))
    return x


def slots_and_kinetics():
    # Count labelled contractions before symmetrization.
    entries = 0
    for s, r in product(range(31), range(1, 4)):
        l = 4-r
        m, n = s+l, s+r
        labelled = comb(n, r)*comb(m, l)*fac(s)
        c2 = Q(labelled**2, fac(n)*fac(m))
        assert c2 == Q(fac(m)*fac(n), (fac(s)*fac(r)*fac(l))**2)
        assert c2*Q(l*r, m*n) <= (1+n)**2
        if s == 0:
            assert c2 == (Q(1, 4) if r == 2 else Q(1, 6))
        entries += 1
    # Ratios in (8) with nonzero spectator kinetic energy.
    ratios = 0
    for a, b, c, t in product(range(1, 8), range(1, 8), range(1, 8), range(6)):
        d = (a+b+c)*(Q(1, a)+Q(1, b)+Q(1, c))
        p = Q(a+b+c, a+b+c+1+t)
        assert d >= 9
        u, v = 1/p, d/p
        assert (t+v)/(t+u) <= p*v and (t+u)/(t+v) <= p*u
        ratios += 1
    return entries, ratios


def high_boost():
    cases = failed_single = 0
    for r in (1, 2, 3):
        for k in product(range(1, 10), repeat=4):
            if sum(k[:r]) != sum(k[r:]):
                continue
            factors = [Q(2*p, sum(k)) for p in k]
            assert sum(factors[:r]) == sum(factors[r:]) == 1
            if r > 1:
                assert factors[0] != 1
                failed_single += 1
            cases += 1
    for k, c in product(range(1, 17), [Q(-1, 3), Q(2, 7), Q(1)]):
        # Pair contraction in (32), relative to dp/(2 pi).
        assert 2*Q(3, 6)*c*Q(1, 4*k*k) == (c/2)*Q(1, 2*k*k)
        # Removed two-leg graph, then two choices of incoming port.
        assert Q(comb(4, 2), fac(4))*2*Q(1, 4*k) == Q(1, 8*k)
        for R in range(2, 8):
            p = R*k-Q(1, 4*R*k)
            w = R*k+Q(1, 4*R*k)
            assert w*w-p*p == 1 and (w+p)/2 == R*k
            # Use exact mass parametrization in the free pair measure.
            dpdk = R+Q(1, 4*R*k*k)
            assert R*(1-p/w)*dpdk == Q(1, 2*k*k)
    return cases, failed_single


def flow_checks():
    # A graph is specified by the internal edges plus attachments of
    # the two ordered inputs and the two ordered outputs. Check all
    # spanning-tree basic solutions independently by matrix elimination.
    graphs = [
        (2, [(0, 1)]*2, (0, 1), (0, 1)),
        (3, [(0, 1), (0, 2), (1, 2), (1, 2)], (0, 1), (0, 2)),
        (4, [(0, 2)]*2+[(0, 3), (1, 2)]+[(1, 3)]*2, (0, 1), (2, 3)),
        (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
         (0, 1), (2, 3)),
        (5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4)] +
         [(3, 4)]*2, (0, 1), (2, 4))
    ]
    points = [Q(i, 10) for i in range(1, 10)]
    def phi(x):
        return x+Q(1, 9)*x*(1-x)*(2*x-1)
    corners = preserved = singular = 0
    for n, edges, left, right in graphs:
        assert all(sum(i in e for e in edges)+left.count(i)+right.count(i) == 4
                   for i in range(n))
        incidence = [[int(i == u)-int(i == v) for u, v in edges]
                     for i in range(n)]
        def flux(x, y):
            return [[int(i == left[0])*x+int(i == left[1])*(1-x)
                     -int(i == right[0])*y-int(i == right[1])*(1-y)]
                    for i in range(n-1)]
        for tree in combinations(range(len(edges)), n-1):
            a = [[row[j] for j in tree] for row in incidence[:-1]]
            det, m = solve(a, eye(n-1))
            if not det:
                singular += 1
                continue
            assert abs(det) == 1
            for x, y in product(points, repeat=2):
                vals = {0, Q(1), x, 1-x, y, 1-y, x-y, x+y-1}
                flow = [r[0] for r in mul(m, flux(x, y))]
                assert all(f in vals or -f in vals for f in flow)
                shifted = [r[0] for r in mul(m, flux(phi(x), phi(y)))]
                for old, new in zip(flow, shifted):
                    assert (old == new == 0) or (old and Q(8, 9) <= new/old <= Q(10, 9))
                    preserved += 1
                if min(flow) >= 0:
                    corners += 1
    assert corners > 0 and singular > 0
    return corners, preserved, singular


def zero_transfer():
    count = 0
    for invs, j, h in product(range(2, 31), range(1, 10), range(-1, 7)):
        s, u = Q(1, invs), Q(j, 10)
        k = s*u
        orig = s/(k*(s-k)*(1/k+1/(s-k)+h))
        assert orig == 1/(1+s*h*u*(1-u))
        assert abs(orig-1) <= s*abs(h)/2
        assert 1/k+1/(s-k) >= 4/s
        count += 1
    return count


def schur_checks():
    # Two retained and three eliminated coordinates. Couplings include a
    # through-line term and a mixing term. A mask also acts on spectators.
    d = diag(5, 7, 16, 21, 36)
    v = [[1, 1, 2, 1, 0], [1, 1, 0, 1, 3], [2, 0, 3, 1, 2],
         [1, 1, 1, 4, 1], [0, 3, 2, 1, 3]]
    def reduce(k, z):
        r = add(k, eye(5), -z)
        a = [row[:2] for row in r[:2]]
        b = [row[2:] for row in r[:2]]
        q = [row[2:] for row in r[2:]]
        l = mul(inv(q), transpose(b))
        lift = eye(2)+[[-x for x in row] for row in l]
        s = add(a, mul(b, l), -1)
        assert mul(r, lift) == s+[[Q(0), Q(0)]]*3
        assert inv(s) == [row[:2] for row in inv(r)[:2]]
        assert s != a
        # Sharp restriction (18a). Keep 1 or 2 high coordinates, then
        # recover all excluded paths without a power-series expansion.
        for t in (1, 2):
            f, gblock = transpose(b)[:t], transpose(b)[t:]
            m = inv([row[:t] for row in q[:t]])
            j = [row[:t] for row in q[t:]]
            high = [row[t:] for row in q[t:]]
            y = add(gblock, mul(j, mul(m, f)), -1)
            zz = add(high, mul(j, mul(m, transpose(j))), -1)
            corrected = mul(transpose(y), mul(inv(zz), y))
            short = add(a, mul(transpose(f), mul(m, f)), -1)
            assert add(short, corrected, -1) == s
            lshort = mul(m, f)+[[Q(0), Q(0)]]*(3-t)
            residual = add(l, lshort, -1)
            assert mul(transpose(residual), mul(q, residual)) == corrected
        return s, lift
    count = 0
    for frac, g in product([Q(0), Q(1, 5), Q(1, 2), Q(1)], [Q(1, 9), Q(1, 19)]):
        mask = diag(1, 1, 1, frac, frac**2)
        masked = mul(mul(mask, v), mask)
        k = add(d, masked, g)
        om = add(eye(5), mask, -1)
        assert add(v, masked, -1) == add(mul(om, v), mul(mul(mask, v), om))
        for j in range(12):
            z, w = 5+Q(j, 12), 7-Q(j, 18)
            s, u = reduce(k, z)
            t, y = reduce(k, w)
            assert add(s, t, -1) == mul(diag(w-z, w-z), mul(transpose(y), u))
            count += 1
    return count


def graph_checks():
    # Edges use indices 0,...,h-1 for internal vertices, h,... for leaves.
    # Detaching the branch in the last graph leaves a bivalent root.
    tests = [
        (2, [(2, 0)]+[(0, 1)]*3+[(1, 3)], []),
        (3, [(3, 0), (4, 0), (0, 1), (0, 2), (1, 2), (1, 2),
             (1, 5), (2, 6)], []),
        (3, [(3, 0), (0, 4), (0, 1), (0, 2)]+[(1, 2)]*3, [2, 3, 4, 5, 6])
    ]
    count = zero = 0
    for h, edges, off in tests:
        leaves = max(max(e) for e in edges)+1-h
        inc = [[int(i == a)-int(i == b) for a, b in edges]
               for i in range(h+leaves)]
        for r in range(1, 16):
            conduct = diag(*[Q(1+(i*r+2*i*i) % 13, r+2+i) for i in range(len(edges))])
            lap = mul(mul(inc, conduct), transpose(inc))
            di = [row[:h] for row in lap[:h]]
            d, inverse = solve(di, eye(h))
            assert d > 0
            jac, _ = solve([[x/4 for x in row] for row in di], eye(h))
            assert d == 4**h*jac
            b = [row[h:] for row in lap[:h]]
            tail = [[Q((r+i+1)**2)] for i in range(leaves)]
            lead = mul(inverse, mul(b, tail))
            times = [[-x] for [x] in lead]+tail
            diffs = mul(transpose(inc), times)
            currents = mul(conduct, diffs)
            assert mul(inc[:h], currents) == [[0]]*h
            for i, ([delta], [cur]) in enumerate(zip(diffs, currents)):
                if i in off:
                    assert delta == cur == 0
                    zero += 1
                elif delta:
                    alpha = 1/conduct[i][i]
                    k = abs(cur)/4
                    assert abs(delta)/(4*k) == alpha
                    assert alpha+delta**2/(4*alpha) == abs(delta)/(4*k)+k*abs(delta)
                    count += 1
    assert zero == 75
    return count, zero


def current_checks():
    # H = sin(s), A=i d/ds, in the e^(-ijs) basis. The only two
    # edges crossing Pi are j=-1,0. Entries below are i[H,Pi].
    def current(i, j):
        return Q(int(i == j-1)-int(i == j+1), 2)*(int(j >= 0)-int(i >= 0))
    def flux(sign):
        return sum(sign**(i+4)*current(i, j)*sign**(j+4)
                   for i, j in product(range(-4, 5), repeat=2))
    assert flux(1) == 1 and flux(-1) == -1
    cubic = 0
    for i, j in product(range(-31, 1), repeat=2):
        assert Q(i**3-j**3, 3)-i*j*(i-j) == Q((i-j)**3, 3)
        cubic += 1
    # Free jump roots. The sharp lower bounds follow analytically from
    # E>=5 and b<=1.01. Use squares to avoid algebraic rounding.
    roots = 0
    for b, E in product((Q(99, 100), Q(1), Q(101, 100)),
                        [5+Q(k, 32) for k in range(65)]):
        assert Q(96, 100)*9 > E > Q(101, 100)*4
        assert b/E >= Q(99, 700)
        assert b*(1-4*b/E) > Q(19, 100)
        roots += 1
    # Nonreal energies on a discrete eigenvector, and an invisible
    # spectral direction with the same compressed first moment.
    for j in range(1, 50):
        eta = Q(1, 2**j)
        assert eta/eta**2 == 2**j
        a, t = 6, Q(1, j+1)
        assert (Q(1, a-t)+Q(1, a+t))/2-Q(1, a) == t**2/(a*(a*a-t*t))
    return cubic, roots, (flux(1), flux(-1))


def detector_checks():
    # Exact integer Fourier character algebra of Z/4. With counting
    # measure, the continuum factor 2*pi in (43) is replaced by 4.
    # On a pair of disjoint patches, a lowering leaves the spectator.
    # Use pairs of integers throughout to avoid complex float arithmetic.
    def roots(k):
        return [(1, 0), (0, 1), (-1, 0), (0, -1)][k % 4]
    def times(a, b):
        x, y = a
        u, v = b
        return (x*u-y*v, x*v+y*u)
    def bar(z):
        return z[0], -z[1]
    def plus(a, b):
        return (a[0]+b[0], a[1]+b[1])
    def addall(items):
        z = (0, 0)
        for x in items:
            z = plus(z, x)
        return z
    def abs2(x):
        return times(x, bar(x))[0]
    def observe(profile, t, f):
        def a(x, j):
            return times(profile[j], roots((j+1)**2*t-j*x))
        coeff = [addall(times(bar(a(x, j)), f[j]) for j in range(4))
                 for x in range(4)]
        assert sum(map(abs2, coeff)) == 4*sum(abs2(a(0, j))*abs2(f[j]) for j in range(4))
        return [addall(times(a(x, j), coeff[x]) for x in range(4)) for j in range(4)]
    count = 0
    for t, r in product(range(-5, 6), range(1, 6)):
        f = [(r+j, 2*j-r) for j in range(4)]
        h = [(r*j+1, r-j) for j in range(4)]
        a = [(1, r), (-1, 2), (0, 0), (0, 0)]
        b = [(0, 0), (0, 0), (r, 2), (1, -1)]
        assert all(not (abs2(x) and abs2(y)) for x, y in zip(a, b))
        af, ah, bf, bh = [observe(p, t, u) for p in (a, b) for u in (f, h)]
        for i, j in combinations(range(4), 2):
            direct = addall([times(af[i], bh[j]), times(af[j], bh[i]),
                             times(ah[i], bf[j]), times(ah[j], bf[i])])
            pair = plus(times(f[i], h[j]), times(f[j], h[i]))
            weight = 16*(abs2(a[i])*abs2(b[j])+abs2(a[j])*abs2(b[i]))
            assert direct == times((weight, 0), pair)
            count += 1
    # At equal light-cone total, equal pair masses determine the unordered pair.
    unique = 0
    for total in range(2, 102):
        values = {Q(total, i)+Q(total, total-i) for i in range(1, total//2+1)}
        assert len(values) == total//2
        unique += len(values)
    return count, unique


if __name__ == "__main__":
    print("label counts, spectator ratios", slots_and_kinetics())
    print("boost quartets, rejected one-leg substitutions", high_boost())
    print("feasible tree solutions, flux comparisons, singular bases", flow_checks())
    print("soft-transfer identities", zero_transfer())
    print("Schur inverse and divided differences", schur_checks())
    print("edge substitutions, attached zero drops", graph_checks())
    print("cubic identities, shell tests, oriented fluxes", current_checks())
    print("detector products, distinct unordered masses at fixed totals", detector_checks())
    print("PASS. Finite exact arithmetic only. No continuum or scattering proof by script.")

