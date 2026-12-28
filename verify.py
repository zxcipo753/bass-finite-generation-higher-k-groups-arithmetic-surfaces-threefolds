#!/usr/bin/env python3
"""Exact finite checks for the accompanying paper. Standard library only.

No computation of a motivic or arithmetic K-group is claimed. The checks
test the algebra in the bounds and the examples, not the geometric inputs.
"""
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, gcd, prod


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def matrix_product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def rank(a):
    rows = [[Q(x) for x in row] for row in a]
    r = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        p = rows[r][j]
        rows[r] = [x / p for x in rows[r]]
        for i in range(r + 1, len(rows)):
            c = rows[i][j]
            rows[i] = [x - c * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def prime_factors(n):
    p = 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e:
            yield p, e
        p += 1
    if n > 1:
        yield n, 1


def transfer_checks():
    # Multiply in Z[b] before imposing b^(d+1)=0.
    count = 0
    for d, degree in product(range(4), range(1, 65)):
        inv = [(-1)**j * degree**(d-j) for j in range(d+1)]
        coeff = [degree*x for x in inv] + [0]
        for i, x in enumerate(inv):
            coeff[i+1] += x
        m = degree**(d+1)
        require(coeff == [m] + [0]*d + [(-1)**d], (d, degree, coeff))
        # A Jordan block gives a kernel element of full order m.
        # This tests sharpness for the abstract nilpotence input only.
        v = [(-degree)**j for j in range(d+1)] + [0]
        require(all((degree*v[j] + v[j+1]) % m == 0
                    for j in range(d+1)), ("Jordan", d, degree))
        require(gcd(v[0], m) == 1, ("order", m))
        count += 1
    cases = 0
    for cyclic in product(range(1, 13), repeat=3):
        for m in (1, 2, 4, 6, 8, 9, 12, 25, 60, 72, 400):
            killed = prod(gcd(t, m) for t in cyclic)
            bound = prod(prod(gcd(t, p) for t in cyclic)**e
                         for p, e in prime_factors(m))
            require(bound % killed == 0, ("torsion", cyclic, m))
            cases += 1
    # The two independent comparisons in Lemma 2.1 reach degree two.
    for d in (2, 3, 4):
        b = d + 1
        log_slots = [(j, j-2) for j in range(2, d+1)]
        ok = 2 >= b-2 and all(a <= 1 for _, a in log_slots)
        require(ok == (d <= 3), ("endpoint", d))
    print(f"PASS  {count} transfer polynomials and {cases} finite torsion bounds")


def fermat_checks():
    space = list(product(range(5), repeat=2))
    nonzero = [v for v in space if v != (0, 0)]
    stabilizers = {(u, v) for u, v in nonzero if u*v*(u-v) % 5 == 0}

    def act(mat, uv):
        a, b, c, d = mat
        u, v = uv
        return (a*u+b*v) % 5, (c*u+d*v) % 5

    valid = set()
    for mat in product(range(5), repeat=4):
        a, b, c, d = mat
        if (a*d-b*c) % 5 and all(act(mat, z) not in stabilizers
                                 for z in stabilizers):
            valid.add(mat)
    B = (1, 3, 2, 4)
    require(len(stabilizers) == 12 and len(valid) == 24 and B in valid,
            ("GL2", len(valid)))
    # On C the holomorphic characters are (a,b) with a,b>0, a+b<5.
    # An independent count of invariant holomorphic 2-forms.
    chars = [(a, b) for a, b in space if a*b and a+b < 5]
    Bt = (B[0], B[2], B[1], B[3])
    def zero_sum(x, y):
        return all((a+b) % 5 == 0 for a, b in zip(x, y))
    pg = sum(zero_sum(x, act(Bt, y)) for x, y in product(chars, repeat=2))
    require(len(chars) == 6 and pg == 0, ("p_g", pg))
    require((2-2*len(chars))**2 == 25*4, "Euler characteristic")
    # Evaluate fixed loci directly in three finite fields containing mu_5.
    sizes = []
    for p in (11, 31, 61):
        root = next(r for r in range(2, p) if pow(r, 5, p) == 1)
        points = [(x, y, 1) for x, y in product(range(p), repeat=2)
                  if (x**5 + y**5 + 1) % p == 0]
        points += [(x, 1, 0) for x in range(p) if (x**5+1) % p == 0]
        def fixed(uv):
            u, v = uv
            s, t = pow(root, u, p), pow(root, v, p)
            # Equality up to projective scaling via all 2 by 2 minors.
            return sum((x*y*(s-t)) % p == (x*z*(s-1)) % p ==
                       (y*z*(t-1)) % p == 0 for x, y, z in points)
        fix = {g: fixed(g) for g in space}
        require(all(fix[g] == (5 if g in stabilizers else 0)
                    for g in nonzero), ("fixed points", p))
        require(all(fix[g]*fix[act(B, g)] == 0 for g in nonzero),
                ("free action", p))
        require(len(points)**2 % 25 == 0, ("orbits", p))
        sizes.append(len(points))
    print(f"PASS  625 matrices, 24 free twists, p_g={pg}, point counts {sizes}")


def projector_checks():
    # Coordinates 1, D_1, D_2, [point].  Intersection D_1 D_2=25.
    def times(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return [a*e, a*f+b*e, a*g+c*e, a*h+d*e+25*(b*g+c*f)]
    basis = identity(4)
    k = [0, Q(2, 5), Q(2, 5), 0]
    require(times(k, k)[3] == 8, "K^2")
    todd = [1, -Q(1, 5), -Q(1, 5), 1]
    # td^{-1}=1+K/2+K^2/4-td_2.
    tinv = [1, Q(1, 5), Q(1, 5), 1]
    require(times(todd, tinv) == basis[0], "Todd inverse")
    intersect = [[times(x, y)[3] for y in basis] for x in basis]
    diag = [[0, 0, 0, 1], [0, 0, Q(1, 25), 0],
            [0, Q(1, 25), 0, 0], [1, 0, 0, 0]]
    require(matrix_product(diag, intersect) == basis, "Chow diagonal")
    # Coefficient matrices use the first variable as source. Remove S x z,
    # then compose the remainder with its transpose in the middle pairing.
    rem = [row.copy() for row in diag]
    rem[0][3] = 0
    residual = matrix_product(matrix_product(rem, intersect), list(zip(*rem)))
    middle = [row.copy() for row in rem]
    middle[3][0] = 0
    require(residual == middle, "residual divisor products")
    euler = [[times(times(x, y), todd)[3] for y in basis] for x in basis]
    # Multiply the source of each simple tensor by td^{-1}.
    kernel = [[sum(times(basis[i], tinv)[a] * diag[i][b] for i in range(4))
               for b in range(4)] for a in range(4)]
    require(matrix_product(kernel, euler) == basis, "K-correspondence identity")
    require(matrix_product(diag, euler) != basis, "Todd correction needed")
    print("PASS  Chow intersection and K-theory Euler duality with Todd correction")


def compose(g, h):
    return tuple(g[i] for i in h)


def rank_checks():
    # A is a permutation module plus two trivial summands.  Count invariants
    # on A x embeddings by averaging traces, independently of (19).
    count = 0
    for d in range(1, 5):
        H = list(permutations(range(d)))
        one = tuple(range(d))
        dim = d + 2
        tr = {g: 2+sum(i == j for i, j in enumerate(g)) for g in H}
        af = Q(sum(tr.values()), len(H))
        for c in H:
            if compose(c, c) != one:
                continue
            for real, complex_pairs in ((1, 0), (2, 1), (0, 2)):
                # For a real place, conjugation acts on the right by c.
                # For a complex pair it swaps the two copies of H.
                pairs = [sum(compose(g, h) == h for h in H) for g in H]
                twisted = [sum(compose(compose(g, h), c) == h for h in H)
                           for g in H]
                ranks = []
                for sign in (1, -1):
                    actual = Q(sum(tr[g]*((real+2*complex_pairs)*pairs[i]
                                          + sign*real*twisted[i])
                                   for i, g in enumerate(H)), 2*len(H))
                    predicted = complex_pairs*dim + real*Q(dim+sign*tr[c], 2)
                    require(actual == predicted and actual.denominator == 1,
                            ("rank", d, c, sign))
                    ranks.append(int(actual))
                plus, minus = ranks
                require(plus >= af and plus+minus == (real+2*complex_pairs)*dim,
                        ("units", d, c))
                if (real, complex_pairs, d) == (1, 0, 2) and c != one:
                    require((plus-af, minus, plus) == (0, 1, 3), "quadric")
                count += 1
    # For the Fermat quotient over Q both fibre classes and the end terms
    # are fixed. Test the degree-one subtraction and the regulator parity.
    def borel(n, plus, minus, fixed):
        if n == 1:
            return plus - fixed
        if n % 2 == 0:
            return 0
        return minus if n % 4 == 3 else plus
    split = [borel(n, 4, 0, 4) for n in range(1, 14)]
    require([n for n, r in enumerate(split, 1) if r] == [5, 9, 13]
            and sum(split) == 12, "split ranks")
    print(f"PASS  {count} real/complex trace comparisons, quadric and split examples")


def multiple_fibre_checks():
    # Section 8. Coordinates on S and T use 1, t, t^2 for a plane
    # (pulled back on S), with the exceptional curve last on S.
    # On the ruled component U use 1, h, s, hs, with s tautological.
    zero_s, zero_t, zero_u = [0]*4, [0]*3, [0]*4
    point = [0, 1, 0, -1]
    sections = [[1, 0, -1, sign] for sign in (1, -1)]
    gluing = [
        [0, 0, 0, 1] + zero_t + [-x for x in sections[0]],
        [0, 0, 1, 0] + zero_t + [-x for x in point],
        zero_s + [0, 1, 0] + [-x for x in sections[1]],
        zero_s + [0, 0, 1] + [-x for x in point],
    ]
    # s^2+s = 3s-1. The pullbacks of t and t^2 vanish on T and U.
    double = [-1, 0, 3, 0]
    require(double[0] + double[2] == 2, "generic multiplicity")
    residues = [
        [1, 0, 0, 0] + [1, 0, 0] + double,
        [0, 1, 0, 0] + zero_t + zero_u,
        [0, 0, 1, 0] + zero_t + zero_u,
    ]
    relations = rank(gluing)
    image = rank(gluing + residues) - relations
    closed = len(gluing[0]) - relations
    correction = closed - image
    require((relations, image, closed, correction) == (4, 3, 7, 4),
            ("gluing and residues", relations, image, closed, correction))
    # The two regular centres have codimensions 3 and 2 and ranks 1 and 2.
    require(3 + correction == 3 + (3-1)*1 + (2-1)*2, "blowup ranks")
    print("PASS  double component, gluing rank 4, boundary rank 3, correction 4")


def boundary_checks():
    # In the truncated polynomial ring Q[t]/t^4, the hypersurface class
    # is the exact Koszul expression 1-(1-t)^d.
    for d in range(1, 129):
        poly = [0]+[(-1)**(i+1)*comb(d, i) for i in (1, 2, 3)]
        op = [[poly[i-j] if i >= j else 0 for j in range(4)] for i in range(4)]
        require(rank(op) == 3, ("hypersurface", d))
    # Enumerate small cyclic maps x -> a*x from Z/b to Z/c and count the
    # actual kernels and images. Check (23) whenever the localization
    # divisibilities hold. This is a test of the abelian-group inference.
    def size(q, j):
        return 1 if j % 2 == 0 else (q**((j+1)//2)-1)**4
    cases = 0
    for b, c in product(range(1, 19), repeat=2):
        for a in range(c):
            if a*b % c:
                continue
            vals = [(a*x) % c for x in range(b)]
            kernel, cokernel = vals.count(0), c//len(set(vals))
            for q, n in product((2, 3, 4, 5, 7, 8, 9), range(2, 10)):
                f, g = size(q, n), size(q, n-1)
                if f % kernel or g % cokernel:
                    continue
                require(c <= b*g and b <= f*c, ("index", q, n, a, b, c))
                require((n % 2 or kernel == 1) and (n % 2 == 0 or cokernel == 1),
                        ("parity", q, n, b, c))
                cases += 1
    require(cases > 5000, "too few cyclic test cases")
    print(f"PASS  128 hypersurface matrices, {cases} cyclic localization tests")


def arithmetic_plane_checks():
    # Count actual images modulo m. This checks the non-diagonal Smith
    # computation also at primes dividing d, especially the prime two.
    count = 0
    for d in range(1, 65):
        h = comb(d, 2)
        s1 = gcd(d, h)
        s2 = d*d//s1
        require(s2 % s1 == 0, ("Smith divisibility", d))
        require((s1, s2) == ((d, d) if d % 2 else (d//2, 2*d)),
                ("Smith parity", d, s1, s2))
        for m in range(1, 33):
            image = {((d*x) % m, (d*y-h*x) % m)
                     for x, y in product(range(m), repeat=2)}
            require(len(image)*gcd(m, s1)*gcd(m, s2) == m*m, (d, m))
            count += 1
    # A plane of degree one gives U=A^2_Z and D=P^1_Z. For larger
    # degrees take d distinct concurrent rational lines. Removing the
    # common section gives d affine lines, with a splitting by projection
    # to the section on G-theory. U is (A^1 minus d-1 points) times A^1
    # over Q. To avoid coincidences at finite primes, test that second
    # geometric description integrally only for d <= 3 (points 0 and 1).
    def b(j):
        return int(j == 0 or (j >= 5 and j % 4 == 1))
    for d, n in product(range(1, 4), range(1, 34)):
        r_open = b(n) + (d-1)*b(n-1)
        r_closed = (d+1)*b(n-1)
        require(r_open+2*b(n-1) == b(n)+r_closed, ("plane ranks", d, n))
    print(f"PASS  {count} arithmetic Smith images, 99 plane rank examples")


def coefficient_checks():
    # Bounds for the indices in (30)-(32). Test the arithmetic-degree
    # shift in Hochschild-Serre and both logarithmic rows. No assertion
    # about actual cohomology groups is made by this loop.
    indices = 0
    for d in range(2, 13):
        for s in range(d-1, d+15):
            for a in range(2*d+2):
                if (a+s) % 2:
                    continue
                j = (a+s)//2
                geom = {a, a-1}.intersection(range(2*d+1))
                require(all(i < 2*j for i in geom), ("weights", d, s, a))
                indices += 1
            slots = {(j, a) for j in range(d+1) for a in range(d+1)
                     if j-a == s}
            expected = {(d, 0)} if s == d else set()
            if s == d-1:
                expected = {(d, 1), (d-1, 0)}
            require(slots == expected, ("log slots", d, s))
            require(all(j+1-a >= 2 for j, a in slots), ("dual index", d, s))
    # A finite filtration model for the restriction argument. Any unit
    # minor modulo p remains invertible at all tested higher powers.
    tests = 0
    for p in (2, 3, 5):
        for a, b, c, d in product(range(p), repeat=4):
            if (a*d-b*c) % p == 0:
                continue
            for r in range(1, 6):
                m = p**r
                mat = [[a+p*r, b-p], [c+p**2, d+p*(r+1)]]
                (x, y), (z, w) = mat
                adj = [[w, -y], [-z, x]]
                det = x*w-y*z
                inv = pow(det, -1, m)
                rec = matrix_product(adj, mat)
                require([[inv*t % m for t in row] for row in rec] == identity(2),
                        ("unit minor", p, r, mat))
                tests += 1
    print(f"PASS  {indices} coefficient indices and {tests} unit-minor lifts")


def main():
    transfer_checks()
    fermat_checks()
    projector_checks()
    rank_checks()
    multiple_fibre_checks()
    boundary_checks()
    arithmetic_plane_checks()
    coefficient_checks()
    print("All finite checks passed. The general theorems require the written proofs.")


if __name__ == "__main__":
    main()
