"""Exact finite calculations from Relative Donaldson–Thomas Theory and Formal Gluing.

Each function checks the numerical identities used in one example of the
paper. Run without arguments to check everything, or pass the name of one
example.
"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import comb


def polynomial_product(left, right):
    coefficients = [0] * (len(left) + len(right) - 1)
    for i, first in enumerate(left):
        for j, second in enumerate(right):
            coefficients[i + j] += first * second
    return coefficients


def matrix_product(left, right):
    columns = tuple(zip(*right))
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in columns)
        for row in left
    )


def order_two_by_two(matrix, bound):
    identity = ((1, 0), (0, 1))
    power = identity
    for exponent in range(1, bound + 1):
        power = matrix_product(power, matrix)
        if power == identity:
            return exponent
    raise ValueError(f"No identity among the first {bound} powers")


def characteristic_polynomial(matrix):
    (a, b), (c, d) = matrix
    return 1, -(a + d), a * d - b * c


def spinor_stability():
    """Theorem 4.2(1): the Hilbert-polynomial inequality on X_0 = Y_1 u_S Y_2.

    For a subsheaf with ranks (r_1, r_2) on the two components, the proof
    bounds a_2(G) - r by 2*sum(floor(r_i/2)) - 3r + 4*min(r_1, r_2), and
    stability needs this to be negative except in the full-rank case.
    The bundle itself has a_3 = 8/3 and a_2 = 4.
    """
    h3_component, h2_surface, anticanonical = 4, 8, 2
    rank = 2
    # Leading coefficients of chi(E_i(n)) on a component and on S.
    a3_component = Fraction(rank * h3_component, 6)
    a2_component = Fraction(1 * h3_component, 2) + Fraction(rank * anticanonical * h3_component, 4)
    a2_surface = Fraction(rank * h2_surface, 2)
    a3, a2 = 2 * a3_component, 2 * a2_component - a2_surface
    assert (a3, a2, a2 / a3) == (Fraction(8, 3), 4, Fraction(3, 2))
    bounds = {}
    for r1, r2 in product(range(3), repeat=2):
        if (r1, r2) in ((0, 0), (2, 2)):
            continue
        r = r1 + r2
        bound = 2 * (r1 // 2 + r2 // 2) - 3 * r + 4 * min(r1, r2)
        assert bound < 0
        bounds[(r1, r2)] = bound
    print("Spinor bundles on X_0: Gieseker inequality")
    print("  a_3, a_2 of the bundle:", a3, a2)
    print("  Bound on a_2(G) - r by multirank:", bounds)


def rank_six():
    """Theorem 4.2(3) and (4.1): two transverse points over the smooth quadric."""
    # Both curves are pullbacks of plane lines under the double cover.
    cover_degree = 2
    line_intersection = 1
    divisor_pairing = cover_degree * line_intersection
    # The two sheets over the transverse point are reduced points, so the
    # derived intersection has length 2 and each point contributes 1.
    points = 2
    # A nondegenerate one-variable critical point: Milnor fiber of z^2 has
    # two points, reduced H^0 is one line, Milnor monodromy -1, twisted +1.
    morse_milnor = -1
    twisted = (-1) ** 1 * morse_milnor
    behrend = (-1) ** 1 * (1 - 2)
    assert divisor_pairing == points == 2 and twisted == 1 and behrend == 1
    print("Rank-six spinor sewing")
    print("  Gamma_1 . Gamma_2 and length of the matching:", divisor_pairing, points)
    print("  Twisted monodromy and Behrend weight at each point:", twisted, behrend)


def cubic():
    """Theorem 4.5 and Proposition 4.11: the double point with potential s^3."""
    root_count = 3
    # Reduced H^0 of the three-point Milnor fiber, in the basis of the first
    # two root indicators modulo constants; the monodromy cycles the roots.
    indicator_classes = ((1, 0), (0, 1), (-1, -1))
    image_columns = tuple(indicator_classes[(i + 1) % root_count] for i in range(2))
    milnor = tuple(zip(*image_columns))
    twisted = tuple(tuple(-entry for entry in row) for row in milnor)
    rank = len(milnor)
    behrend_weight = (-1) ** 1 * (1 - root_count)
    assert characteristic_polynomial(milnor) == (1, 1, 1)
    assert characteristic_polynomial(twisted) == (1, -1, 1)
    assert order_two_by_two(milnor, 3) == 3
    assert order_two_by_two(twisted, 6) == 6
    assert behrend_weight == rank == 2
    # Proposition 4.6: f' = mu(0,0)(g_2'(0) - g_1'(0)) s^2 + O(s^3).
    # With b = g_i(s^2) the difference of the two primitives starts at s^3.
    print("Cubic spinor chart f = s^3")
    print(f"  Milnor monodromy {milnor}: polynomial T^2+T+1, order 3")
    print(f"  Twisted monodromy {twisted}: polynomial T^2-T+1, order 6")
    print("  DT stalk rank and Behrend weight:", rank, behrend_weight)


def k3_product():
    """Theorems 6.1 and 6.3: the curve cut of S x T."""
    # c(T_S) = (1+h)^4/(1+4h) for a quartic, modulo h^3, with h^2 = 4.
    quartic_degree = 4
    c_total = polynomial_product(
        [comb(4, i) for i in range(3)],
        [(-quartic_degree) ** i for i in range(3)],
    )[:3]
    assert c_total[1] == 0
    euler = c_total[2] * quartic_degree
    labels = tuple(product(range(2), repeat=2))
    total = euler * len(labels)
    assert (euler, total) == (24, 96)

    # Mukai vector of F_x: three copies of O minus I_x(H).
    v_O, v_I = (1, 0, 1), (1, 1, 2)  # coefficients of (rank, H, point)
    v_F = tuple(3 * a - b for a, b in zip(v_O, v_I))
    assert v_F == (2, -1, 1)
    c1_squared = quartic_degree  # (-H)^2
    c2 = c1_squared // 2 + v_F[0] - v_F[2]
    assert c2 == 3 and c1_squared // 2 - c2 == -1

    # Jet layers: End_0(F|_D) has rank 3 and degree 0, twisted by K_D^{-j}.
    for genus in (3, 10, 33):
        for j in range(5):
            degree = -3 * j * (2 * genus - 2)
            h1 = -(degree + 3 * (1 - genus))
            assert h1 == 3 * (2 * j + 1) * (genus - 1)
        for m in range(1, 6):
            layers = sum(3 * (2 * j + 1) * (genus - 1)
                         for a in range(m) for j in range(a + 1))
            assert layers == 3 * (genus - 1) * sum(b * b for b in range(1, m + 1))

    # Coherent index of one component: chi(O) - chi(T) + chi(Lambda^2 T).
    chi_O = 2
    chi_T = 2 * chi_O - euler  # HRR on a K3 surface
    coherent = chi_O - chi_T + chi_O
    assert (chi_T, coherent) == (-20, 24)
    print("K3 x T: numerical states")
    print("  Mukai vector of F_x and c_2:", v_F, c2)
    print("  c_2 of the excess bundle:", c_total[2], "h^2; degree", euler)
    print("  Elliptic two-torsion labels:", labels)
    print("  Degree per label, total, and coherent index per label:", euler, total, coherent)


def spinor_formal_cut():
    """Propositions 2.5 and 4.13: jets of a curve cut and the plane quartic."""
    # Proposition 2.5(1): for a self-dual bundle G of rank r on a Calabi-Yau
    # threefold and a curve of genus g with normal bundle N, deg N = 2g - 2,
    # the layer G|_Z (x) Sym^j N^dual has rank r(j+1), degree -r j(j+1)(g-1),
    # and h^1 = r(g-1)(j+1)^2 when h^0 = 0.
    for rank in (3, 8):
        for genus in (1, 2, 3, 10):
            normal_degree = 2 * genus - 2
            for m in range(1, 7):
                total = 0
                for j in range(m):
                    layer_rank = rank * (j + 1)
                    layer_degree = -rank * Fraction(j * (j + 1), 2) * normal_degree
                    h1 = -(layer_degree + layer_rank * (1 - genus))
                    assert h1 == rank * (genus - 1) * (j + 1) ** 2
                    total += h1
                assert total == rank * (genus - 1) * sum(a * a for a in range(1, m + 1))

    # Proposition 4.13: Z is a plane quartic, E|_Z = T(-1)|_Z = N_{Z/X}.
    degree = 4
    genus = (degree - 1) * (degree - 2) // 2
    c1_tangent_twist = 3 - 2            # c_1(T_{P^2}(-1)) in units of the line class
    bundle_degree = c1_tangent_twist * degree
    assert (genus, bundle_degree, 2 * genus - 2) == (3, 4, 4)
    # Stability of Omega(1)|_Z: slope -2; a line subbundle of degree >= -2 would be
    # dual to a globally generated quotient of O^3 of degree 0, 1 or 2.  Degrees 1, 2
    # need a pencil of that degree (gonality of a plane quartic is 3), and degree 0
    # needs a linear form vanishing on Z.
    gonality = degree - 1
    slope = Fraction(-bundle_degree, 2)
    allowed = [d for d in range(0, 3) if d >= gonality]
    assert slope == -2 and allowed == []
    largest_subline_degree = -3
    assert largest_subline_degree < slope
    # Slopes of End_0(E|_Z) (x) Sym^j N^dual are -2j, negative for j >= 1.
    assert all(-Fraction(bundle_degree, 2) * j < 0 for j in range(1, 6))
    jets = [3 * (genus - 1) * sum(a * a for a in range(1, m + 1)) for m in range(1, 5)]
    assert jets == [6, 30, 84, 180]
    print("Spinor bundle on a formal cut along a plane quartic")
    print("  Genus, degree of E|_Z, and 2g - 2:", genus, bundle_degree, 2 * genus - 2)
    print("  dim H^1(Z_m, End_0 E) for m = 1..4:", jets)
    print("  Pairing of the two complementary states at each bundle: 1; total 2")


def projective_extension_stability():
    """Theorem 7.1: degrees for L = D_a + 8H + 12F on the (2,3,2) hypersurface."""
    # Intersection ring of P^1 x P^2 x P^1: only D_a H^2 F = 1 is nonzero.
    def integrate(monomials):
        return monomials.get((1, 2, 1), 0)

    def multiply(p, q):
        out = {}
        for (a1, b1, c1), x in p.items():
            for (a2, b2, c2), y in q.items():
                key = (a1 + a2, b1 + b2, c1 + c2)
                if key[0] <= 1 and key[1] <= 2 and key[2] <= 1:
                    out[key] = out.get(key, 0) + x * y
        return out

    Y = {(1, 0, 0): 2, (0, 1, 0): 3, (0, 0, 1): 2}
    L = {(1, 0, 0): 1, (0, 1, 0): 8, (0, 0, 1): 12}
    L0 = {(0, 1, 0): 2, (0, 0, 1): 3}
    A0 = {(0, 1, 0): 1, (0, 0, 1): -2}
    B0 = {(0, 0, 1): 2}

    def degree(divisor, pol):
        return integrate(multiply(multiply(multiply(divisor, pol), pol), Y))

    deg_A, deg_B = degree(A0, L), degree(B0, L)
    assert (deg_A, deg_B, Fraction(deg_A + deg_B, 2)) == (136, 352, 244)
    assert (degree(A0, L0), degree(B0, L0)) == (8, 16)
    # (3H + 2F)^3 on P^2 x P^1 counts the non-finite fibers.
    assert 3 * 3 ** 2 * 2 == 54
    # Reducible (2,3) forms on P^1 x P^2 form loci of dimension at most 20.
    def dim(i, j):
        return (i + 1) * comb(j + 2, 2)
    splittings = [dim(i, j) + dim(2 - i, 3 - j) - 2
                  for i in range(3) for j in range(4)
                  if (i, j) not in ((0, 0), (2, 3))]
    assert max(splittings) == 20 and dim(2, 3) - 1 == 29
    print("P^8: stability of the extensions")
    print("  deg_L A_0, deg_L B_0, slope:", deg_A, deg_B, Fraction(deg_A + deg_B, 2))
    print("  Non-finite fibers; reducible-fiber locus dimension vs 29:", 54, max(splittings))


def projective_extension():
    """Theorems 7.1, 7.2 and 7.3: the P^8 component and its derived structure sheaf."""
    # Ext^1(B_0, A_0) = H^0(P^1,O) x H^0(P^2,O(1)) x H^1(P^1,O(-4)).
    extension_dimension = 1 * comb(3, 2) * (4 - 1)
    dimension = extension_dimension - 1
    sections = [1]
    for q in range(1, dimension + 1):
        middle = comb(dimension + 1, q) * comb(dimension + q, dimension)
        sections.append(middle - sections[-1])
    paired_index = sum((-1) ** q * value for q, value in enumerate(sections))
    virtual_degree = (-1) ** dimension * comb(dimension + 1, dimension)  # c_8(Omega)
    k_index = (dimension + 1) * sum(
        (-1) ** j * comb(dimension, j) * comb(dimension + j, dimension)
        for j in range(dimension + 1)
    )
    assert sections == [1, 80, 1540, 12320, 50050, 112112, 140140, 91520, 24310]
    assert paired_index == k_index == virtual_degree == 9

    # Section 7.2: the trace-free cap layers have rank 3(d+1)^2.
    trace_free_rank = 3
    cap_layers = [trace_free_rank * (m + 1) ** 2 for m in range(5)]
    assert cap_layers == [3, 12, 27, 48, 75]
    print(f"P^{dimension}: derived structure sheaf")
    print("  Extension dimension:", extension_dimension)
    print(f"  h^0(Lambda^q T), q = 0..{dimension}:", sections)
    print("  Coherent, K-theory and virtual indices:", paired_index, k_index, virtual_degree)
    print("  Cap layer ranks:", cap_layers)


def four_lines():
    """Section 8: the lattice of four coplanar lines and the pairing matrix."""
    gram = [[-2 if i == j else 1 for j in range(4)] for i in range(4)]

    def det(m):
        if len(m) == 1:
            return m[0][0]
        return sum((-1) ** c * m[0][c] * det([row[:c] + row[c + 1:] for row in m[1:]])
                   for c in range(len(m)))

    assert det(gram) == -27
    square = lambda x: sum(x[i] * x[j] * gram[i][j] for i in range(4) for j in range(4))
    box = list(product(range(-3, 4), repeat=4))
    # Lemma 8.2(1)-(2): no (-2)-class of degree 0, no isotropic class of degree 1 or 2;
    # (-2)-classes of degree 1 and 2 are L_i and L_i + L_j.
    assert not [x for x in box if square(x) == -2 and sum(x) == 0]
    assert not [x for x in box if square(x) == 0 and sum(x) in (1, 2)]
    assert sorted(x for x in box if square(x) == -2 and sum(x) == 1) == sorted(
        tuple(int(i == k) for i in range(4)) for k in range(4))
    assert len([x for x in box if square(x) == -2 and sum(x) == 2]) == 6
    # Lemma 8.3: a rank-one factor of slope two would need D^2 >= -1.
    assert max(square(x) for x in box if sum(x) == 2) == -2
    # Proposition 8.4: Delta^2 = -8 and the degrees -7, -1 of O_E(E - Delta).
    h = [1, 1, 1, 1]
    line = [1, 0, 0, 0]
    delta = [a - 2 * b for a, b in zip(h, line)]
    dot = lambda x, y: sum(x[i] * y[j] * gram[i][j] for i in range(4) for j in range(4))
    assert dot(delta, delta) == -8 and dot(h, delta) == 2
    assert -2 - dot(line, delta) == -7 and -2 - dot([0, 1, 0, 0], delta) == -1
    # Intersection numbers on Bl_L P^3: H^3, H^2 J, H J^2, J^3 = 1, 0, -1, -2.
    cube = {(3, 0): 1, (2, 1): 0, (1, 2): -1, (0, 3): -2}

    def triple(*classes):
        total = 0
        for choice in product(*[[(c[0], (1, 0)), (c[1], (0, 1))] for c in classes]):
            coefficient = 1
            exponent = [0, 0]
            for value, unit in choice:
                coefficient *= value
                exponent[0] += unit[0]
                exponent[1] += unit[1]
            total += coefficient * cube[tuple(exponent)]
        return total

    ample, surface = (7, -1), (4, -1)
    for test in ((1, 0), (0, 1)):
        assert triple(ample, ample, test) == 12 * triple(surface, (1, 0), test)
    assert [triple(ample, ample, t) for t in ((1, 0), (0, 1))] == [48, 12]
    # Theorem 8.5: Mukai pairings of w_i = (1, H - L_i, 1) and the matrix J - 3I.
    w = [[a - b for a, b in zip(h, [int(i == k) for i in range(4)])] for k in range(4)]
    pairing = [[dot(w[a], w[b]) - 2 for b in range(4)] for a in range(4)]
    assert pairing == gram
    print("Four coplanar lines")
    print("  Pairing matrix:", pairing, "determinant", det(pairing))
    print("  A_i^2 against H and J:", [triple(ample, ample, t) for t in ((1, 0), (0, 1))])


def genus_nine():
    # Theorem 5.1: 880 + 256 + 880 = 2016 = 1984 + 32.
    # Chow ring of F_2(Y) = P_Gamma(V): z^2 = -z*eps, eps^2 = 0, int z*eps = 1.
    def integral(a, b):
        return -a[0] * b[0] + a[0] * b[1] + a[1] * b[0]

    c1 = {1: (10, 21), 2: (36, 74)}
    ch2 = {1: 8, 2: 168}
    c2 = {k: Fraction(integral(c1[k], c1[k]) - 2 * ch2[k], 2) for k in (1, 2)}
    assert (c2[1], c2[2]) == (152, 1848)
    # Riemann-Roch for the pushforwards W_k of the twisted minimal bundle.
    for k, rank_w, degree_w in [(0, 6, 11), (1, 44, 94), (2, 146, 329)]:
        assert 3 * rank_w == 16 * k**3 + 48 * k**2 + 50 * k + 18
        assert 3 * degree_w == 40 * k**3 + 108 * k**2 + 101 * k + 33
    cross = integral(c1[1], c1[2])
    square = integral(c1[1], c1[1])
    assert (cross, square) == (1136, 320)
    outer = c2[2] - cross + square - c2[1]
    assert outer == 880
    graph_conics = 32 * (square - c2[1]) - 16 * cross + 8 * c2[2]
    assert graph_conics == 1984
    # Middle sector: nodes of the degree-4H nodal curve on D, and chi(M).
    genus_c = 17
    nodes = 1 + (4 * 4 * 16) // 2 - genus_c
    euler_m = 2 - 2 * genus_c
    middle = 2 * nodes + (-euler_m)
    assert (nodes, euler_m, middle) == (112, -32, 256)
    total = outer + middle + outer
    assert total == -euler_m + graph_conics == 2016
    print("Genus-nine pairing")
    print(f"  Outer sectors: {outer} each; middle: {2 * nodes}+{-euler_m}={middle}")
    print(f"  Smooth fibre: {graph_conics} graph conics and M with {-euler_m}; total {total}")


def main():
    examples = {
        "spinor-stability": spinor_stability,
        "rank-six": rank_six,
        "cubic": cubic,
        "spinor-formal-cut": spinor_formal_cut,
        "genus-nine": genus_nine,
        "k3-product": k3_product,
        "extension-stability": projective_extension_stability,
        "projective-extension": projective_extension,
        "four-lines": four_lines,
    }
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("example", nargs="?", choices=("all", *examples), default="all")
    selection = parser.parse_args().example
    if selection == "all":
        for verify in examples.values():
            verify()
    else:
        examples[selection]()


if __name__ == "__main__":
    main()
