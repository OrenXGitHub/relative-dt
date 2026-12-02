# Calculations for Relative Donaldson–Thomas Theory and Formal Gluing

Run from the repository root with Python 3.8 or later. The standard
library suffices. The script is [verify_examples.py](verify_examples.py).

```sh
python3 calculations/verify_examples.py
```

You can also run one calculation by passing its name, for example
`python3 calculations/verify_examples.py cubic`.

| Command argument | Location in the paper | Calculation |
| --- | --- | --- |
| `spinor-stability` | Theorem 4.2(1) | The leading Hilbert coefficients of the spinor bundle on the two Fano threefolds glued along the K3 surface are 8/3 and 4. For every multirank of a subsheaf other than the full rank, the bound on a₂ − r used in the proof is negative. |
| `rank-six` | Theorem 4.2 and Proposition 4.3 | The two genus-two curves meet in 2 points, the length of the derived intersection. A Morse point has twisted monodromy 1 and Behrend weight 1. |
| `cubic` | Theorem 4.5 and Proposition 4.11 | On reduced H⁰ of the three-point Milnor fiber of s³, the monodromy has characteristic polynomial T²+T+1 and order 3. The twisted monodromy has T²−T+1 and order 6. The DT stalk has rank 2 and the Behrend weight is 2. |
| `spinor-formal-cut` | Propositions 2.5 and 4.13 | For a self-dual bundle of rank r and a curve of genus g in a Calabi–Yau threefold, Riemann–Roch gives jet layers with h¹ = r(g−1)(j+1)², so dim H¹(Z_m) = r(g−1)Σa². For the plane quartic Z in the smooth quartic section, g = 3 and deg E\|_Z = 4 = 2g−2, a destabilizing line subbundle would need a pencil of degree at most 2, and the jet dimensions are 6, 30, 84, 180. |
| `genus-nine` | Theorem 5.1 | Checks the outer contributions of 880 and the middle contribution of 224 + 32, giving 2016 in total. |
| `k3-product` | Theorems 6.1 and 6.3 | The Mukai vector of Thomas's bundles is (2,−H,1) with c₂ = 3. The jet layers have h¹ = 3(2j+1)(g−1), and their sums give d_m. The excess bundle has degree 24 on each of the four components, 96 in total, and the coherent index of one component is 24. |
| `extension-stability` | Theorem 7.1 | Intersection numbers on P¹×P²×P¹ give the L-degrees 136 and 352 of the two line bundles and slope 244. There are 54 one-dimensional fibers, and reducible fibre equations form a locus of dimension at most 20 in a space of dimension 29. |
| `projective-extension` | Theorems 7.1–7.3 | The extension space has dimension 9. The Euler-sequence recurrence gives h⁰(Λ^q T) for P⁸; its alternating sum, the K-theory index and c₈(Ω) all equal 9. The trace-free cap layers have ranks 3(d+1)², three times the dimensions (d+1)² of Section 7.2. |
| `four-lines` | Section 8 | The Gram matrix J − 3I of four coplanar lines has determinant −27. A box search confirms the lattice facts of Lemmas 8.2 and 8.3, Δ² = −8 and the degrees −7, −1 in Proposition 8.4, A_i² ≡ 12SH on Bl_L P³ (48 and 12), and that the Mukai pairings of the four states give J − 3I (Theorem 8.5). |

The script checks the finite numerical identities. The geometric inputs
(the moduli identifications, the restriction maps and the obstruction
theories) are addressed in the paper.
