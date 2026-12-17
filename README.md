# Induced subgraph profiles of strongly regular graphs

[Read the paper](paper/profiles.pdf) · [LaTeX source](paper/profiles.tex) · [中文说明](README.zh-CN.md) · [Reproduce the checks](#reproduce-the-checks)

**Research draft, 17 December 2026.** This AI-assisted manuscript is open for scrutiny. It has not been peer reviewed. No claim of priority is made.

How much can the counts of induced subgraphs on $k$ vertices change when the strongly regular parameters and every smaller count stay fixed?

**The answer is one independent direction per connected unlabelled graph on $k$ vertices of minimum degree at least three.** The upper bound holds for every parameter set. For each fixed $k$, the construction attains it at a single set of parameters and a single common lower profile for every sufficiently large power of two $q$.

$$
(n,d,\lambda,\mu)=\left(q^2,\frac{q(q-1)}{2},\frac{q(q-2)}{4},\frac{q(q-2)}{4}\right).
$$

| Order | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Minimum degree at least three | 1 | 3 | 19 | 150 | 2,590 |
| Dimension with all lower counts fixed | 1 | 3 | 19 | 150 | 2,589 |

At eight vertices the disjoint union of two four-cliques drops out. The corresponding signed homomorphism sum is the square of a lower-order sum.

## What the construction proves

- **Realization, Sections 1–3.** Every integral vector satisfying the linear constraints occurs as an actual difference after multiplication by $2q^k$ for sufficiently large $q$ depending on the vector. We do not assert that every primitive lattice vector occurs without scaling.
- **Interpolation, Section 4.** Fixing only the profile through order $r<k$ gives a dimension formula involving disjoint unions of components larger than $r$. The maximum is over attainable initial profiles. As $q$ varies, the selected induced counts and $q$ are algebraically independent.
- **Random choices, Section 5.** Small connected zero-sum supports in the construction have independent Poisson limits. Two graphs sharing the same row permutations can have all signed support totals cancel through six and still differ in their six-vertex counts. A 256-vertex example witnesses the first such failure. This probability model samples construction data, with no assumption of uniform sampling over isomorphism classes.
- **Applications, Sections 6–7.** For every $k\ge5$, a single pair first differs at hook index $k+1$ for the adjacency, Laplacian and signless Laplacian matrices, and at observation count $k$ for the Gaussian process risk as a function. The risk difference changes sign near precision $4/\tau$. The uniqueness statement is on a fixed bounded interval for sufficiently large $q$.
- **Finite examples, Section 8.** The rook and Shrikhande graphs first differ at four observations at $\tau=t=1$. A separate certificate yields $2^{19}$ distinct six-vertex profiles on 1,024 vertices sharing one five-vertex profile.

The repeated-fibre correction in Section 5 concerns a specific statistic in the construction. It does **not** give the minimum order at which a Gaussian process risk function fails to determine the induced profile. That inverse problem remains separate.

## Reproduce the checks

Run from the repository root with Python 3.10 or newer and assertions enabled. The checks use only the standard library and require no network access.

```sh
python verify.py
```

| Script under [checks](checks) | What is checked |
| --- | --- |
| [rook.py](checks/rook.py) | Exact inverse traces on all subsets of sizes 0 through 4 of both 16-vertex graphs |
| [extras.py](checks/extras.py) | Burnside counts through order 8 and the cycle-square identity by enumerating 2-factors for orders 5 through 16 |
| [folds.py](checks/folds.py) | Four correction coefficients by enumerating partitions, plus all 23 relevant signed coordinates on the 256-vertex pair |
| [check6.py](checks/check6.py) | Binary kernels of all 906,192 six-subsets of the 32 fibres and all 19 marked pairs |
| [witness6.py](checks/witness6.py) | Degrees, symmetry, zero diagonal and every common-neighbour count for three 1,024-vertex graphs |
| [crossing.py](checks/crossing.py) | Two exact opposite signs and a rational bracket for the risk crossing using the certificate and 156 graph types |

The general theorems are proved analytically. The finite checks do not certify the general proofs.

### Reading and regenerating the data

[grid6.json](checks/grid6.json) stores each row permutation as five-bit integers. Vertex $32x+u$ has fibre $x$ and internal coordinate $u$. Bit $j$ of a mask reverses the sign of the pair in `anchors[j]`, indexed from zero. The `vertices` field is search provenance and is ignored by the kernel checker.

- Mask 0 uses all positive signs.
- Mask 1 increases the six-clique count by 65,536 via equation (8).
- Mask 128 gives the crossing example in Section 8. The difference is mask 0 minus mask 128.

Use `adjacent(i, j, mask)` in [check6.py](checks/check6.py) for individual entries. To export three adjacency matrices into a new directory, run `python checks/witness6.py --export graphs`. Row $i$ is a hexadecimal integer whose bit $j$ indicates adjacency.

The optional search `python checks/make6.py` writes a new `candidate.json` in the working directory. It uses a fixed seed and a separate neighbourhood search. Python versions can differ in sampling behaviour. The verifier reads the committed table directly.

### Typesetting

Run `tectonic paper/profiles.tex` from the root. The vector illustration is included. Only regenerating it with `python paper/figure.py` requires ReportLab.

## Relation to prior work

[Eriksson, v2, Proposition 4.1 and Open Problem 7.1](https://airr.science/papers/ARR-2026-10P0H93CS38VEVKG/versions/v2/) gives the low-degree upper bound and realization at orders four and five. [Liao et al., Section 4.5](https://arxiv.org/abs/2610.20259) discuss subgraph counting reductions. The host family draws on [Wallis](https://doi.org/10.1017/S0004972700046244) and [Fon-Der-Flaass](https://www.mathnet.ru/eng/semr26). [Cameron and Stark](https://doi.org/10.37236/1647) randomize related affine designs. [Dbouk et al., Section 10](https://arxiv.org/abs/2612.24914) use the same binary adjacency rule with different data for pebble-game lower bounds. The contribution proposed here is the control of the actual count differences and their first nonzero order.
