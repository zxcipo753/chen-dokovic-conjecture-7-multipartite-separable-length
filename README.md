# The critical length of multipartite complex separable states

Qian Peng and Peiwei Wu  
v1.0.0 · December 30, 2026 · [Repository](https://github.com/zxcipo753/chen-dokovic-conjecture-7-multipartite-separable-length)

## Result

For complex local dimensions $d_1,\ldots,d_k$ with $k\ge 2$ and every $d_i\ge 2$, set

$$
D=\prod_i d_i,\qquad s=1+2\sum_i(d_i-1),\qquad
r=\left\lceil\frac{D^2}{s}\right\rceil .
$$

Convex combinations of at most $m$ pure product states have nonempty interior in the real affine space of trace-one Hermitian matrices exactly when $m\ge r$. This resolves Conjecture 7 in the manuscript numbering of Chen and Đoković, [Length filtration of the separable states](https://doi.org/10.1098/rspa.2016.0350) (2016). The critical length is a dimension threshold. The maximum length of an individual state is a separate question.

## Reading the proof

The article in [main.tex](main.tex) includes its bibliography. Two LaTeX passes resolve the internal references.

| Sections | Argument |
| --- | --- |
| 1–2 | Pass from the positive cone to the doubled Segre variety and establish the dimension and first variation lemmas. |
| 3 | Bound the families of forms of low rank on a source relation space. Equations (1)–(5) lead to one simultaneous choice of velocities. |
| 4–5 | Prove the smaller tangent independence estimates and treat every list whose second largest physical dimension is at least three. The pair $(6,7)$ uses seven groups of eleven. |
| 6 | Treat the lists with all but possibly one dimension equal to two. The final argument covers $(2,2,L)$ for all $L\ge 17$. |
| 7 | Specify the finite ranks and conclude the proof. |

## Reproduction

Run the following command from the directory containing [verify.py](verify.py). The program uses Python 3.9 or later and the standard library. It needs no input files, network access or external packages.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

A successful run exits with status 0, writes the checks to standard output and leaves standard error empty. The final line reads

```text
Passed all 14 direct certificates at both primes and all 4 lifts modulo 127.
```

The finite inequalities are evaluated with integers. The program checks that their combined list of direct cases matches the manuscript. For each physical format it builds the full doubled tangent matrix twice, with separate point sets and different orders of the factors. Column elimination modulo 1009 and row elimination modulo 127 both give rank $D^2$. A nonzero minor modulo a prime is nonzero over the rationals. The fixed seeds specify the witnesses.

| Direct certificates | Physical dimensions |
| --- | --- |
| Eight bipartite | $(3,4)$, $(3,6)$, $(3,7)$, $(3,8)$, $(3,9)$, $(3,10)$, $(4,5)$, $(4,6)$ |
| Four tripartite | $(2,2,2)$, $(2,2,5)$, $(2,2,6)$, $(2,2,7)$ |
| Two four-party | $(2,2,2,2)$, $(2,2,2,3)$ |

The four inductive lifts independently test the first-order map from the source relations to the missing directions. The table gives its dimensions and rank over $\mathbb{F}_{127}$.

| Physical dimensions | Source | Target | Rank |
| --- | ---: | ---: | ---: |
| $(5,5)$ | 16 | 12 | 12 |
| $(5,7)$ | 24 | 10 | 10 |
| $(5,9)$ | 16 | 16 | 16 |
| $(2,2,17)$ | 50 | 49 | 49 |

Additional checks cover Hermitian derivatives, flattening gradients, a perturbed split and the arithmetic of the two elimination methods. The unbounded families are proved in the paper. The program verifies the finite calculations only.

## Integrity and citation

[SHA256SUMS.txt](SHA256SUMS.txt) records the SHA-256 digest of each of the other five release files, including the hidden Zenodo metadata. From the same directory run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

[CITATION.cff](CITATION.cff) gives the preferred article citation and the software release metadata. [.zenodo.json](.zenodo.json) describes the preprint deposit. The manuscript and verifier are distributed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
