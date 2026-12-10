# Intersecting levels of hereditary families below three times the rank

**Peiwei Wu and Qian Peng** · December 11, 2026

**Version DOI** · [10.5281/zenodo.25061465](https://doi.org/10.5281/zenodo.25061465)

[Manuscript (PDF)](hereditary_ekr_below_three_r.pdf) · [LaTeX source](hereditary_ekr_below_three_r.tex)

Let $\mu$ be the smallest facet size of a finite hereditary family. If $\mu\ge\lceil449r/160\rceil$, every maximum-weight intersecting subfamily of the admitted levels is a full maximum star. The weights may be arbitrary positive constants on the ranks, and $r$ is the highest admitted rank. The theorem gives one fractional centre for the rank counts of each intersecting selection, and applies directly to independent sets of graphs.

At rank four the strict uniform and weighted conclusions hold for $\mu\ge9$. The covering-number-four branch uses the reported estimate $m(4)\le64$. Lin, Frankl and Wu state it in (1.4). Frankl, Wang, Yang and Zhang cite its underlying proof as forthcoming. Bounds of 76 at nine and 74 at eight would suffice. At $\mu=8$ a strict uniform violation must have covering number three and satisfy $75\le\Delta_4<|\mathcal I|\le235$. One may take every facet to have size eight on at most 141 labels. This finite range remains open. [Lin–Frankl–Wu](https://arxiv.org/html/2606.01817v1) · [Frankl–Wang–Yang–Zhang](https://arxiv.org/abs/2610.37315)

The fixed-rank projective bound uses one distribution for the given rank. The shadow bound concerns dimensions. The mixed-rank bound uses one distribution on a nonempty ground for all $1\le k\le R$ on sets of size at least $R+k$. Projective packing equals the largest star in the dominated-vertex graph class when $|O|\ge2r$ and $\mu(G)\ge2r-1$. At $\mu\ge2r$ the paper gives exact theta bounds for block-graph compatibility complexes, a single conflict clique with isolated vertices, and bipartite facet-intersection graphs with overlaps smaller than $r$.

## Reproducing the computations

The 23 standalone programs require Python 3.8 or later and its standard library. Each reconstructs its finite inputs or contains its own exact certificate. No network connection or optimizer is required. Run the suite from the extracted directory with either command.

~~~sh
python3 -I -B verify_all.py
python3 -O verify_all.py
~~~

The runner checks its explicit manifest and starts a fresh isolated interpreter for each program, propagating optimization. A failed check raises an exception and gives a nonzero exit status. Individual programs can also be run directly. The main scalar check covers ranks 3 through 1,999 and proves the bound for every higher rank using rational interval estimates. Its smallest finite separation exceeds $47/10000$ at rank 1,982. The analytic parts of the argument, including the passage from exchanges to scalar inequalities, the exterior trace allocation and the theta identities, are proved in the manuscript.

| Program in [verifiers](verifiers/) | What it checks |
| --- | --- |
| verify_weighted_constant.py | Two-deletion estimate at 449/160, all component ranks, the finite minimum and the infinite tail |
| verify_two_limit.py | Limiting scalar feasibility at 14/5 and the one-deletion comparison at 45/16 |
| verify_uniform.py, verify_mixed.py, verify_two_deletions.py | Intermediate uniform and mixed bounds at 20/7 and 45/16 |
| verify_rank_four_weights.py, verify_cover.py | Mixed-rank two-cover inequalities, triple counts, and the earlier Fano count at ten |
| verify_six_core.py, verify_seven_core.py | All 26 six-label duals and all 1,208 seven-label duals, including orbit coverage |
| verify_triple_kernels.py, verify_residual.py | Triple coverings, 25 kernel types, 33 conflict systems and the two exceptional systems |
| verify_hosting.py, verify_spanned.py | Nine-point hosts, the heavy hitting pair, and simplex equality at eight |
| verify_small_endpoint.py, verify_endpoint_absorption.py | Small ambient stars, partitions, and absorption counts |
| verify_five_defects.py, verify_endpoint_rows.py | All 32,719 five-defect profiles, the 235-member cutoff and 141-label reduction |
| verify_endpoint_cut.py, verify_endpoint_cutoff.py | Independent, coarser cutoffs from incidence profiles and the two exclusive rows |
| verify_cross_triples.py | Finite triple-transversal census and disjoint matchings used at eight |
| verify_flag.py, verify_flag_extensions.py, verify_flow.py | Finite Gram, shadow and shift calculations, parity and adaptive-weight examples |

The default triple census proves the sum bound used in the paper. The optional argument `--matching-two` also checks the sharper balanced-rectangle bound for the matching-two case. The external 352-label nonflag theta certificate belongs to a distinct paper. Its full certificate and code are available with that publication. [Spectral star bounds on uniform levels of hereditary families](https://doi.org/10.5281/zenodo.25054862)

### Selector Gram computation

For this supplementary computation the two selector neighbourhoods have sizes $0<b<n$ and $0<m<v$. Their integer multiplicities are positive. For every occupied row the old part $F$ has size $s$, and the tag part $T$ has size $0<k<v$. Write $D_jp=(p_i-p_{i'})_{1\le i<i'\le j}$ and $\rho=(v-k)/k$. With scale $K>0$, take $y=s$ on low rows and $y=(n-s)/\rho$ on majority rows, and set $z=y-s/2$ for $s<n$, $z=0$ at $s=n$. In an old middle layer orient complementary halves using one distinguished label. The regular incidence counts give each half the same multiplicity.

The Gram vector of the row is $x\oplus(u\otimes q_T)$, where $x=(K D_n1_F,Ks+z/K)$, $u=(y,z/K)$, and $q_T=D_v1_T/k$. The identity $\langle D_jp,D_jq\rangle=j\langle p,q\rangle-(\sum_i p_i)(\sum_i q_i)$ gives the sign calculation in the selector program. The program checks the sign on 69 interior instances; the paper's exact theta classes have separate analytic proofs. [Incidence-difference construction](https://doi.org/10.5281/zenodo.25054862)

## Authors and licensing

- Peiwei Wu · [ORCID](https://orcid.org/0009-0008-3096-1669)
- Qian Peng, corresponding author · qianpeng@student.unimelb.edu.au · [ORCID](https://orcid.org/0009-0009-2486-2485)

The manuscript is licensed under CC BY 4.0 and the verification software under the MIT License. [License terms](LICENSE)
