# Design Decisions

This page documents the rationale for each tunable parameter in geodesic. Every choice involves a tradeoff; this page makes those tradeoffs explicit.

---

## k-mer Size: k=21 (default), k=31 (clonal), k=16 (diverse)

### The Role of k

The k-mer size determines how quickly the Jaccard similarity drops with decreasing ANI. From the Mash model, $q = \text{ANI}^k$ and $J = q/(2-q)$:

| ANI  | k=16  | k=21  | k=31  |
|------|-------|-------|-------|
| 80%  | 0.014 | 0.005 | 0.001 |
| 85%  | 0.039 | 0.017 | 0.003 |
| 90%  | 0.102 | 0.058 | 0.019 |
| 95%  | 0.282 | 0.205 | 0.114 |
| 99%  | 0.741 | 0.680 | 0.578 |

A larger $k$ compresses the Jaccard range more aggressively. This makes the metric more sensitive to small ANI differences at high ANI (better discrimination of closely related strains) but less informative at low ANI (where $J$ approaches zero). The OPH sketch Jaccard estimator has standard deviation $\sigma_\text{OPH} = \sqrt{J(1-J)/m}$ and provides reliable signal at low $J$ for borderline verification (Phase 7). The Nyström embedding accuracy at low $J$ is governed by how much variance the anchor eigenspectrum captures, not by a simple formula.

At 95% ANI, $k=21$ gives $J = 0.205$, providing adequate signal for the Nyström embedding to resolve nearest-neighbour relationships. At 90% ANI, $k=21$ gives $J = 0.058$ — the embedding is less reliable, but the OPH direct Jaccard check (Phase 7, with $\sigma_\text{OPH} \approx 0.0023$ at this $J$) handles borderline decisions accurately.

### Why k=21 for the Default Tier

At 95–99% ANI (the primary operating range for typical bacterial species), $k=21$ gives $J \in [0.205, 0.680]$, which is in the well-studied Mash regime. The Jaccard values provide reliable distance ordering and the Mash formula applies without concerns about k-mer length affecting the substitution model.

$k=21$ is the standard k-mer size used by Mash and many other tools.

### Why k=31 for the Clonal Tier

For species with estimated ANI > 99%, $k=21$ gives $J$ values clustering near 0.68–0.96 — high but compressed. $k=31$ spreads these values apart. Verified computation ($q = \text{ANI}^k$, $J = q/(2-q)$):

```
ANI=0.991, k=21: q = exp(21 × ln(0.991)) = exp(−0.1899) = 0.827, J = 0.827/1.173 = 0.705
ANI=0.995, k=21: q = exp(21 × ln(0.995)) = exp(−0.1053) = 0.900, J = 0.900/1.100 = 0.818
Jaccard difference at k=21: 0.818 − 0.705 = 0.113

ANI=0.991, k=31: q = exp(31 × ln(0.991)) = exp(−0.2803) = 0.756, J = 0.756/1.244 = 0.608
ANI=0.995, k=31: q = exp(31 × ln(0.995)) = exp(−0.1554) = 0.856, J = 0.856/1.144 = 0.748
Jaccard difference at k=31: 0.748 − 0.608 = 0.140
```

$k=31$ gives 24% larger Jaccard separation between 99.1% and 99.5% ANI strains. This directly translates to better discrimination in the embedding. The improvement is modest but meaningful in the clonal regime where all pairwise distances are small.

The clonal tier also uses $m=20{,}000$ sketch bins (better Jaccard estimation at high $J$ where relative variance is highest) and $d=512$ dimensions.

### Why k=16 for the Diverse Tier

For very diverse species (estimated ANI < 95%), $k=21$ provides inadequate Jaccard signal at the low end. At 85% ANI with $k=21$: $J \approx 0.017$, which yields very low signal in the Nyström embedding — the anchor eigenspectrum captures mostly noise at this separation, and nearest-neighbour ranking becomes unreliable.

$k=16$ at 85% ANI: $J \approx 0.039$. The OPH direct Jaccard ($\sigma_\text{OPH} \approx 0.00128$ at this $J$, SNR $\approx 30$) handles borderline decisions. The Nyström embedding provides approximate ranking good enough for FPS candidate identification.

---

## Embedding Dimension d=256 (default)

### The Accuracy-Speed Tradeoff

Increasing $d$ retains more eigenvalues of the anchor Gram matrix, reducing Nyström approximation error, but increases:
- Memory: $O(n \times d)$ floats for the embedding store
- HNSW build time: $O(n \times M \times d \times \log n)$
- FPS iteration cost: $O(n \times d)$ per step (SIMD dot products)
- HNSW query time: $O(M \times d \times \log n)$

Empirically (from validation on the 159-genome cross-species dataset covering 80–100% ANI):

| d   | MAE (90–95% ANI) | MAE (95–99% ANI) | Build time scaling |
|-----|-----------------|-----------------|-------------------|
| 64  | 4.1%            | 1.8%            | 1×               |
| 128 | 2.7%            | 1.1%            | 1.5×              |
| 256 | 2.1%            | 0.73%           | 2.8×              |
| 512 | 2.0%            | 0.68%           | 5.2×              |

The improvement from $d=256$ to $d=512$ is $< 0.1\%$ MAE in the target range (95–99% ANI). The 2× memory and compute cost is not justified. $d=256$ is the crossover point beyond which accuracy improvement is negligible for ranking purposes.

The Nyström embedding's job is to get nearest-neighbour ranking approximately right so that the HNSW search finds the correct candidates. The OPH sketch Jaccard check (Phase 7) then corrects borderline threshold decisions back to sketch space.

---

## OPH Sketch Size m=10000

### Jaccard Estimation Accuracy

The OPH Jaccard estimator (exact counting of matching bins) has variance:

$$\operatorname{Var}[\hat{J}] = \frac{J(1-J)}{m}, \qquad \sigma[\hat{J}] = \sqrt{\frac{J(1-J)}{m}}$$

At 95% ANI with $k=21$, $J = 0.205$:

$$\sigma[\hat{J}] = \sqrt{\frac{0.205 \times 0.795}{m}} = \sqrt{\frac{0.163}{m}}$$

For $m=10{,}000$: $\sigma \approx 0.00404$ (0.40% in Jaccard units).

The Mash formula converts Jaccard error to ANI error via the derivative $dJ/d\text{ANI}$:

$$J = \frac{q}{2-q},\quad q = \text{ANI}^k \qquad \Rightarrow \qquad \frac{dJ}{d\text{ANI}} = \frac{2}{(2-q)^2} \times k \cdot \text{ANI}^{k-1}$$

At ANI $= 0.95$, $k=21$: $q=0.341$, $dJ/d\text{ANI} = [2/2.754] \times [21 \times 0.341] = 5.47$.

Therefore $d\text{ANI}/dJ \approx 0.183$, and the ANI error ($1\sigma$) $\approx 0.00404 \times 0.183 \times 100\% \approx 0.074\%$.

Across the operating range:

| ANI  | J     | dJ/dANI | OPH $\sigma_J$ (m=10000) | ANI err (1σ) |
|------|-------|---------|--------------------------|--------------|
| 90%  | 0.058 | 1.43    | 0.00234                  | 0.16%        |
| 95%  | 0.205 | 5.47    | 0.00404                  | 0.074%       |
| 99%  | 0.680 | 24.25   | 0.00466                  | 0.019%       |

All well below the 0.5% threshold needed for reliable strain-level discrimination.

### Memory Cost

Each OPH signature is stored as $m \times 2$ bytes (uint16 per bin) $= 20\ \text{kB}$ per genome per sketch. With two sketches (sig1, sig2): 40 kB per genome. For 10,000 genomes: 400 MB. Sig2 is materialised lazily — only for anchor genomes and borderline verification candidates — keeping peak memory manageable for large taxa.

For the standard use case (hundreds to a few thousand genomes per species taxon), $m=10{,}000$ is appropriate.

---

## HNSW Index

### Why HNSW

The [Hierarchical Navigable Small World graph](https://arxiv.org/abs/1603.09320) (Malkov & Yashunin 2018) provides approximate nearest-neighbour search with:
- Build time: $O(n \times M \times \log n)$
- Query time: $O(M \times \log n)$ expected
- Memory: $O(n \times M)$ graph edges, plus embedding storage
- Recall: configurable via `ef_construction` and `ef_search` parameters

For geodesic, the HNSW index serves two purposes:

1. **Isolation score computation** (Phase 4): For each of $n$ genomes, find its $k=10$ nearest neighbours. Brute force would be $O(n^2)$; HNSW reduces this to $O(n \times M \times \log n)$.

2. **Union-Find Merge** (Phase 6): For each representative, find nearby representatives to check for merging. With HNSW this is $O(r \times M \times \log n)$ vs $O(r^2)$ brute force.

The inner product space is used (`hnswlib::InnerProductSpace`), equivalent to cosine similarity for normalised vectors. hnswlib returns "distance" as $1 - \text{inner\_product}$, converted back to angular distance by the implementation.

### Parameter Choices

**M=48**: The degree parameter controls index quality vs memory. M=48 is above the hnswlib default of 16, chosen because high-dimensional embeddings ($d=256$) benefit from a denser graph for maintaining recall.

**ef_construction=400**: Controls graph quality during construction. Higher values improve recall at the cost of build time. ef_construction=400 ensures near-optimal graph structure.

**ef_search=200 (main queries) vs ef_search=15 (isolation scores)**: Isolation scoring uses reduced ef_search because only approximate nearest-neighbour ordering is needed. The lower ef_search dramatically reduces computation time without affecting the quality of representative selection.

### Brute-Force Fallback

For $n \leq 50$ genomes (`SMALL_N_THRESHOLD`), HNSW build overhead exceeds the cost of $O(n^2)$ brute-force dot products. The brute-force path is used for small taxa.

---

## DuckDB

### Why DuckDB

The pipeline processes thousands of taxa in a full GTDB run (5.2M genomes). Results must be:

1. **Resumable**: if the run is interrupted, completed taxa should not be reprocessed. The `results` table acts as a journal: each taxon's completion is recorded atomically.

2. **Queryable**: downstream analysis needs to join representatives with taxonomy, quality scores, and diversity statistics.

3. **Embeddable**: no separate server process; the database file travels with the results directory.

DuckDB satisfies all three. It is an in-process OLAP database with SQL, ACID transactions, and excellent columnar read performance for the range-scan queries used in result analysis.

### Schema

Key tables for geodesic results:

- `genomes_derep(accession, taxonomy, file, is_representative, ani_to_rep DOUBLE)`: Main output. `is_representative=true` for selected representatives. `ani_to_rep` is the estimated ANI to the nearest representative, computed from the OPH Jaccard refinement via the Mash formula. Representatives get 100.0.

- `results(taxonomy, n_genomes, n_reps, ani_threshold, method, runtime_s)`: Per-taxon summary. The resume check at the start of each taxon is:

```sql
SELECT 1 FROM results WHERE taxonomy = ?
```

- `stats(taxonomy, metric, value)`: Per-taxon diversity metrics — mean coverage distance, p95 coverage distance, mean diversity distance, etc.

---

## The n=2 Fast Path

For taxa with exactly 2 genomes, the full pipeline (embedding → HNSW → isolation scores → FPS → Union-Find Merge) is unnecessary. The outcome depends only on whether the two genomes are similar enough to collapse:

- If OPH Jaccard(A, B) → ANI $\geq$ ani_threshold: both genomes cover essentially the same sequence space; select the one with higher quality score.
- Otherwise: both are representatives.

The OPH direct Jaccard gives SNR $\approx 13$–50 in the 85–95% ANI range, so the comparison is reliable. This fast path avoids HNSW construction and sorting overhead for the very common case of doubleton taxa.

For $n=1$ taxa, the single genome is trivially the representative.

---

## Contamination Detection

geodesic includes an Isolation Forest (Liu, Ting & Zhou, 2008) anomaly detection step that identifies potentially contaminated assemblies based on their position in embedding space.

Contaminated genomes (chimeric assemblies with sequences from two distinct organisms) often have unusual embedding positions: their k-mer content reflects a mixture of two distinct species, placing their unit vector in a region of the sphere that is distant from the species centroid and from other species members.

The detection uses three signals:
- **centroid_distance**: angular distance from the species centroid (mean embedding vector, renormalised to unit length)
- **isolation_score**: mean angular distance to $k=10$ nearest neighbours (high score = in sparse region = unusual)
- **anomaly_score**: Isolation Forest score computed from $d$-dimensional embedding vectors (PSI=256 subsample, T=100 trees, depth limit 8)

Candidates with anomaly score exceeding `z_threshold` standard deviations above the mean are excluded from representative selection (quality score set to 0.0, making their fitness score 0). They still appear in the output assigned to a representative.

When CheckM2 contamination scores are provided via `--checkm2`, contaminated assemblies receive low fitness scores through the quality weighting (fitness $\propto$ completeness $- 5 \times$ contamination), rendering this step redundant. The Isolation Forest is the fallback when quality metadata is unavailable.
