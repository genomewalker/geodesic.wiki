# Contamination Detection

geodesic identifies potentially contaminated and chimeric assemblies before representative selection. Contaminated genomes receive a fitness score of zero, excluding them from being chosen as representatives while still assigning them to the nearest representative in the output.

---

## Why This Matters

A contaminated assembly (chimeric sequences from two distinct organisms) has a k-mer composition reflecting both parents. Its embedding vector lands in an anomalous region of the sphere — distant from the species centroid and from other members of the taxon. If selected as a representative, it would anchor reads from neither parent organism reliably.

---

## Detection Signals

Five per-genome signals are computed and stored in the `contamination_candidates` table:

| Signal | Description |
|--------|-------------|
| `centroid_distance` | Angular distance from the species centroid (mean embedding vector, renormalised to unit length) |
| `isolation_score` | Mean angular distance to the $k=10$ nearest neighbours in embedding space (high = isolated = anomalous) |
| `genome_size_zscore` | Z-score of genome size relative to the taxon distribution |
| `chimera_score` | K-mer diversity z-score: occupied OPH bins per kbp ($n_\text{real}/\text{kbp}$) relative to the taxon mean. A chimeric assembly has k-mers from two organisms, giving anomalously high k-mer diversity per base. |
| `anomaly_score` | Isolation Forest score combining all signals (see below) |

A boolean `nn_outlier` flag marks genomes whose `isolation_score` exceeds a threshold derived from the taxon NN distance distribution.

---

## Isolation Forest Scoring

The anomaly score is computed by an [Isolation Forest](https://doi.org/10.1109/ICDM.2008.17) (Liu, Ting & Zhou 2008) fitted to the $d$-dimensional embedding vectors of all genomes in the taxon. Parameters: subsample size $\Psi = 256$, $T = 100$ trees, depth limit 8.

Isolation Forest isolates anomalies by randomly partitioning the embedding space: anomalous points (outliers) require fewer splits to isolate than normal points. The score is normalised to $[0, 1]$; higher scores indicate greater anomaly.

Genomes with `anomaly_score` exceeding `z_threshold` standard deviations above the taxon mean are flagged as contamination candidates and excluded from representative selection (fitness set to 0).

---

## Chimera Score: K-mer Diversity Z-score

The chimera score is a population-aware signal. A chimeric assembly (two organisms stitched together) contains k-mers from both genomes, resulting in more occupied OPH bins per kilobase than any single-organism genome in the taxon.

For each genome $G_i$:

$$
\text{kmer\_div}_i = \frac{n_{\text{real},i}}{\text{genome\_size}_i / 1000}
$$

The z-score relative to the taxon distribution:

$$
\text{chimera\_score}_i = \frac{\text{kmer\_div}_i - \mu_\text{kmer\_div}}{\sigma_\text{kmer\_div}}
$$

A genome with `chimera_score` $> 3$ is flagged as a chimera candidate regardless of its isolation score. This catches chimeric assemblies that happen to be embedded near the centroid (e.g., mixtures of closely related organisms).

---

## CheckM2 Integration

When CheckM2 quality estimates are available (`--checkm2`), contamination enters directly through the fitness function:

$$
\text{quality} = \text{completeness} - 5 \times \text{contamination}
$$

$$
\text{fitness}(G_i) = \text{dist}(G_i) \cdot \frac{\text{quality}_i}{100} \cdot \sqrt{\frac{\text{size}_i}{\text{median\_size}}}
$$

A genome with 10% CheckM2 contamination loses 50 quality points. This typically suppresses contaminated genomes without fully excluding them — they remain in the candidate pool but rank far below clean assemblies. The embedding-based Isolation Forest is the fallback when CheckM2 scores are unavailable.

---

## GUNC Integration

[GUNC](https://doi.org/10.1186/s13059-021-02393-0) (Orakov et al. 2021) detects chimeric assemblies using phylogenetically diverse marker genes. A genome is chimeric if its marker genes span multiple clades inconsistently. GUNC is more reliable than k-mer-based approaches for subtle contamination.

Pass GUNC output with `--gunc-scores gunc_output.tsv`. Genomes with `pass.GUNC = False` are excluded from representative selection.

---

## Output

The `_contamination.tsv` file contains all flagged candidates with columns:

```
taxonomy  accession  nn_outlier  isolation_score  chimera_score  genome_size_zscore  centroid_distance  anomaly_score
```

All genomes still appear in `_derep_genomes.tsv` assigned to their nearest representative — contamination detection only affects selection eligibility, not assignment.
