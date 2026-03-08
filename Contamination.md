# Contamination Detection

geodesic identifies potentially contaminated and chimeric assemblies before representative selection. Contaminated genomes receive a fitness score of zero, excluding them from being chosen as representatives while still assigning them to the nearest representative in the output.

---

## Why This Matters

A contaminated assembly (chimeric sequences from two distinct organisms) has a k-mer composition reflecting both parents. Its embedding vector lands in an anomalous region of the sphere — distant from the species centroid and from other members of the taxon. If selected as a representative, it would anchor reads from neither parent organism reliably.

---

## Detection Signals

Six per-genome signals are computed and stored in the `contamination_candidates` table:

| Signal | Description |
|--------|-------------|
| `isolation_score` | Mean angular distance to the $k=10$ nearest neighbours in embedding space (high = isolated = anomalous) |
| `centroid_distance` | Angular distance from the species centroid (mean embedding vector, renormalised to unit length) |
| `genome_size_zscore` | Z-score of genome size relative to the taxon distribution |
| `kmer_div_zscore` | K-mer diversity z-score: occupied OPH bins per kbp relative to the taxon mean. Informational; see below. |
| `anomaly_score` | Currently equal to `isolation_score`; field reserved for future composite scoring |
| `nn_outlier` | Boolean flag: `isolation_score` exceeds the taxon threshold (primary exclusion criterion) |

---

## Flagging Criterion

A genome is excluded from representative selection when `nn_outlier = TRUE`. The threshold is derived from the taxon's isolation score distribution:

$$
\text{threshold} = \mu_\text{iso} + z \cdot \sigma_\text{iso}
$$

where $\mu_\text{iso}$ and $\sigma_\text{iso}$ are the taxon mean and standard deviation of `isolation_score` across all genomes, and $z$ is the z-score threshold (default 2.0, configurable via `--z-threshold`).

Genomes with `isolation_score > threshold` have anomalously large mean distance to their nearest neighbours in embedding space — the primary signal of taxonomic misassignment or cross-species contamination. Their fitness is set to zero: they cannot be selected as representatives but remain in the output assigned to their nearest representative.

---

## K-mer Diversity Z-score

The `kmer_div_zscore` is a population-aware signal intended to detect chimeric assemblies. A chimeric assembly (two organisms stitched together) contains k-mers from both genomes, resulting in more occupied OPH bins per kilobase than any single-organism genome in the taxon.

For each genome $G_i$:

$$
\text{kmer\_div}_i = \frac{n_{\text{real},i}}{\text{genome\_size}_i / 1000}
$$

The z-score relative to the taxon distribution:

$$
\text{kmer\_div\_zscore}_i = \frac{\text{kmer\_div}_i - \mu_\text{kmer\_div}}{\sigma_\text{kmer\_div}}
$$

This signal is computed and stored for analysis. It is not currently used as a flagging criterion.

---

## CheckM2 Integration

When CheckM2 quality estimates are available (`--checkm2`), contamination enters directly through the fitness function:

$$
\text{quality} = \text{completeness} - 5 \times \text{contamination}
$$

$$
\text{fitness}(G_i) = \text{dist}(G_i) \cdot \frac{\text{quality}_i}{100} \cdot \sqrt{\frac{\text{size}_i}{\text{median\_size}}}
$$

A genome with 10% CheckM2 contamination loses 50 quality points. This typically suppresses contaminated genomes without fully excluding them — they remain in the candidate pool but rank far below clean assemblies. The embedding-based `nn_outlier` flag is the fallback when CheckM2 scores are unavailable.

---

## GUNC Integration

[GUNC](https://doi.org/10.1186/s13059-021-02393-0) (Orakov et al. 2021) detects chimeric assemblies using phylogenetically diverse marker genes. A genome is chimeric if its marker genes span multiple clades inconsistently. GUNC is more reliable than k-mer-based approaches for subtle contamination.

Pass GUNC output with `--gunc-scores gunc_output.tsv`. Genomes with `pass.GUNC = False` are excluded from representative selection.

---

## Output

The `_contamination.tsv` file contains all flagged candidates with columns:

```
taxonomy  accession  nn_outlier  isolation_score  kmer_div_zscore  genome_size_zscore  centroid_distance  anomaly_score  genome_length_bp  n_contigs
```

All genomes still appear in `_derep_genomes.tsv` assigned to their nearest representative — contamination detection only affects selection eligibility, not assignment.
