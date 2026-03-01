# Comparison with Existing Tools

## Summary

| Property | dRep | Galah | geodesic |
|----------|------|-------|----------|
| Pre-clustering | Mash (bottom-s MinHash) | skani sketches | OPH + CountSketch |
| Pairwise similarity | FastANI (all-against-all in cluster) | skani (greedy single-linkage) | HNSW + OPH dot product (no skani) |
| Clustering | Complete-linkage | Greedy single-linkage | Farthest Point Sampling |
| Rep selection | Best quality per cluster | Seed of cluster | Most isolated + quality weighted |
| Complexity | O(n²) within Mash clusters | O(n log n) with sketching | O(n log n) embedding + O(k×n) FPS |
| Design goal | Minimise redundancy | Minimise redundancy | Maximise diversity |
| External processes | Mash + FastANI | skani | None (pure C++) |
| Read mapping coverage | Not optimised | Not optimised | Explicitly optimised |

---

## dRep

### Method

dRep operates in two stages.

**Stage 1 – Mash pre-clustering**: All input genomes are sketched using Mash (bottom-s MinHash, default s=1000, k=21). All-against-all Mash distances are computed. Genome pairs with Mash distance below a secondary threshold (default 0.1) are placed in the same pre-cluster.

**Stage 2 – FastANI secondary clustering**: Within each Mash pre-cluster, FastANI computes all pairwise ANI values (or bidirectional ANI for large clusters). Complete-linkage clustering at the ANI threshold (default 99.0% for secondary, 95.0% for primary) produces clusters. The genome with the highest CheckM quality score (completeness − 5 × contamination) is selected as the representative of each cluster.

### Time Complexity

Within a Mash pre-cluster of n' genomes, FastANI requires O(n'²) comparisons. For a species with 10,000 genomes that all land in one Mash pre-cluster (e.g., a highly clonal *Klebsiella pneumoniae* dataset), this is 50 million FastANI comparisons. In practice, dRep avoids some of these by using the secondary threshold to split further, but the worst case is quadratic.

### Design Goal

dRep was designed to build non-redundant reference databases from assembled genomes. The goal is to reduce storage and search time by eliminating near-identical genomes. It was not designed for read mapping reference panels.

### Weakness for Read Mapping

Complete-linkage clustering at 95% ANI means two genomes at 94.9% ANI become separate singletons (each is its own representative). Meanwhile, a dense cluster of 500 genomes spanning 97–99% ANI is represented by exactly one genome — typically the longest or highest-completeness one, which may or may not be the most diversity-representative.

Within the cluster, the selected representative may have ANI as low as 97% to some cluster members. Reads from a strain at 97% ANI to the representative will share approximately 97^21 ≈ 53% of their 21-mers with the reference — a significant fraction will fail to map at typical alignment thresholds.

Moreover, dRep makes no guarantee about coverage: there is no assertion that every genome in the input is within some bounded ANI of some representative. The coverage guarantee holds only at the cluster level (every genome is within the clustering threshold of its cluster's representative), and the threshold is a user-specified input, not derived from the data.

---

## Galah

### Method

Galah uses skani for rapid, sketch-based ANI estimation. The algorithm is greedy single-linkage:

1. Sort all genomes by quality score (descending).
2. Sketch each genome using skani's sparse k-mer approach.
3. For each genome in sorted order: if no existing representative has ANI ≥ threshold to this genome, designate this genome as a new representative. Otherwise, assign it to the nearest existing representative.

The sketching step uses skani's approximate sketches, which have lower memory and compute requirements than FastANI's fragment-based approach. The all-against-all comparison is accelerated by skani's pre-clustering (it does not literally compare all pairs; it uses an approximate nearest-neighbour step).

### Time Complexity

Galah's complexity is approximately O(n × log n) for the sorting step and O(n × k) for the representative assignment, where k is the number of representatives. In the worst case (many representatives), this approaches O(n²), but for typical dereplication at 95% ANI the number of representatives grows much slower than n.

### Design Goal

Galah is explicitly designed as a faster alternative to dRep for database compression. Its documentation states the goal as "cluster sequences that are representatives of a set of genome assemblies" — the same compression objective as dRep.

### Weakness for Read Mapping

Galah inherits dRep's fundamental issue: single-linkage greedy clustering aggressively coalesces genomes, but the representative (the seed of each cluster) is selected by quality, not by position in sequence space. The first genome in quality-sorted order that starts a new cluster becomes the representative of that cluster, regardless of whether it is central or peripheral in the cluster's sequence space.

For a cluster with 200 genomes spanning 93–99% ANI (relative to the seed), 150 genomes at 93–95% ANI to the seed will not be well mapped by reads aligned to that reference. Galah correctly identifies these as belonging to the cluster (within 95% ANI of the seed), but the single representative does not capture their diversity.

---

## geodesic

### Method

geodesic proceeds in four phases:

**Phase 1 – Embedding**: Each genome is sketched with OPH (m bins, k-mer size k, one pass over the FASTA). The OPH signature is projected to a unit vector of dimension d using CountSketch. All d-dimensional vectors are inserted into an HNSW index.

**Phase 2 – Isolation scoring**: For each genome, the mean angular distance to its k=10 nearest neighbours in the HNSW index is computed. This is the *isolation score*: a high score means the genome is in a sparse region of sequence space and is a better candidate for representation.

**Phase 3 – Farthest Point Sampling**: Genomes are selected as representatives iteratively. At each step, the genome maximising `distance_to_nearest_rep × quality × size_factor` is added. The process stops when no genome has distance > `diversity_threshold` to all current representatives.

**Phase 4 – Electrostatic coalescence**: Representatives that are closer than `min_rep_distance` to each other are merged by Union-Find. This handles fitness-function perturbations that placed two representatives very close together.

**Edge computation**: For each non-representative genome, a `SimilarityEdge` is computed to its nearest representative using the refined OPH Jaccard estimate for borderline pairs.

### Time Complexity

- Embedding: O(n × L / k) where L is genome length and k is k-mer size. Parallel across genomes.
- HNSW index construction: O(n × M × log n) where M is the HNSW degree parameter. In practice close to O(n log n).
- FPS: O(k_reps × n) where k_reps is the number of selected representatives. Each FPS step scans all n genomes once to update max similarities via SIMD dot products.
- Electrostatic coalescence: O(k_reps × log k_reps) using HNSW on the rep subset.

Total: O(n log n + k_reps × n). For typical species, k_reps << n, so this is approximately O(n log n).

### Design Goal

geodesic is designed to produce a *k-center cover* of the sequence space at a calibrated diversity threshold. The guarantee is:

```
For every genome i in the input, angular_distance(û_i, nearest_representative) < diversity_threshold
```

By the ANI chain, this translates to a lower bound on the ANI between every genome and its nearest representative. Every read from any genome in the collection will have a reference within the calibrated ANI distance.

### Advantages for Read Mapping

1. **Coverage guarantee**: The stopping criterion is a coverage bound, not a fixed number of representatives. The algorithm adds representatives until every genome is covered.

2. **Diversity maximisation**: Farthest Point Sampling is a 2-approximation to the minimum-k-center problem, meaning the selected representatives are provably well-spread across sequence space.

3. **No external processes**: The entire pipeline runs in pure C++ with no subprocess invocations (no skani, no FastANI, no Mash). This eliminates subprocess overhead and makes the tool portable.

4. **Calibration-free ANI formula**: The diversity threshold is derived from the data using the Mash formula. No empirical calibration against known genomes is required.

5. **Scalability**: The O(n log n) complexity and parallel SIMD implementation makes geodesic practical for large species (thousands of genomes) where dRep would require hours of all-against-all computation.

### Limitations

1. **Embedding approximation**: The OPH + CountSketch embedding is an approximation. The dot product estimates Jaccard, not ANI directly. The Mash model's assumptions (i.i.d. substitutions, equal genome sizes, no indels) are violated in practice, particularly below 90% ANI. geodesic's diversity guarantee is in embedding distance, which is a proxy for ANI, not ANI itself.

2. **No quality-based filtering**: geodesic does not exclude low-quality assemblies from being representatives unless CheckM2 scores are provided. Without quality scores, all genomes are treated as equally valid representatives.

3. **Closed pangenome bias**: For very clonal species (> 99.5% ANI between all members), the embedding collapses all genomes close together on the sphere, making the diversity threshold hard to calibrate. The high-resolution tier (k=31, d=512) partially addresses this.

4. **Not a replacement for all dereplication tasks**: If the goal is a non-redundant database for BLAST or taxonomic assignment, geodesic will produce too many representatives. It is specifically designed for read mapping reference panels.
