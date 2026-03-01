# geodesic

**geodesic** selects a maximally diverse set of representative genomes per species for reference-based short-read mapping. The goal is a reference set that, taken together, captures the full nucleotide diversity of a species so that reads from any strain in the population can find a near-identical reference.

Each genome is mapped to a point on a high-dimensional unit sphere via an OPH + CountSketch embedding, such that angular distance between two points is a calibration-free proxy for genomic dissimilarity. Representatives are selected by Farthest Point Sampling — the greedy algorithm that places successive points as far as possible from all previously selected ones — which maximises coverage of the metric space with k reference points.

## Pages

| Page | Contents |
|------|----------|
| [Background and Motivation](Background-and-Motivation) | The pan-genome framing; tiling sequence space; the Thomson problem analogy |
| [Mathematical Foundations](Mathematical-Foundations) | Full derivations: OPH, CountSketch projection, geodesic distance, ANI chain, Farthest Point Sampling, auto-calibration |
| [Design Decisions](Design-Decisions) | Rationale for every tunable parameter: k=21, dim=256, m=10000, HNSW, DuckDB, n=2 fast path |
