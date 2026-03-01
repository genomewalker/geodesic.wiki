# geodesic

**geodesic** selects a maximally diverse set of representative genomes per species for reference-based short-read mapping. It is the wrong tool if your goal is to build a compact, non-redundant database. It is the right tool if you want a reference panel that, taken together, captures the full nucleotide diversity of a species so that reads from any strain in the population can find a near-identical reference.

The core idea is that each genome is mapped to a point on a high-dimensional unit sphere via an OPH + CountSketch embedding, such that the angular distance between two points is a calibration-free proxy for their genomic dissimilarity. Representatives are then selected by Farthest Point Sampling — the greedy algorithm that places successive points as far as possible from all previously selected ones — which is a principled solution to the problem of maximising coverage of a metric space with k sensors.

## Pages

| Page | Contents |
|------|----------|
| [Background and Motivation](Background-and-Motivation) | Why dRep and Galah are wrong for this use case; the Thomson problem analogy; the pan-genome framing |
| [Mathematical Foundations](Mathematical-Foundations) | Full derivations of OPH, CountSketch projection, geodesic distance, the ANI chain, Farthest Point Sampling, and auto-calibration |
| [Comparison with Existing Tools](Comparison-with-Existing-Tools) | Side-by-side comparison of dRep, Galah, and geodesic on method, complexity, and design goal |
| [Design Decisions](Design-Decisions) | Rationale for every tunable parameter: k=21, dim=256, m=10000, HNSW, DuckDB, the fast path for n=2 |
