# geodesic

**geodesic** selects a maximally diverse set of representative genomes per species for reference-based short-read mapping. The goal is a reference set that, taken together, captures the full nucleotide diversity of a species so that reads from any strain in the population can find a near-identical reference.

Each genome is mapped to a point on a high-dimensional unit sphere via OPH sketching and Nyström spectral embedding, such that angular distance between two points is a proxy for genomic dissimilarity. Representatives are selected by Farthest Point Sampling — the greedy algorithm that places successive points as far as possible from all previously selected ones — which maximises coverage of the metric space with the minimum number of reference genomes needed to meet the ANI threshold.

The FPS stopping threshold is derived directly from the taxon's k-NN graph: Kruskal's algorithm builds a minimum spanning tree of the non-outlier genomes; the longest MST edge is the minimum inter-strain scale at which the proximity graph becomes connected. This is inferred from the data rather than set by a fixed parameter. After representative selection, every non-representative genome is verified against its assigned representative by direct OPH sketch Jaccard comparison, providing an explicit sketch-space coverage guarantee independent of Nyström approximation error.

## Pages

| Page | Contents |
|------|----------|
| [Background and Motivation](Background-and-Motivation) | The pan-genome framing; tiling sequence space; the Thomson problem analogy |
| [Algorithm](ALGORITHM) | Full algorithm reference: OPH, Nyström spectral embedding, HNSW, Farthest Point Sampling, ANI chain, parameter choices |
| [Contamination Detection](Contamination) | NN-outlier flagging, k-mer diversity z-score, CheckM2 and GUNC integration |
