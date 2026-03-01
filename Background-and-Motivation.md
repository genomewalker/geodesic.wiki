# Background and Motivation

## The Wrong Framing: Dereplication as Compression

Genome dereplication tools were designed for a specific, legitimate problem: a sequence database containing thousands of nearly identical strains wastes storage, slows BLAST searches, and creates redundant metadata. dRep and Galah solve this by clustering genomes above a similarity threshold and retaining one genome per cluster. The result is a non-redundant set where no two genomes are more similar than the threshold to each other.

This is the right solution for database compression. It is the wrong solution for building reference panels for short-read mapping.

### How dRep Works

dRep operates in two stages. First, Mash sketches provide coarse pre-clustering at genome level. Within each pre-cluster, pairwise FastANI computes all-against-all Average Nucleotide Identity. dRep then applies complete-linkage clustering at the chosen ANI threshold (default 95%) and selects one genome per cluster, typically the one with the best quality score (CheckM completeness − 5 × contamination).

The time complexity is O(n²) within each Mash pre-cluster, which becomes the bottleneck for large species with hundreds or thousands of members. The design goal, expressed in the name itself, is *de*-*rep*lication: eliminating redundancy.

### How Galah Works

Galah uses skani instead of FastANI, which makes it substantially faster because skani uses sparse k-mer sketches and avoids alignment-fraction recomputation. The clustering strategy is greedy single-linkage: genomes are sorted by quality score, and each genome is absorbed into an existing cluster if its ANI to any cluster member exceeds the threshold. The time complexity is approximately O(n log n) with sketching, making Galah practical for hundreds of thousands of genomes.

Galah has the same fundamental design goal as dRep: minimise redundancy. The representative selected per cluster is the one with the highest quality score at the time it seeds the cluster.

### The Shared Weakness

Both tools answer the question: *which genomes are so similar that they can be collapsed into one?* They do not answer the question: *which genomes, taken together, cover the sequence space of this species?*

Consider a species spanning 93–99% ANI across its known members. At a 95% threshold, dRep and Galah may correctly identify all the clusters. But the representative of a large cluster may happen to sit at 96.5% ANI to most cluster members. Any read from a strain at 93% ANI relative to all representatives will map poorly or not at all.

The fundamental problem is that **minimising redundancy and maximising diversity are not the same objective**, and optimising one does not optimise the other.

## The Correct Framing: Tiling Sequence Space

A bacterial species does not have a single genome. It has a pan-genome: the union of all sequences present in any member of the species. Different strains carry different gene content, different alleles of shared genes, and different patterns of indels and substitutions. For short-read mapping to capture variant diversity, the reference set must *tile* the sequence space of the pan-genome at a resolution finer than the read length.

Concretely: if a sequenced sample contains a strain at 94% ANI to all representatives, short reads from that strain will on average share only ~94% of their k-mers with the best reference. At typical read lengths and mapping thresholds, many reads will be unmapped, and variant calling downstream will miss real variants.

The target is therefore not to eliminate all near-identical representatives, but to ensure that **every genome in the collection is within some distance threshold of at least one representative**. This is the k-center coverage problem in the metric space defined by (a proxy for) genomic dissimilarity.

### The Open Pan-Genome Complication

Species vary enormously in how open their pan-genomes are. *Escherichia coli* is the canonical example of an open pan-genome: two strains can differ by 30% or more of their gene content while sharing a 16S rRNA identity above 97%. A strict dereplication at 95% ANI collapses all *E. coli* into a small number of representatives, but those representatives may fail to capture the accessory genome variation that is clinically relevant (virulence factors, antibiotic resistance genes).

geodesic infers pan-genome openness from the coefficient of variation of genome sizes in the input set. A high CV signals an open pan-genome and drives the algorithm toward selecting more representatives with tighter spacing in sequence space.

## The Thomson Problem Analogy

The problem of placing k diverse reference genomes can be stated geometrically. Embed all genomes as points on a high-dimensional unit sphere S^(d-1), where the angular distance between two points corresponds to their genomic dissimilarity. Then select k points such that the minimum pairwise distance among the selected points is maximised.

This is identical in structure to the **Thomson problem**: given N unit charges constrained to the surface of a sphere, find the configuration that minimises total electrostatic potential energy. At equilibrium, charges are pushed apart as far as possible from each other — the configuration that maximises the minimum pairwise distance. For our purpose, the equilibrium configuration of k charges on S^(d-1) is the optimal diverse reference set.

The Thomson problem has no closed-form solution for general k and d. Farthest Point Sampling is a greedy 2-approximation to the k-center formulation: it guarantees that the maximum distance from any point to its nearest representative is at most twice the optimal value.

## What Led to the Sphere Approach

The practical motivation was scale. The GTDB release used for the original validation contains 5.2 million genome assemblies. Running all-against-all skani on even a moderately large species taxon (hundreds of genomes) is slow because it requires O(n²) comparisons in the worst case. Running pairwise ANI on the full dataset is not feasible.

MinHash sketches reduce the comparison cost substantially, but they still require explicit pairwise comparisons between candidates identified by LSH. The sphere approach eliminates pairwise comparisons entirely: each genome is sketched once, projected to a unit vector, and inserted into an HNSW index. Representative selection then operates on the precomputed embedding vectors using fast dot-product operations, with no external process invocations.

The key technical insight was that OPH signatures, processed through CountSketch, produce unit vectors whose dot product is an unbiased estimator of the Jaccard similarity between the underlying k-mer sets. Combined with the Mash formula relating Jaccard similarity to ANI, this gives a complete, calibration-free pipeline from raw genome sequence to a quantitative diversity score.
