# Background and Motivation

## The Problem: Tiling Sequence Space

A bacterial species does not have a single genome. It has a pan-genome: the union of all sequences present in any member of the species. Different strains carry different gene content, different alleles of shared genes, and different patterns of indels and substitutions. For short-read mapping to capture variant diversity, the reference set must *tile* the sequence space of the pan-genome at a resolution finer than the read length.

Concretely: if a sequenced sample contains a strain at 94% ANI to all references, short reads from that strain will on average share only ~94% of their k-mers with the best reference. At typical read lengths and mapping thresholds, many reads will fail to map, and variant calling downstream will miss real variants.

The target is therefore to ensure that **every genome in the collection is within some distance threshold of at least one representative**. This is the k-center coverage problem in the metric space defined by genomic dissimilarity.

## Pan-Genome Openness

Species vary enormously in pan-genome openness. *Escherichia coli* is the canonical example: two strains can differ by 30% or more of their gene content while sharing a 16S rRNA identity above 97%. Accessory genome variation — virulence factors, antibiotic resistance genes, mobile elements — is clinically relevant but invisible to nucleotide-identity-only approaches.

geodesic infers pan-genome openness from the coefficient of variation of genome sizes in the input set. A high CV signals an open pan-genome and drives the algorithm toward selecting more representatives with tighter spacing in sequence space.

## The Thomson Problem Analogy

The problem of placing $k$ diverse reference genomes can be stated geometrically. Embed all genomes as points on a high-dimensional unit sphere $S^{d-1}$, where the angular distance between two points corresponds to their genomic dissimilarity. Then select $k$ points such that the minimum pairwise distance among the selected points is maximised.

This is identical in structure to the **Thomson problem**: given $N$ unit charges constrained to the surface of a sphere, find the configuration that minimises total electrostatic potential energy. At equilibrium, charges are pushed as far apart as possible — the configuration that maximises the minimum pairwise distance. For our purpose, the equilibrium configuration of $k$ charges on $S^{d-1}$ is the optimal diverse reference set.

The Thomson problem has no closed-form solution for general $k$ and $d$. Farthest Point Sampling is a greedy 2-approximation to the k-center formulation: it guarantees that the maximum distance from any point to its nearest representative is at most twice the optimal value.

## What Led to the Sphere Approach

The practical motivation was scale. The GTDB r220 release contains 5.2 million genome assemblies across 130,000 species-level taxa. Any approach requiring explicit pairwise comparisons within large taxa becomes a bottleneck: for a species with $n = 100{,}000$ members, $O(n^2)$ comparisons are infeasible.

The sphere approach eliminates pairwise comparisons entirely: each genome is sketched once, projected to a unit vector via Nyström spectral embedding, and inserted into an HNSW index. Representative selection then operates on precomputed embedding vectors using fast dot-product operations, with no external process invocations except for borderline ANI verification on pairs close to the threshold.

The key technical insight was that OPH signatures encode k-mer set structure in a form amenable to Nyström spectral embedding: the anchor Gram matrix is built from dual-sketch averaged Jaccard similarities, and non-anchor genomes are projected into the same spectral basis at linear cost. Combined with the Mash formula relating Jaccard similarity to ANI, this gives a complete pipeline from raw genome sequence to a quantitative diversity score, with no training data required.
