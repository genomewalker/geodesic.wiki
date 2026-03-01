# Mathematical Foundations

This page derives every mathematical claim made in the geodesic algorithm from first principles. The implementation references are to `src/core/geodesic/geodesic.cpp` and `src/core/sketch/minhash.cpp`.

---

## 1. OPH (One-Permutation Hashing)

### Standard MinHash

Given a set A of k-mers, standard MinHash maintains s independent hash functions h₁, …, hₛ where each hᵢ : U → [0,1]. The MinHash signature of A is:

```
sig(A) = [ min_{x ∈ A} h₁(x),  min_{x ∈ A} h₂(x),  …,  min_{x ∈ A} hₛ(x) ]
```

The Jaccard estimator is:

```
Ĵ(A, B) = (1/s) × |{i : min_{x ∈ A} hᵢ(x) == min_{x ∈ B} hᵢ(x)}|
```

This is unbiased because for any hash function h with no ties:

```
P[min_{x ∈ A} h(x) == min_{x ∈ B} h(x)] = |A ∩ B| / |A ∪ B| = J(A, B)
```

Proof: the minimum over A ∪ B falls in A ∩ B if and only if the winning element belongs to both sets, which happens with probability |A ∩ B| / |A ∪ B|.

Standard MinHash requires s independent hash functions and effectively s passes over the input (or one pass with s simultaneous heaps).

### One-Permutation Hashing

OPH (Li & König, 2011) replaces s independent hash functions with a single permutation π of the universe U. The range [0,1) is divided into m equal-width bins:

```
Bin t = { x : t/m ≤ π(x) < (t+1)/m }   for t = 0, 1, …, m-1
```

The OPH signature of genome A is:

```
sig_A[t] = min{ π(x) : x ∈ A, π(x) ∈ Bin t }
         = UINT64_MAX  if  A ∩ Bin t = ∅  (empty bin)
```

**Jaccard property**: For non-empty bins,

```
P[sig_A[t] == sig_B[t]] = J(A, B)
```

Proof: Within bin t, the elements of A and B are a random subset of A ∪ B (by the uniformity of π). The minimum over bin t hits an element of A ∩ B with probability |A ∩ B ∩ Bin t| / |(A ∪ B) ∩ Bin t|. In expectation over random permutations, this equals J(A, B).

### Implementation

In `minhash.cpp`, the bin is computed as:

```cpp
int bin = static_cast<int>(h % m64);
if (h < result.signature[bin])
    result.signature[bin] = h;
```

where `h = murmur64(canonical_kmer ^ seed)` and `m64 = m` (number of bins). This implements OPH by using the hash value modulo m as the bin index, and keeping the minimum hash value per bin. The hash value itself serves as π(x), with the bin determined by h mod m.

**Note on bin assignment**: The implementation uses `h % m` as the bin index rather than the fractional position `h / UINT64_MAX`. These are equivalent for the purposes of the Jaccard property: the bins are of equal expected size because a uniform random hash distributes uniformly modulo m.

### Densification

Bins that receive no k-mers from genome A are empty (UINT64_MAX). Empty bins would produce spurious non-matches when comparing two signatures, biasing the Jaccard estimate downward. Densification fills empty bins deterministically from neighbouring non-empty bins.

The implementation uses a two-pass nearest-neighbour scheme:

```cpp
// Forward pass
for (int t = 1; t < m; ++t)
    if (result.signature[t] == EMPTY && result.signature[t-1] != EMPTY)
        result.signature[t] = mix(result.signature[t-1] ^ (uint64_t)t);

// Backward pass
for (int t = m-2; t >= 0; --t)
    if (result.signature[t] == EMPTY && result.signature[t+1] != EMPTY)
        result.signature[t] = mix(result.signature[t+1] ^ (uint64_t)t);
```

The splitmix64 mixing function `mix(x)` ensures that densified values are distinct from the source value. The XOR with `t` makes densification position-dependent: two genomes densifying the same empty bin from the same neighbour get the same densified value, which correctly matches as if the neighbouring bin had matched.

**Bias note**: For typical bacterial genomes (> 500 kbp) with k=21 and m=10000, the expected number of distinct 21-mers is much larger than 10000, so empty bins are rare and densification bias is negligible. For very short sequences or high-k sketching, the bias increases.

### Why OPH over MinHash

- **Single pass**: OPH computes all m bin signatures in one scan of the genome's k-mers.
- **Cache behaviour**: All m bins are updated in a sequential array during the single pass.
- **Same accuracy**: Variance of the Jaccard estimator with m OPH bins equals variance of MinHash with s=m, for non-empty bins.
- **Direct Jaccard refinement**: The raw OPH signatures allow exact Jaccard computation in O(m) by counting matching bins:

```
J_exact = |{t : sig_A[t] == sig_B[t]}| / m
```

This is used in Phase 4 of `select_representatives()` for borderline pairs near the ANI threshold.

---

## 2. CountSketch Projection to the Unit Sphere

### Goal

We have OPH signatures of length m = 10000. We need to compress these to dense unit vectors of dimension d = 256 (or 128 / 512 depending on auto-calibration tier) such that dot products approximate Jaccard similarity. This is needed to build an HNSW index for sub-linear nearest-neighbour search.

### CountSketch Construction

For each bin index t ∈ {0, …, m-1}, two independent hash values are derived from the OPH bin value and bin index using splitmix64:

```cpp
uint64_t h1 = mix(oph_sig[t] + (uint64_t)t * PRIME1);  // output dimension
uint64_t h2 = mix(oph_sig[t] + (uint64_t)t * PRIME2);  // sign
emb[h1 % d] += (h2 & 1) ? +1.0f : -1.0f;
```

After processing all m bins, the vector is L2-normalised to obtain a unit vector.

Formally, define for genome A:

```
v_A[j] = Σ_{t : h1(sig_A[t], t) mod d = j}  s(sig_A[t], t) × 1[sig_A[t] ≠ EMPTY]
```

where `h1(v, t)` and `s(v, t)` are deterministic functions of the stored hash value `v` and bin index `t`. Then û_A = v_A / ||v_A||₂.

### Expectation of the Dot Product (Before Normalisation)

**Key structural observation**: The output dimension `h1 % d` and sign `s = (h2 & 1) ? +1 : -1` are both derived from the value `sig_A[t]` stored in bin t, not from the bin index alone. When `sig_A[t] == sig_B[t]`, genomes A and B produce **identical** h1 and h2 for bin t and thus add the same ±1 to the same output dimension. When `sig_A[t] ≠ sig_B[t]`, they derive h1 and h2 from different inputs.

**Case 1: sig_A[t] == sig_B[t]** (matching bins — these are exactly the bins counted by J_exact)

Both genomes update the same dimension `j = h1 % d` with the same sign `s`. The contribution to `v_A[j] · v_B[j]` from bin t is `s × s = +1`. Summing over all output dimensions j:

```
Contribution to (v_A · v_B) from a matching bin t = +1
```

**Case 2: sig_A[t] ≠ sig_B[t]** (non-matching bins)

h1 and h2 are derived from different inputs. Modelling the mixing function as producing effectively independent uniform outputs: the output dimensions h₁_A(t) and h₁_B(t) are independent uniform in {0,…,d-1}, and signs s_A(t), s_B(t) are independent uniform ±1. The expected cross-term contribution is:

```
E[ s_A(t) · s_B(t) · 1[h₁_A(t) == h₁_B(t)] ]
= E[s_A(t)] · E[s_B(t)] × P[h₁_A(t) == h₁_B(t)]   (by independence of signs and indices)
= 0 × 0 × (1/d) = 0
```

The key cancellation: even if the two hash values happen to collide to the same output dimension (with probability 1/d), the independent ±1 signs cancel in expectation.

**Combining**:

```
E[v_A · v_B] = #{t : sig_A[t] == sig_B[t]} × 1  +  (non-matching terms) × 0
             = #{t : sig_A[t] == sig_B[t]}
             = m × J_exact(A, B)
```

The expected unnormalised dot product equals the number of matching OPH bins, which is m times the exact OPH Jaccard estimate.

### After Normalisation: Concentration Argument

The conclusion E[û_A · û_B] ≈ J(A,B) cannot be obtained by dividing E[v_A · v_B] by E[||v_A||] × E[||v_B||] because the expectation of a ratio is not the ratio of expectations. The correct argument uses norm concentration.

**Norm concentration**: Each non-empty bin t contributes ±1 to exactly one output dimension. With m bins and d dimensions, the expected number of bins mapping to dimension j is m/d. The squared norm is:

```
||v_A||² = Σ_j v_A[j]²
```

Each component v_A[j] is a sum of approximately m/d independent ±1 terms. Its expected squared value is m/d. Therefore:

```
E[||v_A||²] = Σ_j E[v_A[j]²] = d × (m/d) = m
```

The norm concentrates around √m. By a standard concentration inequality for sums of bounded random variables, the relative fluctuation of ||v_A||² around m scales as O(√(d / m²)) = O(1/√(m/d)). With m=10000 and d=256, m/d = 39, giving relative fluctuation O(1/√39) ≈ 16% for the variance — but the norm ||v_A|| (a square root) has much smaller relative fluctuation. In practice, across the validation datasets, the ratio ||v_A||/√m is stable enough that the approximation û_A · û_B ≈ J holds well for ranking purposes.

**Result**:

```
û_A · û_B = (v_A · v_B) / (||v_A|| × ||v_B||) ≈ (m × J) / m = J(A, B)
```

with residual error from norm fluctuations that decreases as m/d increases.

**Summary**: The estimator û_A · û_B is concentrated around J(A,B) with standard deviation dominated by the counting variance O(1/√d) plus a smaller norm-fluctuation term. With d=256 this gives σ ≈ 1/√256 = 0.0625. The two-stage design (CountSketch for HNSW ranking, OPH direct counting for borderline pairs) addresses the residual error where it matters.

---

## 3. Geodesic Distance and the ANI Chain

### Geodesic Distance on S^(d-1)

For two unit vectors û, v̂ on the sphere S^(d-1), the geodesic (great-circle) distance is the arc length of the shortest path between them along the sphere surface:

```
θ(û, v̂) = arccos(û · v̂)   ∈ [0, π]
```

geodesic normalises this to [0, 1]:

```
d(û, v̂) = arccos(û · v̂) / π   ∈ [0, 1]
```

This is implemented in `angular_distance()`:

```cpp
float dot = dot_product_simd(a.data(), b.data(), dim);
dot = std::clamp(dot, -1.0f, 1.0f);
return std::acos(dot) / M_PI;
```

Since û · v̂ ≈ J(A, B) (Section 2), we have:

```
d(û_A, û_B) ≈ arccos(J(A, B)) / π
```

### The Mash Formula

Ondov et al. (2016, Mash paper) derive a relationship between the k-mer Jaccard similarity of two genomes and their Average Nucleotide Identity. Under an i.i.d. substitution model with mutation rate p (so ANI = 1 - p), the expected fraction of shared k-mers between two genomes is:

```
E[J] = (1-p)^k / (2 - (1-p)^k)
```

A k-mer is shared between A and B if and only if all k positions are identical under the substitution model. The probability that a single position is identical is ANI = 1-p. For a k-mer (k independent positions), the probability is ANI^k. Denoting q = ANI^k, the expected Jaccard under equal genome sizes is:

```
J = q / (2 - q)   where q = ANI^k
```

**Inverting the k-mer model** to recover ANI from J:

```
J = q / (2 - q)  ⟹  q = 2J / (1 + J)  ⟹  ANI^k = 2J / (1 + J)
⟹  ANI = (2J / (1 + J))^(1/k)
```

This is the **exact inversion of the Mash k-mer model** — no approximation has been made. It is distinct from the Mash distance and its associated linear approximation. The Mash paper defines:

```
D_Mash = -1/k × ln(2J / (1 + J))
```

and presents ANI ≈ 1 - D_Mash as a **linear approximation** valid for small p (high ANI), because -ln(ANI) ≈ p for small p. These two expressions are different:

```
Exact model:       ANI = (2J/(1+J))^(1/k)           ← used by geodesic
Linear approx:     ANI ≈ 1 + (1/k) × ln(2J/(1+J))  ← valid only near ANI = 1
```

At ANI = 0.95 with k=21, both give essentially the same result. At ANI = 0.80, they diverge noticeably. geodesic uses the exact form `ANI = (2J/(1+J))^(1/k)`, implemented in `jaccard_to_ani()`:

```cpp
double ratio = 2.0 * J / (1.0 + J);
return std::pow(ratio, 1.0 / kmer_size) * 100.0;
```

### The Complete Chain

Substituting J ≈ û_A · û_B = cos(π × d(û_A, û_B)):

```
ANI ≈ (2 cos(πd) / (1 + cos(πd)))^(1/k) × 100%
```

where d = angular_distance(û_A, û_B) ∈ [0, 1].

This is implemented in `ANICalibrator::predict()` (fallback path when not yet fitted):

```cpp
double cos_sim = std::cos(embedding_distance * M_PI);
double ratio = 2.0 * cos_sim / (1.0 + cos_sim);
approx_ani = std::pow(ratio, 1.0 / 21.0);
```

And the inverse (ANI → embedding distance) in `ANICalibrator::inverse_upper()`:

```cpp
double ak = std::pow(target_ani, 21.0);
double cos_sim = std::min(1.0, ak / (2.0 - ak));
return std::acos(cos_sim) / M_PI;
```

### Calibration-Free Property

The chain `genome → OPH → CountSketch → unit vector → angular distance → Jaccard → ANI` requires no training data, no labelled examples, and no empirically fitted parameters. Every step follows from:

1. The definition of OPH (min hash per bin)
2. The unbiasedness of the Jaccard estimator
3. The CountSketch linearity property (proved in Section 2)
4. The Mash model for k-mer Jaccard vs ANI (Ondov et al. 2016)

The Mash model embeds assumptions: equal genome sizes, i.i.d. substitutions, no insertions or deletions. These assumptions are violated in practice, particularly for highly diverged genomes (< 90% ANI) where indels dominate. This is the correct and honest characterisation — the formula is model-derived, not empirically fitted, but the model has a known domain of applicability.

### Valid Range and Signal-to-Noise

The CountSketch estimator has standard deviation σ_CS ≈ 1/√d = 1/√256 ≈ 0.0625. The signal (true Jaccard) must be large relative to this noise. Using q = ANI^k, J = q/(2-q):

| ANI  | k=21: J   | SNR = J/σ_CS |
|------|-----------|--------------|
| 80%  | 0.0046    | 0.07         |
| 85%  | 0.0167    | 0.27         |
| 90%  | 0.0579    | 0.93         |
| 95%  | 0.2052    | 3.28         |
| 99%  | 0.6803    | 10.88        |

The CountSketch embedding is reliable for ANI ≥ 95% (SNR ≥ 3) and marginal at 90% ANI (SNR ≈ 0.93). This is why geodesic uses it only for **ranking** (nearest-neighbour retrieval in HNSW) and refines borderline decisions using OPH direct Jaccard.

For OPH direct Jaccard (m=10000 bins), the standard deviation is σ_OPH = √(J(1-J)/m):

| ANI  | k=21: J   | σ_OPH    | OPH SNR |
|------|-----------|----------|---------|
| 80%  | 0.0046    | 0.00068  | 6.8     |
| 85%  | 0.0167    | 0.00128  | 13.1    |
| 90%  | 0.0579    | 0.00234  | 24.8    |
| 95%  | 0.2052    | 0.00404  | 50.8    |
| 99%  | 0.6803    | 0.00466  | 145.9   |

OPH direct Jaccard has high SNR across the entire 80–99% ANI range, which is why it is used for the refinement step that corrects borderline decisions. The two-stage design delegates to OPH direct for pairs where the CountSketch embedding is noisy.

The OPH ANI error (1 sigma) from error propagation through the Mash chain:

| ANI  | k=21: J   | dJ/dANI  | OPH ANI err (1σ) |
|------|-----------|----------|-----------------|
| 90%  | 0.0579    | 1.43     | 0.16%           |
| 95%  | 0.2052    | 5.47     | 0.074%          |
| 99%  | 0.6803    | 24.25    | 0.019%          |

The OPH Jaccard estimator provides sub-0.2% ANI accuracy across the operating range, more than adequate for the 0.5% resolution typically needed for species-level dereplication.

---

## 4. Farthest Point Sampling as a Greedy Thomson Solver

### The k-Center Problem

Given n points X = {x₁, …, xₙ} in a metric space (here S^(d-1) with angular distance), and a budget k, the k-center problem is:

```
minimise  max_{i ∈ {1,…,n}}  d(xᵢ, nearest representative)
```

subject to selecting at most k points as representatives. This is equivalent to: place k "coverage balls" of minimum radius r such that every point in X is within radius r of some ball centre.

This is exactly the diversity requirement: we want every genome to be within `diversity_threshold` angular distance of some representative, minimising the number of representatives needed (or equivalently, minimising the maximum coverage gap).

### Farthest Point Sampling Algorithm

FPS is a greedy algorithm for the k-center problem:

```
1. Start: pick x* = argmax_i fitness(i)
   where fitness(i) = isolation_score(i) × quality(i) × size_factor(i)

2. Repeat:
   a. For each genome i, compute fitness(i) = (1 - max_sim_to_rep[i]) × quality(i) × size_factor(i)
      where max_sim_to_rep[i] = max_{r ∈ reps} cosine_sim(û_i, û_r)
   b. Find i* = argmax_i fitness(i)
   c. Convert best similarity to angular distance; if distance < diversity_threshold: STOP
   d. Add i* to representatives
   e. Update max_sim_to_rep[i] = max(max_sim_to_rep[i], cosine_sim(û_{i*}, û_i)) for all i
```

The key implementation optimisation: instead of computing angular distances in the inner loop (which requires `acos`), the stopping criterion is checked only once per iteration on the global best candidate:

```cpp
float best_dist = std::acos(std::clamp(best_sim, -1.0f, 1.0f)) / M_PI;
if (best_dist < cfg_.diversity_threshold) break;
```

The `acos` is called only once per FPS iteration (on the global best), not once per genome per iteration.

### Fitness Function

The fitness function departs from pure FPS by weighting diversity with quality and genome size:

```
fitness(i) = (1 - max_sim_to_rep[i]) × (quality_score[i] / 100) × sqrt(genome_size[i] / median_size)
```

The quality and size weights mean the algorithm prefers to add diverse, high-quality, full-length genomes as representatives rather than diverse but fragmented or contaminated ones. The k-center approximation guarantees (below) do not strictly apply to this modified objective, but the modification better serves the practical goal of building a reference panel for short-read mapping.

### 2-Approximation for k-Center

Pure FPS (without quality/size weighting) achieves a 2-approximation for k-center:

**Theorem** (Gonzalez, 1985): The FPS algorithm produces a solution with maximum coverage radius at most 2 × OPT, where OPT is the minimum possible maximum coverage radius for a given k.

**Proof sketch**: Let r* = OPT be the optimal maximum coverage radius. After FPS selects k representatives, suppose for contradiction that some non-representative point i has angular distance > 2r* to all k representatives. Then the k representatives and point i form a set of k+1 points that are all mutually at distance > r* (since FPS always adds the farthest point, and if two representatives were within r* of each other, the second would not have been added before covering the space at radius r*). But the optimal solution covers all n points with k balls of radius r*, implying k+1 mutually far points require k+1 balls — a contradiction. Therefore the maximum coverage radius of FPS is at most 2r*.

This 2-approximation applies to pure k-center with a fixed budget k. geodesic uses a distance-threshold stopping criterion: we stop when no uncovered genome has distance > `diversity_threshold` to all current representatives. This produces a variable number of representatives guaranteeing coverage at the specified threshold, rather than minimising the number of representatives for a fixed k.

### Electrostatic Coalescence

After FPS, a Union-Find pass merges representatives whose angular distance is below `min_rep_distance`. This handles perturbations from the quality/size-weighted fitness function that may place two representatives close together.

The invariant enforced by auto-calibration is:

```
min_rep_distance ≤ diversity_threshold
```

which ensures that merged representatives are genuinely close relative to the coverage threshold, so the merge does not create uncovered gaps.

---

## 5. Auto-Calibration

### Purpose

The algorithm has two main tunable parameters: `diversity_threshold` (angular distance beyond which a new representative must be added) and `min_rep_distance` (below which two representatives are merged). Both should be calibrated to the ANI distribution of the specific species being processed.

### Procedure

1. Sample 50 random genome pairs from the input set.
2. Embed each genome using the default tier (k=21, m=10000, d=256).
3. Compute pairwise angular distances for all sampled pairs.
4. Compute the 5th and 95th percentile of the distance distribution: p₅ and p₉₅.
5. Convert to ANI estimates using the chain: cos(πd) → J → ANI:

```
ani_max = dist_to_ani(p₅)   (close pairs → high ANI)
ani_min = dist_to_ani(p₉₅)  (far pairs → low ANI)
```

6. Set `ani_threshold = clip(ani_min + 0.5 × (ani_max - ani_min), 0.90, 0.9999)` — diversity target at the midpoint of the observed ANI range.

7. Derive `diversity_threshold` from `ani_threshold` via the inverse Mash formula:

```
q = ANI_threshold^k  =  exp(-k × (1 - ANI_threshold))   [approximation used in code]
j = q / (2 - q)
diversity_threshold = arccos(j) / π
```

Note: the code uses `exp(-k × (1-ANI))` as an approximation to `ANI^k`. For ANI near 1 these are equivalent (by the approximation `ANI^k ≈ exp(k × ln(ANI)) ≈ exp(-k(1-ANI))`), but the exact expression `ANI^k` is more accurate and used elsewhere (e.g., `jaccard_to_ani()`). The approximation is fine for the calibration step.

8. Set `min_rep_distance = p₅` (the shortest observed pairwise distance becomes the merge threshold), clamped to be < `diversity_threshold`.

### Tiered Embedding

The calibration procedure also selects embedding parameters based on the observed embedding distance spread (p₉₅ − p₅):

| Spread         | k  | m      | d   | Typical ANI range |
|----------------|----|--------|-----|--------------------|
| < 0.05         | 31 | 20000  | 512 | > 99%              |
| 0.05 – 0.20    | 21 | 10000  | 256 | 95 – 99%           |
| > 0.20         | 16 | 5000   | 128 | < 95%              |

A second embedding pass is performed only if the selected tier differs from the default (k=21, d=256). The tier boundaries are set in embedding-distance space (not ANI space) because the calibration pass uses the default embedding.

### Size CV Adjustment

After calibration, `diversity_threshold` can be adjusted for pan-genome openness based on the genome size coefficient of variation:

```
diversity_threshold *= 1.0 / (1.0 + 10.0 × size_cv)
```

A high genome-size CV signals an open pan-genome (*E. coli* style): reducing the threshold causes more representatives to be selected with tighter spacing, ensuring better coverage of the accessory genome. A low size CV signals a closed pan-genome where fewer representatives suffice.

The `size_cv` is computed in `auto_calibrate()` and returned in `CalibratedParams`. The adjustment is applied by the calling pipeline code, not inside `auto_calibrate()` itself.
