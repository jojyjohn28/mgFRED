# Genome Selection Strategy

Genome selection is the most consequential step in mgFRed — it determines which genomes are eligible to carry functional traits, and therefore bounds every downstream redundancy estimate. This document describes both the **legacy strategy** used for the initial manuscript run and the **expanded strategy** recommended for the current analysis, and gives a decision framework for choosing between them.

---

## 1. Purpose

The goal is to include enough genomes to capture the functional potential of the community while avoiding genomes that are too rare, too poorly mapped, or too noisy to trust. There is a direct tradeoff:

- **Too strict** → only near-core genomes survive, and functionally important but niche-specific genomes are lost before they can even be tested.
- **Too loose** → the catalog is dominated by singleton detections with weak mapping support, inflating apparent redundancy or diversity.

---

## 2. Two Strategies at a Glance

| | Legacy strategy (manuscript run) | Expanded strategy (recommended going forward) |
|---|---|---|
| Target catalog size | 1,000–2,000 genomes | up to 10,000 genomes |
| Prevalence filter timing | Applied **before** mapping (≥10% of samples) | Prevalence filter applied **after** mapping, not as first exclusion criterion |
| Prevalence threshold | ≥10% of samples | ≥20% of all samples, OR ≥20% within at least one metadata group |
| Coverage threshold | ≥1x mean coverage | ≥1x mean coverage OR ≥20% breadth coverage |
| Final catalog (worked example) | 1,824 mapped → 1,000 for FRed | not yet finalized — target 5,000–10,000 depending on mapping resources |
| Best suited for | Fast turnaround, core-community questions | Capturing condition-specific / niche genomes, broader functional coverage |

Use the legacy strategy when compute/mapping resources are limited or when the question is specifically about the core, shared community. Use the expanded strategy when the study includes multiple ecological gradients (fraction, season, bay, salinity) where niche-specific genomes may matter.

---

## 3. Legacy Strategy (1,000–2,000 genomes)

**Selection criteria, applied in order:**

1. **Prevalence:** genome present in ≥10% of samples (≥4 of 36/40 samples)
2. **Total abundance:** rank genomes by summed abundance across all samples
3. **Top-N selection:** target top 2,000 genomes for extraction/mapping
4. **Post-mapping filter:** keep genomes with ≥1x mean coverage AND ≥10% sample prevalence, then take the top 1,000 by abundance for the final functional redundancy catalog

**Justification (rank abundance curve):**
- The top 1,000 genomes by abundance capture >95% of cumulative community abundance.
- Genomes beyond rank ~1,000 contribute <5% marginal abundance.
- A ≥10% prevalence cutoff ensures the catalog reflects stable, recurring community members rather than one-off detections.

**Worked example (manuscript run):**

| Step | Genomes |
|---|---|
| Detected from HUMAnN3 stratification | 25,838 |
| Targeted for extraction (top 2,000) | 2,000 |
| Successfully extracted from GTDB genome mirror | 1,824 (91.2%) |
| After coverage filter (≥1x) | 1,821 |
| After prevalence filter (≥10%) | 1,821 |
| **Final catalog for functional redundancy** | **1,000** |

Final catalog characteristics: mean coverage 19.7x–8,226.4x; prevalence 61.1%–100.0% of samples.

**Known limitation:** genomes that are common only within one ecological subgroup (e.g., only in Particle-Attached summer samples) can fail an overall ≥10% prevalence cutoff and be excluded before they are ever tested for functional importance. This motivated the expanded strategy below.

---

## 4. Expanded Strategy (up to 10,000 genomes)

**Why relax the prevalence filter?**

A strict, dataset-wide prevalence filter disproportionately removes genomes that are:

- Season-specific
- Bay-specific
- Fraction-specific (Free-Living vs. Particle-Attached)
- Salinity-associated
- Rare overall but locally abundant/functionally important

These genomes may be exactly the ones that drive differences in functional redundancy *between* groups — which is often the scientific question being asked. Filtering them out at stage 1 removes them from the analysis before that question can even be tested.

**Recommended selection order:**

1. Rank genomes by total abundance across all samples.
2. Inspect the cumulative abundance / rank-abundance curve.
3. Do **not** apply a strict prevalence filter at this first stage.
4. Retain genomes within a biologically useful coverage range (see §5).
5. Increase the catalog to 5,000–10,000 genomes if mapping resources (compute, memory, index size) allow.
6. Apply the real filtering step **after** read mapping, using actual coverage/breadth data rather than HUMAnN3-derived proxies.

```text
Initial genome selection:
- Rank by total abundance
- Select top 10,000 genomes
- Do not apply a strict prevalence cutoff before mapping

Post-mapping filtering:
- Remove genomes with extremely poor/uninformative mapping
- Keep genomes with reliable coverage in at least one ecological group
```

---

## 5. Coverage Range Logic: Depth vs. Breadth

Two different things are commonly (and confusingly) called "coverage":

- **Mean coverage / depth** — average read depth across the genome (e.g., 48.2x).
- **Breadth coverage** — the percentage of the genome covered by at least one read (e.g., 42% of the genome has ≥1 read).

When this document or the pipeline scripts refer to a "20–60% coverage range," that should be read as **breadth coverage or sample-detection prevalence**, not mean depth. Mean depth of 20–60x would be an unusually strict standard for rare/niche genomes; breadth or prevalence in the 20–60% range is the intended, more permissive standard for the expanded catalog.

**Recommended detection/prevalence bands for the expanded catalog:**

```text
Core genomes:        detected in ≥80% of samples
Common genomes:      detected in 20–80% of samples
Condition-specific:  detected in ≥20% of at least one metadata group
                      (e.g., ≥20% of Free-Living samples, or ≥20% of Spring samples)
Rare genomes:        detected in <20% of all samples AND <20% of every group
```

For functional redundancy, the most informative set is usually **core + common + condition-specific** genomes. Rare genomes can be retained for exploratory analysis but should be flagged as such, not silently mixed in with high-confidence genomes.

---

## 6. Genome Selection Table (Transparency Record)

Keep a per-genome record of why each genome was kept, so selection decisions are auditable and reproducible:

```text
genome_accession    total_abundance    mean_coverage    prevalence_all    prevalence_FL    prevalence_PA    keep_reason
GCA_000010565.1     5234.5             48.2             0.61              0.72             0.50             common
GCA_000017645.1     1440.2             12.7             0.22              0.05             0.39             PA_specific
GCA_000018825.1     980.1              9.4              0.86              0.83             0.89             core
```

**Suggested `keep_reason` categories:**

```text
core
common
FL_specific
PA_specific
season_specific
bay_specific
salinity_specific
rare_exploratory
remove_low_support
```

---

## 7. Final Selection Rules

**Standard expanded rule:**

```text
Keep a genome if:
1. It is within the top 10,000 genomes by total abundance
AND
2. It has reliable mapping coverage after Bowtie2/CoverM
AND
3. It is detected in ≥20% of all samples OR ≥20% of samples within at least one ecological group
```

**Stricter, manuscript-ready rule:**

```text
Keep a genome if:
1. It is in the top 10,000 by abundance
AND
2. Mean coverage ≥1x OR breadth coverage ≥20%
AND
3. Prevalence ≥20% overall OR prevalence ≥20% in one metadata group
```

Always state explicitly in methods text whether "coverage" refers to mean depth or breadth coverage — see §5.

---

## 8. Decision Checklist

- [ ] Confirm target catalog size (1,000–2,000 legacy vs. up to 10,000 expanded) based on available compute/mapping resources
- [ ] Decide whether prevalence filtering happens before or after mapping
- [ ] Confirm whether "coverage" thresholds refer to depth or breadth
- [ ] Build the transparency table (`genome_selection_statistics.tsv`) with `keep_reason` for every genome
- [ ] Cross-check genome accessions against the GTDB release used to build the local genome mirror (mismatched releases are the most common cause of "genome not found" errors)
- [ ] Record the final rule used (standard vs. stricter) in methods for reproducibility