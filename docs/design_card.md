# Design card: hapsieve (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.632 | 0.625 |
| clair3 | 0.690 | 0.667 |
| deepvariant | 0.656 | 0.583 |
| gatk | 0.383 | 0.417 |
| freebayes | 0.500 | 0.438 |

clair3 explains the largest share of this tool's components alone (0.667).

## Outside the library

RUS is 0.042: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 10 unmapped items as explained gives RUS 0.042; counting them as unexplained gives 0.512.

The reference tools score 0.083 to 0.333 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.042, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| variant_filtering | `variant_filtering/rule_filters/strand_and_position_bias_tests/unlisted` | published_in_field | The GATK recalibration of DePristo et al. (2011) uses strand bias as an annotation, and the protocol of Van der Auwera et al. (2013) uses annotations such as FS, MQRankSum and ReadPosRankSum; Pinto et al. (2026) describe a samtools strand-bias filter and VarScan2 filters on strand support and read position; the VarScan manual lists a strand filter that ignores variants with more than 90 percent support on one strand. | src/hapsieve.cpp:550-557; src/hapsieve.cpp:563-568; src/hapsieve.cpp:764-768; src/hapsieve.cpp:788-818 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_and_base_quality | Replace read qualities with a fixed platform-specific value when the first quality byte is the missing-value sentinel or the maximum quality is below two. | No family/method fits: fixed quality substitution is neither empirical covariate-based recalibration nor HMM-derived alignment-aware base quality. |
| read_and_base_quality | Cap aligned-base qualities near sufficiently long clipped read ends. | No family/method fits: this deterministic clipping-proximity adjustment is not BAQ computed from an HMM and is not empirical recalibration. |
| read_and_base_quality | For short-read segments with matching name hashes, retain the greater relative alignment cost per haplotype and zero the second mate cost. | No family/method fits: fragment evidence is combined at the haplotype-cost level, whereas overlapping_mate_reconciliation requires overlapping-base silencing and quality changes conditioned on mate agreement. |
| candidate_discovery | Generate short-read indel proposals by testing single-gap explanations of clipped sequence and choosing a mismatch-and-gap-length score winner with early stopping at a perfect match. | No family/method fits this proposal mechanism: it is a sequence-comparison search, not allele-count admission, activity-score region detection or learned candidate selection; subsequent count filtering is mapped separately. |
| candidate_discovery | Extend candidate intervals through equivalent right shifts and group nearby candidate intervals into haplotype windows. | No family/method fits: candidate-derived interval grouping determines which events are considered together, but activity_score_regions requires a per-position non-reference activity score that is absent here. |
| local_haplotype_construction | Build window haplotypes by splicing compatible subsets of candidate edits into reference sequence, forbidding overlapping edits except the specified insertion case. | No family/method fits: combinatorial reference editing is neither de Bruijn or MSA assembly nor read_allele_windows, which requires literal multi-base alleles observed in reads. |
| read_likelihood | Convert the minimum affine-gap alignment cost with Phred-derived match and mismatch emissions into a relative read-haplotype likelihood, subtract a reference/single-event baseline, and cap relative costs using mapping quality and other robustness limits. | No family/method fits: pair_hmm_read_haplotype explicitly sums over alignments, while this model uses only a minimum-cost path; base_quality_error_model describes a product of observed pileup-base terms, not best-path read-to-haplotype alignment with affine gaps and relative-cost transformations. The repeat-dependent gap-error choice is mapped separately. |
| genotype_model | After filtering, convert some surviving heterozygotes to homozygotes using fitted alternate fraction and likelihood-based allele-balance gain without recomputing QUAL or GQ. | No family/method fits this post-fit genotype override: allele_fraction_rule describes genotype assignment from read-support fractions without a probability model, whereas this correction acts on an existing likelihood-based genotype and uses a fitted mixture likelihood and its gain. |
| phasing | On long reads, link first-pass heterozygous SNV seeds by shared read evidence and assign read phase by accumulating signed votes within blocks. | No family/method fits: signed-vote propagation does not optimize the error criterion required by haplotype_assembly_from_reads, does not use an HMM, and depends on first-pass variant calls unlike local_read_haplotagging as defined. Its subsequent use in genotyping is mapped separately. |
| representation_and_merging | Left-shift CIGAR-derived indel candidates only while read/reference equivalence, the preceding aligned run and the chunk boundary permit, and left-shift clip proposals against reference without a final global normalization pass. | No family/method fits literally: indel_left_alignment specifies the leftmost equivalent position and minimal alleles, while these bounded candidate shifts do not guarantee that output normal form. The existing candidates retain these representations in output. |

No absent slots.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 144 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
