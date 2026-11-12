# Design card: haplophase (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.633 | 0.548 |
| clair3 | 0.591 | 0.548 |
| deepvariant | 0.556 | 0.476 |
| gatk | 0.570 | 0.524 |
| freebayes | 0.566 | 0.429 |

bcftools and clair3 explain the largest share of this tool's components alone (0.548).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.271.

The reference tools score 0.083 to 0.333 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_discovery | On the Illumina default path, unique exact reference anchors in terminal soft clips propose pure insertion or deletion alleles after trimming and rejection of residual replacements. | No family/method fits this sequence-anchor proposal mechanism: allele-count thresholds describe its later acceptance gate, not how the allele is derived, and it neither computes activity scores nor uses a learned selector. |
| candidate_discovery | On the long-read default path, the caller groups nearby similarly sized gaps and adds modal-position, modal-length and weighted insertion-consensus events while retaining the original events. | No family/method fits fuzzy event aggregation and consensus proposal; the operation is not just a count/fraction gate, and it does not align reads in an MSA or construct an activity-score region. |
| local_haplotype_construction | Indel-seeded zones collect nearby SNVs, and the caller constructs reference-edited haplotypes from singleton candidates, read-supported multi-edit patterns and additional compatible candidate pairs, rejecting conflicting edits and deduplicating sequences. | No family/method fits the complete edit-combination construction. The nearest method, read_allele_windows, requires literal multi-base sequences observed in reads; this method also synthesizes compatible combinations without requiring an observed full pattern. It uses neither graph/MSA assembly nor new alignments that are subsequently counted. These are parts of one construction method and are not split into separate components. |
| phasing | On the long-read default path, the caller sweeps heterozygous SNV markers, uses capped read-score votes to extend or restart phase blocks and accumulates signed agreement scores for each read. | No method fits within read_based_phase_inference: the greedy voting sweep does not explicitly optimize an error criterion as required by haplotype_assembly_from_reads, is not an HMM and depends on initial variant calls rather than satisfying local_read_haplotagging's no-prior-call-set condition. The later use of these scores is mapped separately. |

Slots in which the mapping found no component: local_haplotype_construction.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 193 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
