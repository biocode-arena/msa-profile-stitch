# Design card: profile-stitch (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.364 | 0.286 |
| famsa | 0.620 | 0.571 |
| mafft | 0.804 | 0.929 |
| clustalo | 0.345 | 0.333 |
| kalign | 0.475 | 0.452 |

mafft explains the largest share of this tool's components alone (0.929).

## Outside the library

RUS is 0.071: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.048; counting them as unexplained gives 0.131.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.071, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| assembly_strategy | `assembly_strategy/reference_guided/center_star/chosen_member` | published_in_field | ARIES builds protein alignments by star alignment: each sequence is aligned by dynamic time warping to a template that is constructed from a protein language model, and the paper cites Altschul and Lipman (1989) for the star strategy (Hoang 2026, preprint full text). | main.cpp:476-476; main.cpp:477-477; main.cpp:425-425; main.cpp:426-426; main.cpp:428-428; main.cpp:434-434; main.cpp:440-440; main.cpp:441-441; main.cpp:454-454 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| gap_model | The internal candidate-selection and refinement objective subtracts a constant cost for each residue-gap pair in each column, with no gap-opening term, run dependence or terminal distinction. | no family/method fits: gap_costs is relevant, but the ontology has no linear per-pair column gap-cost method; single_affine describes an opening/extension mechanism, and profile_derived_costs describes position-dependent opening or closing costs rather than this whole-alignment objective. |
| assembly_strategy | For small inputs the program compares the completed progressive and center-star candidates using an internal sum-of-pairs-minus-gaps objective, selects the higher score, and retains progressive on a tie before refinement. | no family/method fits: alignment_combination has no best-candidate selection method; alignment_ensemble retains multiple alignments and measures agreement, while alignment_consensus combines their evidence into a new alignment. This program instead selects one candidate. The two construction methods themselves are mapped separately. |

Slots in which the mapping found no component: sequence_weighting, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 153 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
