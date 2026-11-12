# Design card: frametrail (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.538 | 0.500 |
| pyrodigal-meta | 0.706 | 0.667 |
| pyrodigal | 0.624 | 0.708 |
| fraggenescan | 0.246 | 0.208 |
| prodigal | 0.624 | 0.708 |
| phanotate | 0.333 | 0.333 |
| glimmer3 | 0.538 | 0.500 |
| balrog | 0.385 | 0.417 |

pyrodigal and prodigal explain the largest share of this tool's components alone (0.708).

## Outside the library

RUS is 0.125: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.089; counting them as unexplained gives 0.233.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.125, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| model_training | `model_training/self_training_on_input/cluster_then_retrain/unlisted` | published_in_field | Glimmer-MG groups metagenomic sequences by likely source organism and retrains its models within each cluster, as is done in iterative schemes for whole genomes. | src/frametrail.cpp:829-829; src/frametrail.cpp:901-903; src/frametrail.cpp:910-910; src/frametrail.cpp:913-914; src/frametrail.cpp:932-945 |
| translation_initiation | `translation_initiation/upstream_motif_models/learned_motif_matrix_with_spacer/unlisted` | published_in_field | GeneMarkS derives a position weight matrix for the RBS with a Gibbs sampler (the sampler itself is from Lawrence and colleagues, title only checked), GeneMarkS-2 runs GibbsL to get a frequency matrix and a spacer length distribution, Glimmer3 refines an ELPH weight matrix from predicted upstream regions, and MetaGeneAnnotator learns species-specific RBS models (abstract). | src/frametrail.cpp:448-448; src/frametrail.cpp:513-525; src/frametrail.cpp:165-171; src/frametrail.cpp:482-495; src/frametrail.cpp:500-505 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| model_training | The bootstrap selects longest-first input ORFs with limited permitted overlap and relaxes a stop-probability-derived length cutoff until enough sequence is collected or a bound is reached. | No method fits literally: long_orf_training_set requires non-overlapping ORFs with a fixed threshold or one chosen to maximize their number, whereas this bootstrap permits overlap and adjusts a composition-derived cutoff to accumulate training bases. The length_only variant cannot repair a mismatch with the parent method. There is no amino-acid entropy filter, GC-frame scoring bootstrap or GC-derived heuristic prediction model. |
| candidate_generation | Within each stop-delimited segment, only the highest plain-score start alternatives survive a bounded-rank truncation before the longer-start adjustment and final positive-score filter. | No family/method fits the score-ranked restriction of examined start alternatives. This changes the candidate set rather than merely accelerating identical results; the cap value itself is not a component. It is not greedy overlap resolution of the final gene set. |
| translation_initiation | Longer non-edge start alternatives receive a capped extra-length bonus whose ceiling depends on the best plain-scoring alternative. | No translation-initiation family/method fits a relative-length preference among starts: this is neither a motif, codon-type score nor trained start classifier. Although coding_model includes length priors, this adjustment serves start choice and must be assigned by that role under scope rule 5. It is not the default-off global length bonus. |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 182 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
