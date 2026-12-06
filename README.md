# Kash-Gen

**Kash-Gen turns a clinical description into reviewable Human Phenotype Ontology (HPO) findings and can use those findings to screen a germline VCF.** It preserves the original evidence, records what a reviewer confirmed, and shows how each phenotype and variant made it into the report.

## What problem does it solve?

For big data produced from whole exome WES and Whole Genome Sequencing, clinical data and patients histories arrive as free text, PDFs or spreadsheets. Findings relative HPO terms to match with clinical finding can be vague, explicitly absent, or attributed to a relative small subsets among many clinical data. A gene list built from those notes can also get large quickly, especially when a gene matches different findings through different diseases. Kash-Gen makes those decisions visible and reviewable from the original wording through the final shortlist.

The skill is designed for **rare-disease researchers, clinical genomics and variant curation teams working under clinician review, bioinformaticians building reproducible workflows, and educators teaching phenotype-driven interpretation**. Use it to prepare and review evidence, teach the workflow, or test a variant-screening process.

## How Kash-Gen works

1. **Extract findings and preserve context.** Read pasted text, TXT, PDF or XLSX. Keep the quoted evidence, its location when available, who it refers to, whether the finding is present or absent, and any stated timing.
2. **Verify and clarify.** Look up approved public vocabulary terms in HPO web site, Monarch or OLS4. Show verified findings first. For ambiguous wording, ask a focused question and wait for the user to confirm the revised sentence before looking it up. Keep unresolved findings in the review.
3. **Export structured phenotypes.** Produce a review with provenance and a GA4GH v2 Phenopacket fragment. A confirmed present feature appears as present; an explicitly assessed absent feature can be marked `excluded: true`. Remove ambiguity about subject and assertion before export.
4. **Build and confirm a gene list.** Use the selected positive HPO codes with a pinned HPO association release. Show the full union and its gene–disease–phenotype links. The user can approve the full list or choose a custom panel.
5. **Screen the approved sample.** Verify reference build and allele-specific VEP coverage, run Clinical Variant Reporter and its self-audit, then order eligible variants for review. Track the evidence and the earliest check that set each call aside.

### What makes this workflow different?

| Design choice | What the reviewer gets |
| --- | --- |
| Evidence and confirmation travel with the code | The exact text, assertion, verified term, source release and outstanding questions remain auditable. |
| Gene coverage and disease overlap are reported separately | A gene can match four HPO terms across several disease records. Kash-Gen separately checks the overlap supported by a single gene–disease hypothesis. |
| Variant review follows explicit selection | The review binds the approved phenotypes and gene panel to the original VCF and sample, then checks that annotation preserved the calls. |
| Public demos and private runs use different annotation routes | The bundled, checksum-pinned training fixture supports Ensembl APIs after approval. Private germline files use an assembly-matched local workflow. |

## Demo datasets and results

| Dataset | What it contains | What it exercises |
| --- | --- | --- |
| [Synthetic phenotype review](examples/synthetic_review.json) | An invented note with a present finding, an explicitly absent finding, and a vague caregiver observation. | HPO verification, negation, clarification, and Phenopacket export. |
| [Pfeiffer VCF](examples/Pfeiffer.vcf.gz) | The public GRCh37 (`b37`) Exomiser training fixture, with one sample and a spiked training variant. It starts without VEP CSQ. | API annotation, reference and allele checks, custom-panel screening, Reporter self-audit and a provisional variant review. [Exomiser demo documentation](https://exomiser.readthedocs.io/en/latest/running.html) |

### Skill 1 — Clarifying a phenotype

The bundled synthetic demo was run on **6 December 2026**. It returned the following findings.

| Source wording | Review result | Phenopacket output |
| --- | --- | --- |
| “had seizures” | Seizure, `HP:0001250`, present | Present feature |
| “the child had no fever” | Fever, `HP:0001945`, absent | `excluded: true` |
| “breathing funny” | Present observation, meaning unresolved | Retained in review with no HPO code |

In a chat walkthrough, the agent asks **“When the caregiver said ‘breathing funny,’ did they observe a change in breathing rate, extra effort, or an unusual sound?”** If the user says “an unusual sound,” the next step is to propose **“The caregiver reported an unusual sound during breathing”** and ask whether that sentence accurately reflects the observation. If the user is unsure, the observation stays unresolved. This is an illustrative exchange. The CLI demo above returned the unresolved outcome without simulating a user reply.

Run the synthetic demo from a compatible ClawBio checkout:

```bash
uv run python clawbio.py run kash-gen --demo --output synthetic-phenotype-demo
```

### Skill 2 — Screening the public Pfeiffer fixture

The walkthrough uses four publicly described features as an illustrative filter. These are **example HPO inputs for a training run**. [GeneReviews phenotype reference](https://www.ncbi.nlm.nih.gov/books/NBK1455/?report=classic)

| Finding | Confirmed HPO code |
| --- | --- |
| Craniosynostosis | `HP:0001363` |
| Brachydactyly | `HP:0001156` |
| Broad thumb | `HP:0011304` |
| Broad hallux (broad great toe) | `HP:0010055` |

The review asks **“May I look up these four standalone terms?”**, then shows the verified matches and asks the user to confirm them. It also asks whether to export the Phenopacket and which findings should feed the gene list. The [HPO v2026-09-01 gene associations](https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2026-09-01) produced **569 distinct genes** across the four terms. Seven genes had source associations with all four terms across their disease records. The walkthrough asks whether to use the full list or a custom list and uses **FGFR1, FGFR2, FGFR3, FLNA, GLI3, MED12 and TWIST1** after confirmation. It then confirms the VCF sample and how annotation will run.

#### Observed results · 6 December 2026

Ensembl release **116** supplied GRCh37 reference checks and VEP consequences for the public fixture. Clinical Variant Reporter verified numbered CSQ coverage for **all 37,709 carried alleles** and confirmed that the source records and sample calls were preserved.

| Screening stage | Unique ALT alleles |
| --- | ---: |
| Input | 37,709 |
| After the approved seven-gene filter | 4 |
| After sample and Reporter quality checks | 3 |
| After canonical transcript selection | 3 |
| After predicted protein effect review | 1 |
| With independently supported same-disease phenotype overlap | 1 |
| Final provisional shortlist | 1 |

The sole shortlisted call was **FGFR2, GRCh37 `10:123256215 T>G`**, heterozygous (`0/1`). Ensembl’s canonical transcript `ENST00000457416.2` reported `c.1697A>C` and `p.Glu566Ala` on `ENSP00000410294.2`, a missense consequence. This record has the original Exomiser `SPIKED` flag. The evidence record counted three exact phenotype annotations under the same disease identifier (`OMIM:101200`): craniosynostosis, broad thumb and broad hallux. Three other calls were set aside, one for sample quality and two at the protein effect check.

Population frequencies and condition-level ClinVar evidence were unavailable for this run. Reporter withheld automatic ACMG classifications, and Kash-Gen left the designation of a leading variant unresolved. This example demonstrates recovery of the spiked training call after the annotation and review gates.

The run writes a human-readable variant review, structured JSON, and Clinical Variant Reporter artifacts. The counts above are specific to this file, the seven-gene panel, the stated annotation and HPO releases, and the available evidence.

## Clinical Variant Reporter integration

[ClawBio Clinical Variant Reporter](https://github.com/ClawBio/ClawBio/tree/main/skills/clinical-variant-reporter) supplies the germline variant evidence and quality review before Kash-Gen applies its phenotype-based ranking. Its core capabilities are:

- **ACMG/AMP evidence and classifications.** A framework for pathogenic and benign evidence criteria with five output classes from Benign to Pathogenic. It includes loss-of-function checks for PVS1 and computational evidence checks where the necessary inputs are available.
- **Variant and read-support checks.** A self-audit can withhold calls for variant identity mismatches, contradictory evidence, missing provenance, insufficient alternate allele support when read counts are available, or unusable genotype calls.
- **Secondary findings flags.** The Reporter can flag ACMG secondary findings genes. In Kash-Gen, these flags are limited to the approved panel.
- **Traceable output.** Markdown and JSON reports, tabular summaries, and a reproducibility bundle capture the evidence considered and the checks applied.

In this integration, the Reporter evaluates the approved sample and panel. Disease-specific criteria that lack supporting evidence remain unassessed. Kash-Gen reviews transcript choice, predicted consequence, available population frequencies and disease-specific phenotype overlap to produce a provisional shortlist.

## Run or integrate

This repository is the skill package. Place it at `skills/kash-gen` in a compatible [ClawBio checkout](https://github.com/ClawBio/ClawBio). Follow the [skill instructions](SKILL.md) for registration and the [Part 2 guide](references/variant-prioritisation.md) for the Clinical Variant Reporter integration and approval commands.

After approving online lookup for the exact public fixture, run the annotation step from the ClawBio root:

```bash
uv run python skills/kash-gen/scripts/annotate_public_demo.py \
  --approved-public-api --output pfeiffer-annotated.vcf.gz
```

The helper uses the [Ensembl GRCh37 reference sequence API](https://grch37.rest.ensembl.org/documentation/info/sequence_region_post) and [Ensembl VEP REST API](https://grch37.rest.ensembl.org/documentation/info/vep_region_post). It checks the bundled SHA-256 and sends only public regions and alleles. The original VCF, sample fields, phenotypes and review remain local. Use the reported Ensembl release and the annotated VCF with the [verified reannotation handoff](references/variant-prioritisation.md#run-clinical-variant-reporter-locally-then-apply-the-tiers). Keep private and unverified VCFs on the local annotation path.

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
