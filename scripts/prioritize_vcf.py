"""Prioritise a local VEP-annotated germline VCF using live HPO evidence."""

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from functools import cache
import csv
import gzip
import importlib.util
import json
from pathlib import Path
import re
import shlex
import sys
from xml.etree import ElementTree

PVS1_GUIDANCE = "https://pubmed.ncbi.nlm.nih.gov/30192042/"
PM2_GUIDANCE = "https://clinicalgenome.org/site/assets/files/5182/pm2_-_svi_recommendation_-_approved_sept2020.pdf"
VEP_FORMAT = "https://www.ensembl.org/info/docs/tools/vep/vep_formats.html"
ACMG_FRAMEWORK = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4544753/"
HPO_GENES = "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/genes_to_phenotype.txt"
HGNC = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HPO_FIELDS = {"ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id"}
IMPACT_GROUPS = (
    {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
     "transcript_ablation", "start_lost", "stop_lost"},
    {"missense_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant",
     "splice_donor_5th_base_variant", "splice_donor_region_variant", "splice_region_variant",
     "splice_polypyrimidine_tract_variant"},
)
EVIDENCE_FIELDS = (
    "ALLELE_NUM", "Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature",
    "CANONICAL", "MANE_SELECT", "MANE_PLUS_CLINICAL", "HGVSc", "HGVSp", "SIFT", "PolyPhen", "CLIN_SIG",
    "GENE_PHENO", "PHENO", "Existing_variation", "PUBMED", "SOMATIC", "CLNDISDB", "CLNREVSTAT",
    "MAX_AF_POPS", "BIOTYPE", "EXON", "INTRON", "cDNA_position", "CDS_position", "Protein_position",
    "HGNC_ID", "SpliceAI_pred_DS_AG", "SpliceAI_pred_DS_AL", "SpliceAI_pred_DS_DG", "SpliceAI_pred_DS_DL",
)


def load_helper(name):
    spec = importlib.util.spec_from_file_location(f"kash_gen_{name}", Path(__file__).with_name(f"{name}.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def phenotype_genes(stream, ids, unresolved=None):
    reader = csv.DictReader(stream, delimiter="\t")
    if not HPO_FIELDS.issubset(reader.fieldnames or []):
        raise ValueError("The live HPO gene table has an unrecognized header.")
    genes = defaultdict(list)
    for row in reader:
        if row["hpo_id"] in ids and not re.fullmatch(r"[A-Z0-9][A-Z0-9.-]{0,63}", row["gene_symbol"].upper()):
            if unresolved is not None:
                unresolved.append({**row, "source": "HPO genes_to_phenotype", "reason": "unresolved_gene_symbol"})
        elif row["hpo_id"] in ids:
            genes[row["gene_symbol"].upper()].append({**{field: row[field] for field in sorted(HPO_FIELDS)},
                                                     "source": "HPO genes_to_phenotype"})
    return dict(sorted(genes.items()))


def hgnc_ids(stream):
    reader = csv.DictReader(stream, delimiter="\t")
    if not {"symbol", "ensembl_gene_id", "hgnc_id", "omim_id"}.issubset(reader.fieldnames or []):
        raise ValueError("The live HGNC gene table has an unrecognized header.")
    candidates = defaultdict(set)
    for row in reader:
        if not row["symbol"]:
            continue
        ids = [row["ensembl_gene_id"], row["hgnc_id"]]
        if (row.get("entrez_id") or "").isdigit():
            ids.append(f"NCBIGene:{row['entrez_id']}")
        ids.extend(f"OMIM:{value}" for value in (row["omim_id"] or "").split("|") if value.isdigit())
        for identifier in filter(None, ids):
            candidates[identifier].add(row["symbol"].upper())
    return {identifier: next(iter(symbols)) for identifier, symbols in candidates.items() if len(symbols) == 1}


def add_disease_links(genes, enrichment, active, identifiers):
    """Keep both edges of an explicitly named disease's phenotype-to-gene linkage."""
    disease = enrichment.get("disease", {}).get("records", [])
    if not disease:
        return
    exact_ids = {disease[0]["id"]}
    exact_ids.update(row["id"] for row in disease[0]["crossrefs"] if row["relation"] == "skos:exactMatch")
    links = defaultdict(list)
    for evidence in genes.values():
        for row in evidence:
            if row["disease_id"] in exact_ids:
                entry = {"id": row["hpo_id"], "source": "HPO genes_to_phenotype",
                         "url": HPO_GENES, "frequency": row["frequency"], "disease_id": row["disease_id"]}
                if entry not in links[row["hpo_id"]]:
                    links[row["hpo_id"]].append(entry)
    for orpha, group in enrichment.get("orphanet", {}).items():
        phenotypes = group["phenotypes"]
        for row in phenotypes["records"]:
            if row["id"] in active and not row.get("negated"):
                links[row["id"]].append({**row, "source": phenotypes["source"], "disease_id": orpha,
                                         "version": phenotypes.get("version"), "url": phenotypes.get("url")})
    gencc = enrichment.get("gencc", {})
    positive_classes = {"definitive", "strong", "moderate", "limited", "supportive"}
    for source in (gencc, enrichment.get("omim", {}),
                   *(group["genes"] for group in enrichment.get("orphanet", {}).values())):
        for assertion in source.get("records", []):
            classification = (assertion.get("classification_title") or assertion.get("classification") or "").strip().casefold()
            if source is gencc and classification not in positive_classes:
                continue
            symbols = {identifiers.get(identifier) for identifier in (
                assertion.get("gene_curie"), *assertion.get("mapped_gene_ids", [])
            )}
            if assertion.get("symbol"):
                symbols.add(assertion["symbol"].upper())
            for symbol in sorted(symbols - {None}):
                for hpo_id, phenotype_evidence in links.items():
                    evidence = {
                        "hpo_id": hpo_id, "hpo_name": active[hpo_id]["label"], "disease_id": disease[0]["id"],
                        "phenotype_evidence": phenotype_evidence,
                        "gene_evidence": {**assertion, "source": source["source"],
                                          "version": source.get("version"), "url": source.get("url")},
                    }
                    entries = genes.setdefault(symbol, [])
                    if evidence not in entries:
                        entries.append(evidence)


def confirmed_hpo(review, approved_ids=None):
    if not isinstance(review, dict) or not isinstance(review.get("findings"), list):
        raise ValueError("Provide the completed Part 1 review with a findings list.")
    patient_findings = []
    for finding in review["findings"]:
        if not isinstance(finding, dict):
            raise ValueError("Every Part 1 finding must be an object.")
        if finding.get("subject") != "patient" or finding.get("status") not in ("present", "absent"):
            continue
        hpo = finding.get("hpo")
        if approved_ids is None or (isinstance(hpo, dict) and hpo.get("id") in approved_ids):
            patient_findings.append(finding)
    checked = load_helper("export_review").build_review({**review, "findings": patient_findings})
    active, pending = {}, []
    for original, finding in zip(patient_findings, checked["findings"]):
        if original.get("status") != "present" or original.get("resolution") != "matched":
            continue
        if finding["resolution"] == "matched":
            term = finding["hpo"]
            active[term["id"]] = {
                key: term[key] for key in ("id", "label", "verified_source", "verified_version",
                                           "verified_version_kind", "verified_on")
            }
        else:
            hpo = original.get("hpo")
            pending.append({"id": hpo.get("id") if isinstance(hpo, dict) else None,
                            "reason": finding.get("review_reason")})
    return active, pending


def allele_index(annotation, alleles, aliases):
    return load_reporter().allele_index(annotation, alleles, aliases)


def transcript_priority(row):
    if row.get("MANE_SELECT") not in (None, "", "."):
        return 3
    if row.get("MANE_PLUS_CLINICAL") not in (None, "", "."):
        return 2
    return int(row.get("CANONICAL") == "YES")


def sample_call(format_fields, sample_values, alt_count):
    fields = dict(zip(format_fields.split(":"), sample_values.split(":")))
    genotype = fields.get("GT")
    if fields.get("FT") not in (None, "", ".", "PASS"):
        return fields, set(), "sample_filter_not_pass"
    numeric = (fields[key] for key in ("DP", "GQ") if fields.get(key) not in (None, "", "."))
    if any(not re.fullmatch(r"[0-9]{1,9}", field) or int(field) == 0 for field in numeric):
        return fields, set(), "invalid_sample_quality"
    if genotype in (None, "", ".", "./.", ".|."):
        return fields, set(), "alt_not_confirmed_in_sample"
    tokens = re.split(r"[/|]", genotype)
    if any(not re.fullmatch(r"[0-9]{1,9}", token) or int(token) > alt_count for token in tokens):
        return fields, set(), "invalid_sample_genotype"
    return fields, set(map(int, tokens)), None


def impact_priority(row):
    terms = set(row.get("Consequence", "").split("&"))
    return next((2 - index for index, group in enumerate(IMPACT_GROUPS) if terms & group), 0)


def coding_distance(row):
    change = row.get("HGVSc") or ""
    if match := re.search(r"\bc\.\d+([+-]\d+)", change):
        return abs(int(match[1]))
    if re.search(r"\bc\.\d+\b", change) or re.fullmatch(r"[1-9]\d*(?:-[1-9]\d*)?", row.get("CDS_position") or ""):
        return 0
    return None


def frequency_fields(rows):
    frequencies = defaultdict(set)
    for row in rows:
        for field, raw in row.items():
            if field not in {"AF", "MAX_AF", "gnomAD_AF", "gnomADe_AF", "gnomADg_AF", "1000G_AF", "1KG_AF"} and (
                not re.fullmatch(r"gnomAD[eg]?_[A-Z][A-Z0-9_]*_AF|(?:1KG_|1000G_)?(?:AFR|AMR|EAS|EUR|SAS)_AF", field)
            ):
                continue
            for item in raw.split("&"):
                try:
                    value = float(item)
                except ValueError:
                    continue
                if 0 <= value <= 1:
                    frequencies[field].add(value)
    return {field: sorted(values) for field, values in sorted(frequencies.items())}


CLINVAR_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CLINVAR_RCV = r"RCV[0-9]{9}(?:\.[0-9]+)?"
REVIEWED_CLINVAR = {"practice guideline", "reviewed by expert panel",
                    "criteria provided, multiple submitters, no conflicts"}
RECESSIVE = "HP:0000007"


def variant_key(chrom, pos, ref, alt):
    """Trim shared padding locally. Do not shift through repeats without a reference."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return chrom.removeprefix("chr"), pos, ref, alt


def rcv_evidence(root, accession, assembly):
    assertion = root.find(".//ReferenceClinVarAssertion")
    if assertion is None:
        return
    identifier = assertion.find("ClinVarAccession")
    if identifier is None:
        return
    base, version = identifier.get("Acc"), identifier.get("Version", "")
    if base != accession.split(".")[0] or not version.isdecimal():
        return
    versioned = f"{base}.{version}"
    if "." in accession and versioned != accession:
        return
    germline = assertion.find("./Classifications/GermlineClassification")
    review = germline.findtext("ReviewStatus") if germline is not None else None
    if review not in REVIEWED_CLINVAR:
        return
    description = germline.find("Description")
    significance = (description.text or "").strip() if description is not None else ""
    if not significance:
        return
    traits = assertion.findall("./TraitSet[@Type='Disease']/Trait")
    measures = assertion.findall("./MeasureSet[@Type='Variant']/Measure")
    if len(traits) != 1 or len(measures) != 1:
        return
    ids = set()
    for xref in traits[0].findall("./Name/XRef"):
        namespace, value = xref.get("DB"), xref.get("ID", "")
        if namespace == "MONDO" and re.fullmatch(r"MONDO:[0-9]{7}", value):
            ids.add(value)
        elif namespace == "OMIM" and re.fullmatch(r"[0-9]{6}", value):
            ids.add(f"OMIM:{value}")
        elif namespace == "Orphanet" and re.fullmatch(r"[0-9]+", value):
            ids.add(f"ORPHA:{value}")
    if not ids:
        return
    evidence = {
        "source": "NCBI ClinVar", "accession": versioned, "url": f"https://www.ncbi.nlm.nih.gov/clinvar/{versioned}/",
        "disease_ids": sorted(ids), "significance": significance, "review_status": review,
        "last_evaluated": description.get("DateLastEvaluated"), "updated": identifier.get("DateUpdated"),
        "retrieved_on": datetime.now(timezone.utc).date().isoformat(),
    }
    for location in measures[0].findall(f"./SequenceLocation[@Assembly='{assembly}']"):
        chrom, pos, ref, alt = (location.get(field, "") for field in
                                ("Chr", "positionVCF", "referenceAlleleVCF", "alternateAlleleVCF"))
        if re.fullmatch(r"(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)", chrom) and re.fullmatch(r"[1-9][0-9]{0,8}", pos) and (
            ref != alt and all(re.fullmatch(r"[ACGT]+", allele) for allele in (ref, alt))
        ):
            yield variant_key(chrom, int(pos), ref, alt), evidence


def fetch_clinvar(accessions, assembly, *, get=None):
    if any(not re.fullmatch(CLINVAR_RCV, value) for value in accessions):
        raise ValueError("Only a public ClinVar RCV accession can be used for a live lookup.")
    lookup = load_helper("lookup")

    def http_get(url, params):
        with lookup.open_source(url, params) as response:
            return response.read(16_000_000)

    evidence, status = defaultdict(list), {}
    for accession in dict.fromkeys(accessions):
        try:
            raw = (get or http_get)(CLINVAR_EFETCH, {"db": "clinvar", "rettype": "clinvarset", "id": accession})
            rows = list(rcv_evidence(ElementTree.fromstring(raw), accession, assembly))
        except (lookup.SourceFailure, OSError, ElementTree.ParseError):
            status[accession] = "source_unavailable"
            continue
        status[accession] = "verified" if rows else "no_usable_record"
        for allele, row in rows:
            evidence[allele].append(row)
    return evidence, status


def clinvar_status(evidence):
    classifications = {row["significance"].strip().lower() for row in evidence}
    if not classifications:
        return "unverified"
    if classifications <= {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}:
        return "reviewed_pathogenic"
    if classifications <= {"benign", "likely benign", "benign/likely benign"}:
        return "reviewed_benign"
    return "unresolved_reviewed_evidence"


def disease_review(item, score, evidence, biallelic):
    """Keep ClinVar evidence on its exact disease hypothesis before ordering the allele."""
    gene_best = set(item["best_disease_ids"])
    rows = {row["disease_id"]: row for row in score.get("diseases", []) if row.get("disease_id")}
    for disease in gene_best:
        rows.setdefault(disease, {})
    review = []
    for disease, row in sorted(rows.items()):
        overlap = row.get("verified_overlap", item["verified_hpo_overlap"] if disease in gene_best else 0)
        if not overlap:
            continue
        conditions = {disease} | set(row.get("source_disease_ids", []))
        matching = [entry for entry in evidence if conditions.intersection(entry["disease_ids"])]
        modes = row.get("verified_inheritance_ids", [])
        inheritance = "not_evaluated"
        if set(modes) == {RECESSIVE} and biallelic is not None:
            inheritance = "biallelic_same_alt" if biallelic else "incomplete_or_unconfirmed_genotype"
        review.append({
            "disease_id": disease, "verified_hpo_overlap": overlap,
            "positive_hpo_ids": row.get("positive_hpo_ids", []),
            "gene_disease_assertions": row.get("gene_disease_assertions", []),
            "verified_inheritance_ids": modes, "inheritance_status": inheritance,
            "clinvar_status": clinvar_status(matching), "clinvar_evidence": matching,
        })

    nonbenign = [row for row in review if row["clinvar_status"] != "reviewed_benign"]
    eligible = [row for row in nonbenign if row["inheritance_status"] != "incomplete_or_unconfirmed_genotype"]
    overlap = max((row["verified_hpo_overlap"] for row in eligible), default=0)
    best = [row for row in eligible if row["verified_hpo_overlap"] == overlap]
    statuses = {row["clinvar_status"] for row in (best or nonbenign)}
    if review and not nonbenign:
        priority = "reviewed_benign"
    elif "reviewed_pathogenic" in statuses:
        priority = "reviewed_pathogenic"
    elif "unresolved_reviewed_evidence" in statuses:
        priority = "unresolved_reviewed_evidence"
    else:
        priority = "unverified"
    matched = [entry for entry in evidence if any(entry in row["clinvar_evidence"] for row in review)]
    unmatched = [entry for entry in evidence if entry not in matched]
    item.update(
        disease_review=review, variant_hpo_overlap=overlap,
        variant_best_disease_ids=[row["disease_id"] for row in best],
        variant_matched_hpo_ids=sorted({hpo for row in best for hpo in row["positive_hpo_ids"]}),
        clinvar_priority=priority,
        clinvar_evidence=matched, unmatched_clinvar_evidence=unmatched,
    )
    if nonbenign and not eligible:
        item["inheritance_review"] = {
            "disease_ids": [row["disease_id"] for row in nonbenign],
            "status": "incomplete_or_unconfirmed_genotype",
        }
    elif best and all(row["inheritance_status"] == "biallelic_same_alt" for row in best):
        item["inheritance_review"] = {
            "disease_ids": item["variant_best_disease_ids"], "status": "biallelic_same_alt",
        }


def rank_candidates(candidates):
    def sort_key(row):
        high, low = row["maximum_af"], row["minimum_af"]
        distance = row.get("coding_distance_bp")
        return (-row.get("variant_hpo_overlap", row.get("verified_hpo_overlap", 0)),
                -int(row.get("clinvar_priority") == "reviewed_pathogenic"),
                low if low is not None else float("inf"),
                high if high is not None else float("inf"),
                -row["impact_priority"], distance if distance is not None else float("inf"))

    ranked = sorted(candidates, key=sort_key)
    rank = 0
    previous = None
    for position, row in enumerate(ranked, 1):
        key = sort_key(row)
        if previous != key:
            rank = position
        row["review_order"] = rank
        previous = key
    if not ranked:
        reason = "No candidate passed the available gates."
    elif len(ranked) > 1 and sort_key(ranked[0]) == sort_key(ranked[1]):
        reason = "The leading candidates are tied on available evidence."
    else:
        reason = "Independent disease, allele and ACMG evidence is needed to designate a leading variant."
    return ranked, reason


def vcf_header(stream, sample, *, require_csq=True):
    metadata, fields, header_lines = {}, [], []
    seen_csq = False
    for line in stream:
        if line.startswith(("##reference=", "##assembly=", "##VEP=", "##fileformat=", "##contig=")):
            key, value = line[2:].strip().split("=", 1)
            if key != "fileformat":
                header_lines.append(line)
            if key != "contig":
                metadata[key] = value
            elif match := re.search(r"(?:^|,)assembly=([^,>]+)", value):
                metadata.setdefault("contig_assembly", match[1])
        elif line.startswith("##INFO=<ID=CSQ,"):
            if seen_csq:
                raise ValueError("The VCF header has duplicate CSQ definitions.")
            seen_csq = True
            match = re.search(r'Format:\s*([^"]+)"', line)
            if match:
                fields = match[1].strip().split("|")
                metadata["CSQ"] = fields
        elif line.startswith("#CHROM\t"):
            header = line.rstrip("\r\n").split("\t")
            if (header[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                    or len(header) < 10 or header[8] != "FORMAT"):
                raise ValueError("Upload a valid VCF with FORMAT and sample columns.")
            if require_csq and (len(fields) != len(set(fields)) or "Consequence" not in fields
                    or not {"SYMBOL", "Gene"} & set(fields) or not {"Allele", "ALLELE_NUM"} & set(fields)):
                raise ValueError("Upload a VEP-annotated VCF with a usable INFO/CSQ Format header.")
            samples = header[9:]
            if len(samples) != len(set(samples)):
                raise ValueError("The uploaded VCF has duplicate sample names.")
            if sample is None and len(samples) > 1:
                raise ValueError("Which sample column describes the reviewed subject?")
            if sample is not None and sample not in samples:
                raise ValueError("The selected sample is absent from the uploaded VCF.")
            lengths = {}
            if require_csq:
                assemblies, lengths = load_reporter().local_contig_lengths(header_lines)
                if len(assemblies) > 1:
                    raise ValueError("The stated reference assembly conflicts with the VCF header.")
            return metadata, fields, 9 + samples.index(sample or samples[0]), len(samples), lengths
        elif not line.startswith("#"):
            break
    raise ValueError("Upload a valid VCF with a #CHROM header and VEP INFO/CSQ annotations.")


def scan_panel_calls(stream, fields, sample_column, contig_lengths, genes, gene_ids, disease_scores, counts, unresolved):
    reporter = load_reporter()
    symbol_position = fields.index("SYMBOL") if "SYMBOL" in fields else len(fields)
    gene_position = fields.index("Gene") if "Gene" in fields else len(fields)
    for line in stream:
        if not line.strip():
            continue
        columns = line.rstrip("\r\n").split("\t")
        if len(columns) <= sample_column:
            raise ValueError("A VCF record is missing columns declared in its header.")
        chrom, pos, ids, ref, alt_values, qual, quality, info = columns[:8]
        pos = reporter.sequence_position(chrom, pos, ref, contig_lengths)
        if not alt_values:
            raise ValueError("A VCF record has an empty alternate allele field.")
        counts["vcf_records"] += 1
        alts = [] if alt_values == "." else alt_values.split(",")
        counts["alternate_alleles"] += len(alts)
        csq = reporter.csq_value(info)
        if not csq or csq == ".":
            counts["records_without_csq"] += 1
            continue
        annotations, allele_rows, missing_gene = defaultdict(list), defaultdict(list), set()
        aliases = reporter.allele_aliases(ref, alts)
        for raw in csq.split(","):
            values = raw.split("|")
            row = dict(zip(fields, values))
            index = reporter.allele_index(row, alts, aliases)
            if index is not None:
                allele_rows[index].append(row)
            symbol = values[symbol_position].upper() if symbol_position < len(values) else ""
            stable_id = values[gene_position].split(".")[0] if gene_position < len(values) else ""
            inferred_symbol = gene_ids.get(stable_id) or (stable_id if stable_id in genes else None)
            if (inferred_symbol and symbol not in ("", ".", inferred_symbol)
                    and (symbol in genes or inferred_symbol in genes)):
                unresolved.append({"chrom": chrom, "pos": pos, "ref": ref, "alts": alts,
                                   "gene": symbol, "gene_id": stable_id, "resolved_gene": inferred_symbol,
                                   "reason": "gene_assignment_conflict"})
                continue
            symbol = inferred_symbol or symbol
            if symbol in ("", ".") and quality == "PASS":
                if impact_priority(row) and index is not None and alts[index - 1] not in {"*", "<NON_REF>", "<*>"}:
                    missing_gene.add((index, stable_id, row.get("Feature") or "", row["Consequence"]))
            if symbol in genes:
                if index is None:
                    unresolved.append({"chrom": chrom, "pos": pos, "ref": ref, "alts": alts,
                                       "gene": symbol, "allele": row.get("Allele"), "allele_num": row.get("ALLELE_NUM"),
                                       "reason": "allele_assignment_conflict_or_ambiguity"})
                else:
                    annotations[index, symbol].append(row)
        if not annotations and not missing_gene:
            continue
        sample_fields, alleles, sample_problem = sample_call(columns[8], columns[sample_column], len(alts))
        if sample_problem is None:
            unresolved.extend(
                {"chrom": chrom, "pos": pos, "ref": ref, "alt": alts[index - 1], "allele_num": index,
                 "gene_id": stable_id or None, "transcript": feature or None, "consequence": consequence,
                 "vcf_id": ids, "genotype": sample_fields.get("GT"), "reason": "gene_identity_unresolved"}
                for index, stable_id, feature, consequence in sorted(missing_gene) if index in alleles
            )
        calls = []
        for (index, symbol), rows in annotations.items():
            alt = alts[index - 1]
            if alt in {"*", "<NON_REF>", "<*>"}:
                continue
            canonical = max(map(transcript_priority, rows))
            selected = [row for row in rows if transcript_priority(row) == canonical]
            def effect_order(row):
                distance = coding_distance(row)
                return (-impact_priority(row), distance if distance is not None else float("inf"))

            primary = min(selected, key=effect_order)
            if not impact_priority(primary):
                clinical = [row for row in rows if transcript_priority(row) == 2 and impact_priority(row)]
                if clinical:
                    primary = min(clinical, key=effect_order)
                    canonical = 2
            priority = impact_priority(primary)
            afs = frequency_fields(allele_rows[index])
            values = [value for frequencies in afs.values() for value in frequencies]
            hpo_ids = sorted({item["hpo_id"] for item in genes[symbol]})
            disease_score = disease_scores.get(symbol, {})
            item = {
                "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "vcf_id": ids,
                "genotype": sample_fields.get("GT"), "filter": quality, "gene": symbol,
                "sample_qc": {field: sample_fields[field] for field in ("FT", "DP", "GQ") if field in sample_fields},
                "transcript_type": ("unconfirmed", "VEP canonical", "MANE Plus Clinical", "MANE Select")[canonical],
                "transcript": primary.get("Feature") or None,
                "mane_select": primary.get("MANE_SELECT") if canonical == 3 else None,
                "hgvsc": primary.get("HGVSc") or None, "hgvsp": primary.get("HGVSp") or None,
                "coding_distance_bp": coding_distance(primary),
                "consequence": primary.get("Consequence"), "impact_priority": priority,
                "impact": primary.get("IMPACT"), "sift": primary.get("SIFT"), "polyphen": primary.get("PolyPhen"),
                "frequency_fields": afs, "minimum_af": min(values, default=None),
                "maximum_af": max(values, default=None), "hpo_ids": hpo_ids,
                "verified_hpo_overlap": disease_score.get("verified_overlap", 0),
                "best_disease_ids": disease_score.get("best_disease_ids", []),
                "clin_sig": primary.get("CLIN_SIG", ""),
                "csq": [{k: row[k] for k in EVIDENCE_FIELDS if row.get(k)} for row in rows],
                "evidence_sources": {"locus": "VCF CHROM, POS, ID, REF, ALT, FILTER", "genotype": "VCF FORMAT/GT",
                                     "effect": "VCF INFO/CSQ", "frequency": "VCF INFO/CSQ allele-matched fields",
                                     "phenotype": "Exact HPO per source disease mapping for this gene"},
            }
            call_info = {key: value for part in info.split(";") if "=" in part
                         for key, value in [part.split("=", 1)] if key in ("GENE", "EXPECTED_HGVSP", "EXPECTED_HGVSC")}
            calls.append({"item": item, "index": index, "carried": index in alleles,
                          "sample_problem": sample_problem, "canonical": canonical,
                          "call": {"sample": sample_fields, "alt_index": index, "alt_count": len(alts),
                                   "info": call_info, "qual": qual}})
        yield calls


def reporter_calls(stream, genes, *, sample, gene_ids=None):
    _, fields, sample_column, _, lengths = vcf_header(stream, sample)
    for calls in scan_panel_calls(stream, fields, sample_column, lengths, genes, gene_ids or {}, {}, Counter(), []):
        for call in calls:
            if call["item"]["filter"] == "PASS" and call["carried"] and not call["sample_problem"]:
                yield call


def triage_vcf(stream, genes, *, sample=None, max_af=None, gene_ids=None, disease_scores=None, reporter_failures=None, clinvar=None):
    metadata, fields, sample_column, sample_count, lengths = vcf_header(stream, sample)
    gene_ids = gene_ids or {}
    disease_scores = disease_scores or {}
    reporter_failures = reporter_failures or {}
    clinvar = clinvar or {}
    counts = Counter(dict.fromkeys((
        "vcf_records", "alternate_alleles", "gene_matched_alleles", "qc_carried_alleles",
        "canonical_alleles", "functional_alleles", "frequency_measured_alleles",
        "rarity_passed_alleles", "phenotype_matched_alleles", "shortlisted_alleles", "verified_disease_overlap_alleles",
        "unresolved_csq_annotations", "records_without_csq", "reporter_blocked_alleles", "disease_reconciliation_alleles",
    ), 0))
    shortlist, set_aside, unresolved, recessive_pending, reconciliation = [], [], [], [], []
    for calls in scan_panel_calls(stream, fields, sample_column, lengths, genes, gene_ids, disease_scores, counts, unresolved):
        stages = defaultdict(set)
        for row in calls:
            item, index = row["item"], row["index"]
            stages["gene_matched_alleles"].add(index)
            key = (item["chrom"], item["pos"], item["ref"], item["alt"], item["gene"])
            issues = reporter_failures.get(key)
            if issues:
                item["reporter_audit_violations"] = issues
                stages["reporter_blocked_alleles"].add(index)
            measured = item["maximum_af"] is not None
            disease_score = disease_scores.get(item["gene"], {})
            variant = variant_key(item["chrom"], item["pos"], item["ref"], item["alt"])
            biallelic = None
            if row["carried"]:
                genotype = re.split(r"[/|]", item["genotype"])
                biallelic = len(genotype) == 2 and all(int(allele) == index for allele in genotype)
            disease_review(item, disease_score, clinvar.get(variant, []), biallelic)
            drops = (
                (0, "site_filter_not_pass", item["filter"] != "PASS"),
                (0, row["sample_problem"], row["sample_problem"] is not None),
                (0, "alt_not_confirmed_in_sample", not row["carried"]),
                (0, "reporter_self_audit", bool(issues)),
                (1, "noncanonical_or_unconfirmed_transcript", not row["canonical"]),
                (2, "no_plausible_canonical_protein_impact", not item["impact_priority"]),
                (3, "frequency_above_supplied_cutoff", max_af is not None and measured and item["maximum_af"] > max_af),
                (4, "reviewed_benign_for_matched_disease", item["clinvar_priority"] == "reviewed_benign"),
            )
            drop = next(((tier, reason) for tier, reason, failed in drops if failed), None)
            if drop is None or drop[0] > 0:
                stages["qc_carried_alleles"].add(index)
            if drop is None or drop[0] > 1:
                stages["canonical_alleles"].add(index)
            if drop is None or drop[0] > 2:
                stages["functional_alleles"].add(index)
                if measured:
                    stages["frequency_measured_alleles"].add(index)
            if (drop is None or drop[0] > 3) and max_af is not None and measured:
                stages["rarity_passed_alleles"].add(index)
            needs_reconciliation = (drop is None or drop[0] > 0) and any(
                clinvar_status([assertion]) == "reviewed_pathogenic" for assertion in item["unmatched_clinvar_evidence"]
            )
            if needs_reconciliation:
                stages["disease_reconciliation_alleles"].add(index)
                reconciliation.append({**item, "reason": "clinvar_disease_needs_reconciliation"})
                if drop is None and item["clinvar_priority"] != "reviewed_pathogenic":
                    continue
            if drop:
                if drop[0] == 2 and "intronic_variant" in (item["consequence"] or "").split("&"):
                    item["reason_detail"] = "Intronic without a plausible coding or splice effect on the selected transcript."
                set_aside.append({**item, "tier": drop[0], "reason": drop[1]})
                continue
            if item["variant_hpo_overlap"]:
                stages["phenotype_matched_alleles"].add(index)
                stages["verified_disease_overlap_alleles"].add(index)
            if item.get("inheritance_review", {}).get("status") == "incomplete_or_unconfirmed_genotype":
                recessive_pending.append(item)
                continue
            stages["shortlisted_alleles"].add(index)
            shortlist.append({
                **item, "tier": 5, "frequency_status": "unavailable" if not measured else
                ("within_supplied_cutoff" if max_af is not None else "measured_without_cutoff"),
                "acmg": acmg_assessment(),
                "acmg_applied": [],
            })
        counts.update({key: len(indices) for key, indices in stages.items()})
    possible_pairs = defaultdict(set)
    for item in [*shortlist, *recessive_pending]:
        allele = variant_key(item["chrom"], item["pos"], item["ref"], item["alt"])
        for hypothesis in item["disease_review"]:
            if (hypothesis["inheritance_status"] == "incomplete_or_unconfirmed_genotype"
                    and hypothesis["clinvar_status"] != "reviewed_benign"):
                possible_pairs[item["gene"], hypothesis["disease_id"]].add(allele)
    for item in recessive_pending:
        if any(len(possible_pairs[item["gene"], disease]) > 1 for disease in item["inheritance_review"]["disease_ids"]):
            reason = "recessive_second_allele_or_phase_needs_review"
        else:
            reason = "recessive_single_allele"
        set_aside.append({**item, "tier": 4, "reason": reason})
    ranked, cannot_decide = rank_candidates(shortlist)
    if not ranked and reconciliation:
        cannot_decide = "Reviewed allele evidence needs disease reconciliation before ranking."
    counts["unresolved_csq_annotations"] = len(unresolved)
    result_counts = dict(counts)
    if max_af is None:
        result_counts["rarity_passed_alleles"] = None
    return {"vcf_annotation": metadata, "sample_count": sample_count, "counts": result_counts,
            "shortlist": ranked, "set_aside": set_aside, "unresolved_csq": unresolved,
            "disease_reconciliation": reconciliation, "cannot_decide": cannot_decide,
            "leading_variant": None}


def acmg_assessment():
    missing = "Not assessable from this VCF."
    contexts = {
        "PVS1": "Verify exact disease, loss-of-function mechanism, relevant transcript, and NMD or splice outcome.",
        "PM2": "Verify allele-specific coverage, ancestry and an applicable threshold. ClinGen SVI defaults to supporting strength.",
        "PP4": "Requires independently assessed specificity for an exact disease, beyond a gene-level phenotype match.",
        "PS1": "Requires a verified pathogenic same-amino-acid comparator, transcript compatibility and splice review.",
        "BA1": "Requires a verified allele frequency, appropriate population evidence and review of exceptions.",
        "BS1": "Requires an applicable disease-specific threshold and verified frequency evidence.",
        "PP5": "ClinVar labels are recorded as source evidence. ClinGen recommends retiring this criterion.",
        "BP6": "ClinVar labels are recorded as source evidence. ClinGen recommends retiring this criterion.",
    }
    codes = "PVS1 PS1 PS2 PS3 PS4 PM1 PM2 PM3 PM4 PM5 PM6 PP1 PP2 PP3 PP4 PP5 BA1 BS1 BS2 BS3 BS4 BP1 BP2 BP3 BP4 BP5 BP6 BP7"
    return {code: f"{missing} {contexts.get(code, 'Requires independently reviewed evidence for this allele and disease.')}"
            for code in codes.split()}


def pedigree_review(review, sample_count):
    pedigree = review.get("pedigree")
    if not pedigree:
        return {"status": "single sample, no pedigree" if sample_count == 1 else "no pedigree supplied"}
    members = pedigree["members"]
    ids = {member["id"] for member in members}
    findings = []
    for position, finding in enumerate(review["findings"], 1):
        if finding.get("individual_id") not in ids:
            continue
        term = finding.get("hpo") or {}
        verified = finding.get("resolution") == "matched" and term.get("verified_on") and term.get("verified_version")
        findings.append({"finding": position, "individual_id": finding["individual_id"], "status": finding.get("status"),
                         "evidence": finding["evidence"], "hpo": term if verified else None})
    return {"status": "pedigree provided; segregation not inferred", "members": members,
            "relationships": pedigree["relationships"], "changes": pedigree["changes"], "findings": findings}


def render_variant_review(result, display):
    def term_label(identifier):
        return display(labels.get(identifier, identifier)) + " (" + display(identifier) + ")"

    labels = {term["id"]: term["label"] for term in result["hpo"]}
    annotation = result["clinical_variant_reporter"]
    counts = result["counts"]
    lines = ["# Kash-Gen variant review", "", result["disclaimer"], "",
             "Research and hackathon prioritisation. Every result requires clinician review.", "",
             "## Confirmed gene list", ""]
    for gene in result["selected_genes"]:
        evidence = result["genes"][gene]
        lines.append(f"- **{display(gene)}**")
        if not evidence:
            lines.append("  - User-supplied gene. No association was found for the confirmed HPO terms.")
        for row in evidence:
            if row.get("source") == "OMIM":
                lines.append(f"  - {term_label(row['hpo_id'])} → {display(row['disease_id'])} → "
                             f"{display(row['gene_id'])}, OMIM mapping key 3.")
            else:
                lines.append(f"  - {term_label(row['hpo_id'])} → {display(row['disease_id'])} → "
                             f"NCBIGene:{display(row['ncbi_gene_id'])}, from HPO genes_to_phenotype.")
    lines.extend(["", "## Counts and annotation sources", "",
                  f"- Assembly **{display(annotation['assembly'])}**. [VCF CSQ field definitions]({VEP_FORMAT})"])
    if ontology := result["evidence_sources"].get("ontology"):
        lines.append(f"- HPO release {display(ontology.get('version'))}, "
                     f"validated {display(ontology.get('checked_on'))}.")
    if association := result["evidence_sources"].get("hpo_genes"):
        lines.append(f"- HPO gene associations: {display(association.get('url'))}, "
                     f"release {display(association.get('version'))}, checked {display(association.get('checked_on'))}.")
    for key, value in annotation["source_versions"].items():
        lines.append(f"- VCF header {display(key)} release — {display(value)}")
    if result["af_cutoff"]["maximum"] is not None:
        lines.append(f"- Rarity threshold {display(result['af_cutoff']['maximum'])}. "
                     f"Source and scope — {display(result['af_cutoff']['source'])}.")
    for key, title in (
        ("vcf_records", "Input VCF records"), ("alternate_alleles", "Input ALT alleles"),
        ("gene_matched_alleles", "After approved gene filter"), ("qc_carried_alleles", "After sample and Reporter QC"),
        ("canonical_alleles", "After transcript filter"), ("functional_alleles", "After function filter"),
        ("frequency_measured_alleles", "With frequency recorded"), ("rarity_passed_alleles", "After rarity filter"),
        ("phenotype_matched_alleles", "With verified same-disease phenotype support"),
        ("disease_reconciliation_alleles", "With ClinVar disease reconciliation pending"),
        ("shortlisted_alleles", "Final unique ranked ALT alleles"),
    ):
        count = counts[key]
        lines.append(f"- {title} — **{count if count is not None else 'not assessed (no applicable cutoff)'}**")
    lines.extend(["", "## Ranked variants", "", f"**Cannot decide.** {result['cannot_decide']}", "",
                  f"ACMG assessments use the [ACMG/AMP framework]({ACMG_FRAMEWORK}), "
                  f"[PVS1 guidance]({PVS1_GUIDANCE}), and [PM2 guidance]({PM2_GUIDANCE})."])
    for row in result["shortlist"]:
        locus = f"{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}"
        hpo = ", ".join(map(term_label, row["variant_matched_hpo_ids"])) or "No verified same-disease phenotype match"
        af = ", ".join(f"{display(field)}={display(values)}" for field, values in row["frequency_fields"].items())
        csq_evidence = sorted({f"{key}={csq[key]}" for csq in row["csq"]
                               for key in ("CLIN_SIG", "GENE_PHENO", "PHENO", "Existing_variation", "CLNREVSTAT", "CLNDISDB")
                               if key in csq})
        lines.extend(["", f"### Review group {row['review_order']} · {display(row['gene'])} · {display(locus)}", "",
                      f"- VCF genotype {display(row['genotype'])}. VCF ID {display(row['vcf_id'])}.",
                      f"- CSQ transcript {display(row['transcript'] or 'unavailable')} ({display(row['transcript_type'])}). "
                      f"HGVSc {display(row['hgvsc'] or 'unavailable')}. HGVSp {display(row['hgvsp'] or 'unavailable')}.",
                      f"- CSQ consequence {display(row['consequence'])}. Coding distance "
                      f"{display(row['coding_distance_bp']) if row['coding_distance_bp'] is not None else 'unavailable'} bp "
                      "from CSQ HGVSc or CDS position.",
                      f"- CSQ population frequencies — {af or 'not supplied'}. "
                      f"Minimum {display(row['minimum_af'])} and maximum {display(row['maximum_af'])}.",
                      f"- HPO disease evidence — {hpo}. Eligible disease IDs {display(', '.join(row['variant_best_disease_ids']) or 'none verified')}.",
                      f"- VCF disease annotations — {display(', '.join(csq_evidence) or 'not supplied')}. Tier {row['tier']}."])
        for evidence in row["clinvar_evidence"] + row["unmatched_clinvar_evidence"]:
            accession = evidence["accession"]
            lines.append(f"- ClinVar [{accession}](https://www.ncbi.nlm.nih.gov/clinvar/{accession}/) — "
                         f"{display(evidence['significance'])}, {display(evidence.get('review_status'))}, "
                         f"{display(', '.join(evidence['disease_ids']))}, retrieved {display(evidence.get('retrieved_on'))}.")
        lines.append("- ACMG/AMP applied — none from the available VCF evidence. Per-criterion status in the review JSON.")
        lines.extend(f"  - {code} — {display(row['acmg'][code])}" for code in ("PVS1", "PM2", "PP4"))
    lines.extend(["", "## Set aside and reconciliation", ""])
    for row in result["set_aside"] + result["disease_reconciliation"]:
        locus = f"{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}"
        lines.append(f"- {display(row['gene'])} {display(locus)} "
                     f"— {display(row.get('reason_detail', row['reason']))}. Tier {row.get('tier', 'pending')}.")
    lines.extend(["", "## Pedigree", "", display(result["pedigree"]["status"])])
    if result["pedigree"].get("members"):
        lines.append("Coded individuals, relationships, findings, original evidence and changes are in the review JSON.")
    return "\n".join(lines) + "\n"


def open_vcf(path):
    if not path.name.lower().endswith((".vcf", ".vcf.gz")):
        raise ValueError("Upload a .vcf or .vcf.gz.")
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8")


@cache
def load_reporter():
    path = Path(__file__).resolve().parents[2] / "clinical-variant-reporter" / "clinical_variant_reporter.py"
    if not path.is_file():
        raise ValueError("Install the bundled Clinical Variant Reporter integration in this ClawBio checkout.")
    spec = importlib.util.spec_from_file_location("kash_gen_clinical_variant_reporter", path)
    reporter = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = reporter
    spec.loader.exec_module(reporter)
    if not hasattr(reporter, "run_local_review"):
        raise ValueError("Apply the bundled Clinical Variant Reporter integration patch before running Part 2.")
    return reporter


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--approved", action="store_true", help="Explicit user opt-in to Part 2")
    parser.add_argument("--approval", type=Path, help="Local Part 2 approval bound to this review, file and sample")
    parser.add_argument("--review", type=Path, required=True, help="Completed Part 1 review JSON")
    parser.add_argument("--vcf", type=Path, required=True, help="Local .vcf or .vcf.gz")
    parser.add_argument("--output", type=Path, required=True, help="New JSON output in the approved workspace")
    parser.add_argument("--sample", help="Subject sample column when the VCF has multiple samples")
    parser.add_argument("--gene-list", required=True, type=Path)
    parser.add_argument("--gene-approval", required=True, type=Path)
    parser.add_argument("--assembly", choices=("GRCh37", "GRCh38"))
    parser.add_argument("--reannotated-vcf", type=Path, help="Numbered VEP copy of the approved VCF")
    parser.add_argument("--vep", help="Local Ensembl VEP executable")
    parser.add_argument("--vep-cache", type=Path)
    parser.add_argument("--vep-fasta", type=Path)
    parser.add_argument("--vep-release", type=int)
    parser.add_argument("--clinvar-rcv", action="append", default=[],
                        help="Approved public condition-level ClinVar accession to query (repeatable).")
    parser.add_argument("--max-af", type=float, help="Applicable evidence-based research AF cutoff")
    parser.add_argument("--af-source", help="Public source and scope for the optional allele-frequency cutoff")
    args = parser.parse_args()
    if not args.approved or args.approval is None:
        parser.error("Get explicit user opt-in and matching local approval before starting Part 2.")
    if not args.vcf.name.lower().endswith((".vcf", ".vcf.gz")):
        parser.error("Upload a VEP-annotated .vcf or .vcf.gz.")
    if args.reannotated_vcf and not args.reannotated_vcf.name.lower().endswith((".vcf", ".vcf.gz")):
        parser.error("The reannotated copy must be a .vcf or .vcf.gz.")
    if (args.max_af is None) != (args.af_source is None) or (
        args.max_af is not None and not 0 <= args.max_af <= 1
    ):
        parser.error("Provide both an applicable cutoff between 0 and 1 and its public evidence source.")
    if any(not re.fullmatch(CLINVAR_RCV, accession) for accession in args.clinvar_rcv):
        parser.error("Only a public ClinVar RCV accession can be used for a live lookup.")
    if args.output.exists():
        parser.error("Choose a new output file inside the approved workspace.")
    markdown = args.output.with_name(args.output.stem + "-report.md")
    if markdown.exists():
        parser.error("Choose a new output file for the variant report.")
    session = load_helper("case_session")
    try:
        review_raw, gene_raw = args.review.read_bytes(), args.gene_list.read_bytes()
        choice = session.gene_list_payload(review_raw, gene_raw)
        session.require(session.read_json(args.gene_approval), "gene-list", choice)
        proposal = json.loads(gene_raw)
        approval = session.read_json(args.approval)
        if not isinstance(approval, dict) or approval.get("kind") != "variant":
            raise ValueError("A matching Part 2 approval is required.")
        sample = args.sample or approval.get("sample")
        binding = session.variant_payload(review_raw, args.vcf, sample, proposal.get("named_disease"),
                                          choice["gene_list_sha256"])
        session.require({k: v for k, v in approval.items() if k != "sample"}, "variant", binding)
        genes = {gene: proposal["selected_gene_links"].get(gene, []) for gene in proposal["selected_genes"]}
        identifiers = proposal["gene_identifiers"]
        evidence = proposal["gene_disease_evidence"]
        scores = {gene: evidence["by_symbol"][gene] for gene, links in genes.items()
                  if links and gene in evidence["by_symbol"]}
        reporter = load_reporter()
        report_dir = args.output.with_name(args.output.stem + "-reporter")
        if report_dir.exists() and any(report_dir.iterdir()):
            raise ValueError("Choose a new variant output path for the Reporter artifacts.")
        annotated, annotation = reporter.prepare_local_vcf(
            args.vcf, report_dir, sample=sample, assembly=args.assembly, vep=args.vep, cache=args.vep_cache,
            fasta=args.vep_fasta, release=args.vep_release, reannotated_vcf=args.reannotated_vcf,
        )
        if "annotated_vcf_sha256" not in annotation:
            annotation["annotated_vcf_sha256"] = session.file_digest(annotated)
        replay = [sys.executable, str(Path(__file__).resolve()), "--approved", "--approval", str(args.approval),
                  "--review", str(args.review), "--gene-list", str(args.gene_list), "--gene-approval", str(args.gene_approval),
                  "--vcf", str(args.vcf), "--sample", sample, "--output", str(args.output.with_name(args.output.stem + "-replay.json"))]
        for flag, value in (("--assembly", args.assembly), ("--reannotated-vcf", args.reannotated_vcf),
                            ("--vep", args.vep), ("--vep-cache", args.vep_cache),
                            ("--vep-fasta", args.vep_fasta), ("--vep-release", args.vep_release),
                            ("--max-af", args.max_af), ("--af-source", args.af_source)):
            if value is not None:
                replay.extend((flag, str(value)))
        for accession in args.clinvar_rcv:
            replay.extend(("--clinvar-rcv", accession))
        with open_vcf(annotated) as stream:
            failures = reporter.run_local_review(
                reporter_calls(stream, genes, sample=sample, gene_ids=identifiers),
                report_dir, annotated, annotation, shlex.join(replay), sorted(genes),
            )
        clinvar, clinvar_status = fetch_clinvar(args.clinvar_rcv, annotation["assembly"]) if args.clinvar_rcv else ({}, {})
        with open_vcf(annotated) as stream:
            result = triage_vcf(stream, genes, sample=sample, max_af=args.max_af, gene_ids=identifiers,
                                disease_scores=scores, reporter_failures=failures, clinvar=clinvar)
        if session.file_digest(args.vcf) != binding["vcf_sha256"]:
            raise ValueError("The VCF changed during processing. Confirm the new file before retrying.")
        if annotated != args.vcf and session.file_digest(annotated) != annotation["annotated_vcf_sha256"]:
            raise ValueError("The annotated VCF changed during review. Retry with a fresh output path.")
        export = load_helper("export_review")
        result.update(
            hpo=proposal["hpo"], hpo_pending=proposal["hpo_pending"],
            hpo_without_gene_links=proposal["hpo_without_gene_links"], genes=genes,
            generated_gene_union=proposal["genes"], selected_genes=sorted(genes), gene_list_origin=proposal["origin"],
            unresolved_gene_links=proposal["unresolved_gene_links"],
            gene_source=proposal["gene_source"], gene_source_details=evidence["sources"].get("hpo_genes") or evidence["sources"].get("omim"),
            gene_disease_evidence=evidence,
            clinical_variant_reporter={"status": "completed", "report": f"{report_dir.name}/report.md",
                                       "result": f"{report_dir.name}/result.json", **annotation},
            acmg_guidance={"PVS1": PVS1_GUIDANCE, "PM2": PM2_GUIDANCE},
            evidence_sources={"vcf_csq": VEP_FORMAT, "acmg": ACMG_FRAMEWORK, **evidence["sources"]},
            named_disease_evidence=proposal["named_disease_evidence"],
            clinvar_lookup={"status": "checked" if clinvar_status else "no_approved_public_accessions",
                            "accessions": clinvar_status},
            af_cutoff={"maximum": args.max_af, "source": args.af_source},
            case_id=binding["case_id"],
            input_checksums={k: binding[k] for k in ("review_sha256", "gene_list_sha256", "vcf_sha256")},
            pedigree=pedigree_review(json.loads(review_raw), result["sample_count"]),
            needs_clinician_review=True, disclaimer=export.DISCLAIMER,
        )
        report = render_variant_review(result, export.display)
        with args.output.open("x", encoding="utf-8") as destination:
            json.dump(result, destination, ensure_ascii=False, indent=2)
            destination.write("\n")
        with markdown.open("x", encoding="utf-8") as destination:
            destination.write(report)
    except (OSError, EOFError):
        parser.error("The review, VCF or result path could not be read or written.")
    except (ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

