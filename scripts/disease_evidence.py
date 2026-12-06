"""Join live phenotype and curation evidence without pooling across diseases."""

from collections import defaultdict
import csv
from datetime import date
import hashlib
import io
from itertools import dropwhile
import re
from tempfile import TemporaryFile

HPO_PROJECT = "obophenotype/human-phenotype-ontology"
MONDO_PROJECT = "monarch-initiative/mondo"
SUPPORTING = {"definitive", "strong", "moderate"}
OPPOSING = {"disputed", "refuted", "no known disease relationship"}


def latest_tag(lookup, project):
    record = lookup.get_json(f"https://api.github.com/repos/{project}/releases/latest")
    tag = record.get("tag_name", "")
    if not isinstance(tag, str) or not re.fullmatch(r"v\d{4}-\d{2}-\d{2}", tag):
        raise ValueError(f"Could not identify the live release tag for {project}.")
    return tag


def fetch_table(open_source, url, label, parse, version=None):
    digest = hashlib.sha256()
    total = 0
    with open_source(url, timeout=30) as response, TemporaryFile() as file:
        modified = response.headers.get("Last-Modified")
        size = response.headers.get("Content-Length")
        for block in iter(lambda: response.read(1024 * 1024), b""):
            total += len(block)
            if total > 128 * 1024 * 1024:
                raise ValueError(f"The {label} reference exceeded its download limit.")
            digest.update(block)
            file.write(block)
        if size and total != int(size):
            raise OSError(f"The {label} reference was truncated.")
        file.seek(0)
        with io.TextIOWrapper(file, encoding="utf-8-sig", newline="") as stream:
            result = parse(stream)
    return {
        "source": label, "url": url, "version": version or modified,
        "last_modified": modified, "sha256": digest.hexdigest(), "checked_on": date.today().isoformat(),
        "status": "ok",
    }, result


def active_obo_ids(stream, query_ids):
    active = set()
    id = None
    obsolete = False
    term_stanza = False
    for line in stream:
        line = line.strip()
        if line.startswith("["):
            if term_stanza and id in query_ids and not obsolete:
                active.add(id)
            term_stanza = line == "[Term]"
            id, obsolete = None, False
        elif term_stanza and line.startswith("id: "):
            id = line[4:]
        elif term_stanza and line.startswith("is_obsolete: true"):
            obsolete = True
    if term_stanza and id in query_ids and not obsolete:
        active.add(id)
    return active


def disease_id(value):
    prefix, sep, accession = (value or "").strip().partition(":")
    if not sep or not accession:
        return ""
    prefix = prefix.upper()
    prefix = {"ORPHANET": "ORPHA", "MIM": "OMIM"}.get(prefix, prefix)
    return f"{prefix}:{accession}"


def read_tsv(stream, required):
    reader = csv.DictReader(dropwhile(lambda line: line.startswith("#") or not line.strip(), stream), delimiter="\t")
    if not set(required).issubset(reader.fieldnames or []):
        raise ValueError("Unrecognized evidence table header.")
    return reader


def parse_hpoa(stream, ids):
    fields = ("database_id", "hpo_id", "qualifier", "reference", "evidence", "onset", "frequency")
    annotations = defaultdict(list)
    for row in read_tsv(stream, fields):
        disease, hpo = disease_id(row["database_id"]), row["hpo_id"]
        if not disease or hpo not in ids:
            continue
        frequency = (row["frequency"] or "").strip()
        negated = ((row["qualifier"] or "").strip().upper() == "NOT" or frequency == "HP:0040285"
                   or bool(re.fullmatch(r"0+(?:\.0+)?(?:\s*%|\s*/\s*[1-9][0-9]*)?", frequency)))
        claim = {"source_disease_id": disease, "hpo_id": hpo, "match": "exact", "negated": negated,
                 "frequency": frequency if frequency not in {"", "-", "NA"} else None}
        for field in ("reference", "evidence", "onset", "biocuration"):
            claim[field] = row.get(field) or None
        annotations[disease, hpo].append(claim)
    return annotations


def parse_mondo(stream):
    fields = ("subject_id", "predicate_id", "object_id")
    mapped = defaultdict(dict)
    for row in read_tsv(stream, fields):
        subject = disease_id(row["subject_id"])
        target = disease_id(row["object_id"])
        if (row["predicate_id"] == "skos:exactMatch" and re.fullmatch(r"MONDO:\d{7}", subject)
                and target.startswith(("OMIM:", "ORPHA:"))):
            mapped[target].setdefault(subject, {field: row[field] for field in fields} | {
                "mapping_justification": row.get("mapping_justification"),
            })
    return {target: next(iter(rows.values())) for target, rows in mapped.items() if len(rows) == 1}


def canonical_disease(disease, mapping):
    match = mapping.get(disease)
    return disease_id(match["subject_id"]) if match else disease


def stable_gene_ids(identifiers):
    return {symbol: id for id, symbol in identifiers.items() if id.startswith("HGNC:")}


def canonical_gene(symbol, ncbi, identifiers, hgnc):
    ncbi_id = f"NCBIGene:{ncbi}" if ncbi else None
    if ncbi_id:
        approved_symbol = identifiers.get(ncbi_id)
        return hgnc.get(approved_symbol, ncbi_id)
    return hgnc.get(symbol)


def curation_status(assertions):
    if not assertions:
        return "no_exact_curation", []
    by_mode = defaultdict(set)
    for row in assertions:
        mode = row.get("moi_curie") or ""
        if not re.fullmatch(r"HP:\d{7}", mode) or mode == "HP:0000005":
            mode = ""
        by_mode[mode].add((row.get("classification_title") or "").strip().casefold())
    supported = [mode for mode, classes in by_mode.items() if mode and classes & SUPPORTING]
    usable = sorted(mode for mode in supported if not (by_mode[mode] | by_mode.get("", set())) & OPPOSING)
    if usable:
        return "supported", usable
    if supported:
        return "conflicting", []
    if any(classes & OPPOSING for classes in by_mode.values()):
        return "opposed", []
    return "insufficient", []


def gene_evidence(genes, annotations, mapping, curations, identifiers, *, curation_available=True):
    hgnc = stable_gene_ids(identifiers)
    grouped_annotations = defaultdict(list)
    for (disease, hpo), rows in annotations.items():
        grouped_annotations[canonical_disease(disease, mapping), hpo].extend(rows)

    grouped_curations = defaultdict(list)
    for row in curations:
        primary = disease_id(row["disease_curie"])
        original = disease_id(row.get("disease_original_curie"))
        canonical = canonical_disease(primary, mapping)
        # GenCC sometimes normalizes a submitted disease to another grouping.
        # Index the submitted ID directly, and merge it only through an exact mapping.
        if original:
            submitted = canonical_disease(original, mapping)
            if submitted != canonical:
                canonical = submitted
        if canonical:
            grouped_curations[row["gene_curie"], canonical].append({
                **row, "matched_disease_id": canonical,
                "disease_mapping": mapping.get(original or primary),
            })

    records, groups, recorded = [], {}, set()
    symbols_by_id = defaultdict(set)
    groups_by_symbol = defaultdict(set)
    for symbol, links in genes.items():
        for link in links:
            source_disease = disease_id(link.get("disease_id"))
            hpo = link["hpo_id"]
            gene = canonical_gene(symbol, link.get("ncbi_gene_id"), identifiers, hgnc)
            disease = canonical_disease(source_disease, mapping)
            group_key = (gene or f"unresolved:{symbol}", disease)
            groups_by_symbol[symbol].add(group_key)
            if gene:
                symbols_by_id[gene].add(symbol)
            key = (group_key, source_disease, hpo)
            if key in recorded:
                continue
            recorded.add(key)
            if group_key not in groups:
                assertions = grouped_curations.get((gene, disease), [])
                status, modes = curation_status(assertions)
                if not curation_available:
                    status = "source_unavailable"
                elif not gene or not disease:
                    status = "unresolved_identifier"
                groups[group_key] = {
                    "gene_id": gene, "disease_id": disease, "gene_disease_status": status,
                    "verified_inheritance_ids": modes, "gene_disease_assertions": assertions,
                    "positive_hpo_ids": set(), "source_disease_ids": set(),
                }
            group = groups[group_key]
            group["source_disease_ids"].add(source_disease)
            observations = grouped_annotations.get((disease, hpo), [])
            signs = {row["negated"] for row in observations}
            phenotype_status = {
                frozenset(): "missing", frozenset({False}): "positive",
                frozenset({True}): "negative", frozenset({True, False}): "conflicting",
            }[frozenset(signs)]
            if phenotype_status == "positive":
                group["positive_hpo_ids"].add(hpo)
            records.append({
                "gene_id": gene, "gene_symbol": identifiers.get(gene, symbol),
                "source_disease_id": source_disease, "disease_id": disease,
                "hpo_id": hpo, "match": "exact", "phenotype_status": phenotype_status,
                "phenotype_evidence": observations, "disease_mapping": mapping.get(source_disease),
                "gene_disease_status": group["gene_disease_status"],
            })

    for key, group in groups.items():
        positive = sorted(group["positive_hpo_ids"])
        groups[key] = {
            **group, "positive_hpo_ids": positive, "source_disease_ids": sorted(group["source_disease_ids"]),
            "verified_overlap": len(positive) if group["gene_disease_status"] == "supported" else 0,
        }
    by_symbol = {}
    for symbol in genes:
        diseases = [groups[key] for key in sorted(groups_by_symbol[symbol])]
        score = max((entry["verified_overlap"] for entry in diseases), default=0)
        by_symbol[symbol] = {
            "verified_overlap": score, "diseases": diseases,
            "best_disease_ids": sorted({entry["disease_id"] for entry in diseases if score and entry["verified_overlap"] == score}),
        }
    return {"records": records, "by_symbol": by_symbol,
            "symbols_by_gene_id": {id: sorted(symbols) for id, symbols in sorted(symbols_by_id.items())}}


def collect(lookup, stage, active, enrichment):
    tag = latest_tag(lookup, HPO_PROJECT)
    base = f"https://github.com/{HPO_PROJECT}/releases/download/{tag}/"
    sources = {}

    def fetch(key, url, label, parse, version=None, *, optional=False):
        try:
            sources[key], data = fetch_table(lookup.open_source, url, label, parse, version)
            return data
        except (lookup.SourceFailure, OSError, ValueError, csv.Error) as exc:
            if not optional:
                raise ValueError(f"The live {label} reference is unavailable or invalid.") from exc
            sources[key] = {"source": label, "status": "unavailable", "url": url,
                            "version": version, "checked_on": date.today().isoformat()}
            return None

    current = fetch("ontology", base + "hp.obo", "HPO", lambda f: active_obo_ids(f, active), tag)
    if not current:
        raise ValueError("None of the subject’s HPO IDs are active in the pinned live HPO release.")
    unresolved = []
    genes = fetch("hpo_genes", base + "genes_to_phenotype.txt", "HPO genes_to_phenotype",
                  lambda f: stage.phenotype_genes(f, current, unresolved), tag)
    identifiers = fetch("hgnc", stage.HGNC, "HGNC approved genes", stage.hgnc_ids)
    stage.add_disease_links(genes, enrichment, {id: active[id] for id in current}, identifiers)
    annotations = fetch("hpo_annotations", base + "phenotype.hpoa", "HPO disease annotations",
                        lambda f: parse_hpoa(f, current), tag, optional=True)
    try:
        mondo_tag = latest_tag(lookup, MONDO_PROJECT)
    except (lookup.SourceFailure, ValueError):
        mondo_tag = None
    if mondo_tag:
        url = f"https://raw.githubusercontent.com/{MONDO_PROJECT}/{mondo_tag}/src/ontology/mappings/mondo.sssom.tsv"
        mapping = fetch("mondo_mappings", url, "MONDO exact mappings", parse_mondo, mondo_tag, optional=True)
    else:
        sources["mondo_mappings"] = {"source": "MONDO exact mappings", "status": "unavailable"}
        mapping = None
    hgnc = stable_gene_ids(identifiers)
    candidate_ids = {
        canonical_gene(symbol, row.get("ncbi_gene_id"), identifiers, hgnc)
        for symbol, rows in genes.items() for row in rows
    } - {None}
    curations = fetch("gencc", lookup.GENCC, "GenCC versioned submissions",
                      lambda f: lookup.parse_gencc(f, gene_ids=candidate_ids), optional=True)

    evidence = gene_evidence(genes, annotations or {}, mapping or {}, curations or [], identifiers,
                             curation_available=curations is not None)
    evidence.update(
        sources=sources, unresolved_gene_links=unresolved, matching_rules={
            "phenotypes": "Exact active patient HPO terms only. Contradictory and negative annotations earn no credit.",
            "diseases": "Exact source IDs or unambiguous MONDO skos:exactMatch. Submitted GenCC disease retains precedence.",
            "gene_disease": "Definitive, Strong or Moderate GenCC assertion with a specific inheritance mode and no opposing assertion for that mode.",
            "overlap": "Maximum count of distinct positive HPO terms for one independently supported gene-disease pair.",
        },
    )
    return genes, identifiers, evidence, current

