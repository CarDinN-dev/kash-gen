
"""Validate public ontology vocabulary in a provider-independent process."""

import argparse
import csv
import io
import importlib.util
import json
import os
import re
from datetime import date
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode
from urllib.request import HTTPRedirectHandler, Request, build_opener, urlopen

OLS = "https://www.ebi.ac.uk/ols4/api"
MONARCH = "https://api-v3.monarchinitiative.org/v3/api"
ORPHA = "https://api.orphadata.com"
OMIM = "https://api.omim.org/api/entry"
GENCC = "https://thegencc.org/download/action/submissions-export-tsv?format=new"
IDS = {
    "hp": r"HP:\d{7}", "mondo": r"MONDO:\d{7}", "pato": r"PATO:\d{7}",
    "snomed": r"SNOMED:\d{6,18}",
}
DISEASE_ID = r"(?:MONDO:\d{7}|ORPHA:\d+)"
MAX_TERMS = 16


class SourceFailure(Exception):
    """A sanitized status. Upstream errors can contain terms or credentials."""


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def open_source(url, params=None, *, credentialed=False, timeout=12):
    query = f"?{urlencode(params)}" if params else ""
    request = Request(url + query, headers={"User-Agent": "ClawBio-Phenotype-Harmonizer/1.0"})
    try:
        if credentialed:
            return build_opener(NoRedirect()).open(request, timeout=timeout)
        return urlopen(request, timeout=timeout)
    except HTTPError as exc:
        state = {401: "access_denied", 403: "access_denied", 404: "not_found", 429: "rate_limited"}
        raise SourceFailure(state.get(exc.code, "unavailable")) from None
    except (URLError, OSError):
        raise SourceFailure("unavailable") from None


def get_json(url, params=None, **kwargs):
    try:
        with open_source(url, params, **kwargs) as response:
            data = json.loads(response.read(8_000_000))
    except (OSError, ValueError):
        raise SourceFailure("unavailable") from None
    if not isinstance(data, dict):
        raise SourceFailure("unavailable")
    return data


def outcome(source, records=None, *, status=None, **fields):
    records = [] if records is None else records
    return {"source": source, "status": status or ("ok" if records else "no_match"),
            "records": records, **fields}


def require_items(value):
    if not isinstance(value, list) or any(not isinstance(row, dict) for row in value):
        raise SourceFailure("unavailable")
    return value


def require_object(value):
    if not isinstance(value, dict):
        raise SourceFailure("unavailable")
    return value


def extract_terms(payload):
    payload = require_object(payload)
    embedded = payload.get("_embedded")
    if not embedded and require_object(payload.get("page")).get("totalElements") == 0:
        return []
    return require_items(require_object(embedded).get("terms"))


def curie(value):
    """Normalize authority-specific names while keeping public identifiers distinct."""
    if not isinstance(value, str):
        return ""
    replacements = {"orphanet:": "ORPHA:", "sctid:": "SNOMED:", "mim:": "OMIM:"}
    prefix, sep, suffix = value.partition(":")
    if not sep:
        return value
    return replacements.get(prefix.lower() + ":", prefix.upper() + ":") + suffix


def mapping_curie(iri):
    for pattern, prefix in (
        (r"/ORDO/Orphanet_(\d+)$", "ORPHA"),
        (r"omim\.org/entry/(\d+)$", "OMIM"),
        (r"/(?:snomedct|id)/(\d+)$", "SNOMED"),
        (r"/umls/(?:id/)?(C\d+)$", "UMLS"),
        (r"/obo/([A-Za-z]+)_(\d+)$", None),
    ):
        match = re.search(pattern, iri)
        if match:
            return f"{prefix}:{match[1]}" if prefix else f"{match[1]}:{match[2]}"
    return iri


def source_strings(record, field):
    values = record.get(field)
    if values is None:
        return []
    if not isinstance(values, list) or any(not isinstance(value, str) for value in values):
        raise SourceFailure("unavailable")
    return values


def crossrefs(record):
    annotation = require_object(record.get("annotation") or {})
    relations = {}
    for field, relation in (
        ("has exact match", "skos:exactMatch"), ("has close match", "skos:closeMatch"),
        ("has related match", "skos:relatedMatch"),
    ):
        for value in source_strings(annotation, field):
            relations[mapping_curie(value)] = relation
    for value in source_strings(annotation, "database_cross_reference"):
        relations.setdefault(curie(value), "oboInOwl:hasDbXref")
    return [{"id": id, "relation": relation, "source": "OLS4"} for id, relation in relations.items()]


def normalize_label(text):
    return " ".join(text.casefold().split())


class Ols:
    def __init__(self, get):
        self.get = get
        self.versions = {}
        self.terms = {}

    def version(self, ontology):
        if ontology not in self.versions:
            info = require_object(self.get(f"{OLS}/ontologies/{ontology}"))
            version = info.get("version") or require_object(info.get("config") or {}).get("versionIri")
            loaded = info.get("loaded")
            if isinstance(version, str) and version.strip():
                value = (version, "release")
            elif isinstance(loaded, str) and loaded.strip():
                value = (loaded, "index_snapshot")
            else:
                raise SourceFailure("unavailable")
            self.versions[ontology] = value
        return self.versions[ontology]

    def term(self, ontology, id, visited=()):
        if id in visited or len(visited) >= 4:
            return None
        key = (ontology, id)
        if key not in self.terms:
            try:
                payload = self.get(f"{OLS}/ontologies/{ontology}/terms", {"obo_id": id})
            except SourceFailure as exc:
                if str(exc) == "not_found":
                    return None
                raise
            self.terms[key] = next((t for t in extract_terms(payload) if t.get("obo_id") == id), None)
        info = self.terms[key]
        if not info or info.get("is_defining_ontology") is False:
            return None
        if info.get("is_obsolete") is True:
            replacement = info.get("term_replaced_by") or require_object(info.get("annotation") or {}).get("term replaced by")
            if isinstance(replacement, list):
                replacement = replacement[0] if len(replacement) == 1 else None
            if isinstance(replacement, str):
                target = mapping_curie(replacement)
                if re.fullmatch(IDS[ontology], target):
                    return self.term(ontology, target, (*visited, id))
            return None
        if info.get("is_obsolete") is not False or not isinstance(info.get("label"), str) or not info["label"].strip():
            raise SourceFailure("unavailable")
        version, kind = self.version(ontology)
        return {
            "id": id, "label": info["label"], "active": True, "ontology": ontology,
            "version": version, "version_kind": kind, "source": "OLS4",
            "url": f"{OLS}/ontologies/{ontology}/terms?{urlencode({'obo_id': id})}",
            **({"replaced": visited[0]} if visited else {}),
            **({"crossrefs": crossrefs(info), "definition": info.get("description") or []}
               if ontology in {"hp", "mondo", "snomed"} else {}),
        }

    def lookup(self, ontology, query):
        source = f"OLS4/{ontology}"
        try:
            if re.fullmatch(IDS[ontology], query, re.IGNORECASE):
                record = self.term(ontology, query.upper())
                return outcome(source, [{**record, "match": "id"}] if record else [])
            text = normalize_label(query)
            params = {"q": text, "ontology": ontology, "rows": 8, "type": "class"}
            payload = require_object(self.get(f"{OLS}/search", params))
            docs = require_items(require_object(payload.get("response")).get("docs"))
        except SourceFailure as exc:
            return outcome(source, status=str(exc))

        records, failures, used = [], [], set()
        for row in docs:
            if row.get("ontology_name") != ontology:
                continue
            id = row.get("obo_id")
            if not isinstance(id, str) or not re.fullmatch(IDS[ontology], id):
                failures.append("unavailable")
                continue
            try:
                record = self.term(ontology, id)
            except SourceFailure as exc:
                failures.append(str(exc))
                continue
            if not record or record["id"] in used:
                continue
            used.add(record["id"])
            exact_synonyms = row.get("exact_synonyms") or []
            if not isinstance(exact_synonyms, list):
                exact_synonyms = []
                failures.append("unavailable")
            if text == normalize_label(record["label"]):
                match = "exact_label"
            elif not record.get("replaced") and any(
                text == normalize_label(s) for s in exact_synonyms if isinstance(s, str)
            ):
                match = "exact_synonym"
            else:
                match = "candidate"
            records.append({**record, "match": match})
        order = {"exact_label": 0, "exact_synonym": 1, "candidate": 2}
        if failures:
            status = "partial" if records else failures[0]
            return outcome(source, sorted(records, key=lambda r: order[r["match"]]),
                           status=status, source_failures=sorted(set(failures)))
        return outcome(source, sorted(records, key=lambda record: order[record["match"]]))



MONARCH_ONTOLOGIES = {
    "hp": ("HP", "biolink:PhenotypicFeature"),
    "mondo": ("MONDO", "biolink:Disease"),
}
ORPHANET_SOURCE = "infores:orphanet"
GENCC_SOURCE = "infores:gencc"


class Monarch:
    def __init__(self, get):
        self.get = get
        self.release = None

    def version(self):
        if self.release is None:
            info = require_object(self.get(f"{MONARCH}/version"))
            release = info.get("monarch_kg_version")
            if not isinstance(release, str) or not release.strip():
                raise SourceFailure("unavailable")
            self.release = release
        return self.release

    def lookup(self, ontology, query):
        namespace, category = MONARCH_ONTOLOGIES[ontology]
        endpoint = f"{MONARCH}/search"
        try:
            direct = bool(re.fullmatch(IDS[ontology], query, re.IGNORECASE))
            if direct:
                endpoint = f"{MONARCH}/entity/{quote(query.upper(), safe=':')}"
                nodes = [require_object(self.get(endpoint))]
            else:
                body = require_object(self.get(endpoint, {
                    "q": query.strip(), "namespace": namespace, "category": category, "limit": 8,
                }))
                nodes = require_items(body.get("items"))
            text = normalize_label(query)
            records, seen = [], set()
            for node in nodes:
                id, label = node.get("id"), node.get("name")
                if node.get("category") != category or not isinstance(id, str) or not re.fullmatch(IDS[ontology], id):
                    continue
                if (direct and id != query.upper()) or id in seen or node.get("deprecated") is True:
                    continue
                if ("deprecated" not in node or (node["deprecated"] is not None and node["deprecated"] is not False)
                        or not isinstance(label, str) or not label.strip()):
                    raise SourceFailure("unavailable")
                seen.add(id)
                if direct:
                    match = "id"
                elif text == normalize_label(label):
                    match = "exact_label"
                elif any(text == normalize_label(a) for a in source_strings(node, "exact_synonym")):
                    match = "exact_synonym"
                else:
                    match = "candidate"
                records.append({
                    "id": id, "label": label, "active": True, "ontology": ontology, "match": match,
                    "version": self.version(), "version_kind": "monarch_kg",
                    "source": "Monarch v3", "url": f"{MONARCH}/entity/{quote(id,safe=':')}",
                    "definition": [node["description"]] if isinstance(node.get("description"), str) else [],
                    **({"crossrefs": [{"id": curie(xref), "relation": "oboInOwl:hasDbXref", "source":"Monarch v3"}
                                     for xref in source_strings(node, "xref")
                                     if not curie(xref).startswith("UMLS:")]} if ontology == "mondo" else {}),
                })
            precedence = {"id": 0, "exact_label": 1, "exact_synonym": 2, "candidate": 3}
            return outcome("Monarch v3", sorted(records, key=lambda record: precedence[record["match"]]), url=endpoint)
        except SourceFailure as exc:
            return outcome("Monarch v3", status="no_match" if str(exc)=="not_found" else str(exc), url=endpoint)

    def rows(self, path, filters):
        endpoint = f"{MONARCH}/{path}"
        records, offset = [], 0
        # ponytail: bound a single lookup to five pages and surface truncation.
        for _ in range(5):
            body = require_object(self.get(endpoint, {**filters, "limit": 100, "offset": offset}))
            items, total = require_items(body.get("items")), body.get("total")
            if type(total) is not int or total < offset + len(items) or (not items and offset < total):
                raise SourceFailure("unavailable")
            offset += len(items)
            records.extend(items)
            if offset >= total:
                return records, endpoint, False
        return records, endpoint, True

    def mondo_refs(self, mondo):
        try:
            rows, endpoint, truncated = self.rows("mappings", {"entity_id": mondo})
            records = []
            for row in rows:
                if row.get("subject_id") != mondo or not (id := curie(row.get("object_id"))):
                    continue
                relation = row.get("predicate_id")
                if not isinstance(relation, str):
                    continue
                records.append({"id": id, "relation": relation, "source": "Monarch v3",
                                "mapping_source": row.get("mapping_source")})
            return outcome("Monarch v3", records, url=endpoint, version=self.version(),
                           status="partial" if truncated else None)
        except SourceFailure as exc:
            return outcome("Monarch v3", status=str(exc), url=f"{MONARCH}/mappings")

    def orpha_disease(self, id):
        orpha = f"Orphanet:{id.split(':')[1]}"
        try:
            rows, url, truncated = self.rows("mappings", {"object_id":orpha,"predicate_id":"skos:exactMatch"})
            mondo_ids = {curie(row.get("subject_id")) for row in rows
                         if curie(row.get("object_id")) == id and row.get("predicate_id") == "skos:exactMatch"
                         and re.fullmatch(IDS["mondo"], curie(row.get("subject_id")))}
            if truncated or len(mondo_ids) > 1:
                return outcome("Monarch v3", status="ambiguous_mapping", url=url)
            if not mondo_ids:
                return outcome("Monarch v3", url=url)
            mondo = next(iter(mondo_ids))
            disease = self.lookup("mondo", mondo)
            if disease["status"] != "ok":
                return disease
            record = disease["records"][0]
            refs = self.mondo_refs(mondo)
            crossrefs = [{"id":mondo,"relation":"skos:exactMatch","source":"Monarch v3"}]
            crossrefs.extend(refs["records"])
            return outcome("Monarch v3", [{
                "id":id, "mondo_id":mondo, "label": record["label"], "crossrefs":crossrefs,
                "version":record["version"], "version_kind":"monarch_kg",
            }], url=url)
        except SourceFailure as exc:
            return outcome("Monarch v3", status=str(exc), url=f"{MONARCH}/mappings")

    def associations(self, mondo, source, *, kind, orpha_id=None):
        is_phenotype = kind == "phenotypes"
        parameters = {
            "direct": "true", "primary_knowledge_source": source,
            ("subject" if is_phenotype else "object"): mondo,
        }
        if is_phenotype:
            parameters["category"] = "biolink:DiseaseToPhenotypicFeatureAssociation"
        try:
            rows, url, truncated = self.rows("association", parameters)
            records = []
            for row in rows:
                if row.get("primary_knowledge_source") != source:
                    continue
                if is_phenotype:
                    id = curie(row.get("object"))
                    if (row.get("subject") != mondo or curie(row.get("original_subject")) != orpha_id
                            or not re.fullmatch(IDS["hp"], id)):
                        continue
                    records.append({"id":id, "label":row.get("object_label"),
                                    "frequency":row.get("frequency_qualifier_label") or row.get("frequency_qualifier"),
                                    "relation":"disease_phenotype_annotation", "negated":row.get("negated") is True})
                else:
                    id = curie(row.get("subject"))
                    if (row.get("object") != mondo or not re.fullmatch(r"HGNC:\d+", id)
                            or row.get("subject_taxon") not in (None, "NCBITaxon:9606")
                            or (orpha_id and curie(row.get("original_object")) != orpha_id)):
                        continue
                    entry = {
                        "gene_curie":id, "symbol":row.get("subject_label"), "disease_curie":mondo,
                        "relation":row.get("original_predicate") or row.get("predicate"),
                        "evidence":row.get("publications"), "assertion_id":row.get("id"),
                    }
                    if source == GENCC_SOURCE:
                        for field in ("classification", "classification_title", "submitter", "inheritance", "submitted_as_date"):
                            if isinstance(row.get(field), str):
                                entry[field] = row[field]
                    records.append(entry)
            status = "partial" if truncated else None
            if not records and not truncated and source == GENCC_SOURCE:
                status = "not_indexed_in_monarch"
            return outcome("Monarch v3", records, status=status, url=url, version=self.version(),
                           primary_knowledge_source=source)
        except SourceFailure as exc:
            return outcome("Monarch v3", status=str(exc), url=f"{MONARCH}/association",
                           primary_knowledge_source=source)


def preferred_term(ols, monarch, ontology, query):
    if ontology not in MONARCH_ONTOLOGIES:
        return ols.lookup(ontology, query)
    result = monarch.lookup(ontology, query)
    if result["status"] == "ok":
        return result
    backup = ols.lookup(ontology, query)
    statuses = {"monarch_status": result["status"], "ols_status": backup["status"]}
    if result["status"] == "partial":
        records = {row["id"]: row for row in result["records"]}
        for row in backup["records"]:
            records.setdefault(row["id"], row)
        return {**result, **statuses, "records": list(records.values())}
    if backup["status"] == "no_match" and result["status"] != "no_match":
        return {**result, **statuses}
    return {**backup, **statuses}


GENCC_FIELDS = (
    "sgc_id", "version_number", "gene_curie", "disease_curie", "classification_title",
    "moi_curie", "submitter_title", "submitted_as_date",
)


def parse_gencc(stream, disease_ids=None, *, gene_ids=None):
    reader = csv.DictReader(stream, delimiter="\t")
    if not set(GENCC_FIELDS).issubset(reader.fieldnames or []):
        raise SourceFailure("unavailable")
    latest = {}
    for entry in reader:
        if not re.fullmatch(r"SGC-\d+", entry["sgc_id"] or "") or not re.fullmatch(r"HGNC:\d+", entry["gene_curie"] or ""):
            raise SourceFailure("unavailable")
        try:
            version = int(entry["version_number"])
        except (TypeError, ValueError):
            raise SourceFailure("unavailable") from None
        existing = latest.get(entry["sgc_id"])
        if not existing or existing["version_number"] < version:
            latest[entry["sgc_id"]] = {
                **{k: entry[k] for k in GENCC_FIELDS}, "version_number": version,
                **{field: entry.get(field) or None for field in (
                    "disease_original_curie", "moi_title", "classification_curie", "submitter_curie",
                    "submitted_as_public_report_url", "submitted_as_pmids",
                )},
            }
    return [record for _, record in sorted(latest.items())
            if (gene_ids is None or record["gene_curie"] in gene_ids)
            and (disease_ids is None or any(
                curie(record[field]) in disease_ids for field in ("disease_curie", "disease_original_curie")
            ))]


def get_gencc(disease_ids):
    """Read the current official GenCC submission export over HTTPS."""
    try:
        with open_source(GENCC, timeout=30) as response:
            version = response.headers.get("Last-Modified") or date.today().isoformat()
            with io.TextIOWrapper(response, encoding="utf-8-sig", newline="") as stream:
                return parse_gencc(stream, disease_ids), version
    except (OSError, UnicodeError, csv.Error):
        raise SourceFailure("unavailable") from None


def orphadata(get, route, id, read):
    url = f"{ORPHA}/{route}/orphacodes/{id.split(':')[1]}"
    try:
        row = get(url).get("data", {}).get("results")
        if not isinstance(row, dict):
            raise SourceFailure("unavailable")
        return outcome("Orphanet", read(row), version=row.get("Date"), url=url)
    except SourceFailure as exc:
        return outcome("Orphanet", status=str(exc), url=url)


def orpha_mappings(row):
    relations = {"E": "skos:exactMatch", "BTNT": "skos:narrowMatch", "NTBT": "skos:broadMatch"}
    return [{"id": curie(f"{r['Source']}:{r['Reference']}"),
             "relation": relations.get((r.get("DisorderMappingRelation") or "").split(" ", 1)[0],
                                       "oboInOwl:hasDbXref"),
             "source": "Orphanet", "source_relation": r.get("DisorderMappingRelation"),
             "validation": r.get("DisorderMappingValidationStatus")}
            for r in row.get("ExternalReference") or [] if r.get("Source") and r.get("Reference")]


def orpha_phenotypes(row):
    return [{"id": r["HPO"]["HPOId"], "label": r["HPO"].get("HPOTerm"),
             "frequency": r.get("HPOFrequency"), "relation": "disease_phenotype_annotation"}
            for r in (row.get("Disorder") or {}).get("HPODisorderAssociation", [])
            if re.fullmatch(IDS["hp"], (r.get("HPO") or {}).get("HPOId") or "")]


def orpha_genes(row):
    return [{"symbol": r["Gene"]["Symbol"], "relation": r.get("DisorderGeneAssociationType"),
             "evidence": r.get("SourceOfValidation")}
            for r in row.get("DisorderGeneAssociation") or [] if (r.get("Gene") or {}).get("Symbol")]


def omim_lookup(get, ids):
    if not ids:
        return outcome("OMIM", status="no_exact_mapping")
    if not (key := os.environ.get("OMIM_API_KEY")):
        return outcome("OMIM", status="credential_required")
    params = {"mimNumber": ",".join(id.split(":")[1] for id in sorted(ids)),
              "format": "json", "include": "geneMap", "apiKey": key}
    try:
        rows = require_items(get(OMIM, params, credentialed=True).get("omim", {}).get("entryList"))
        records = []
        for row in rows:
            entry = row.get("entry") or {}
            id = f"OMIM:{entry.get('mimNumber')}"
            if id in ids:
                gene_map = entry.get("geneMap") or {}
                gene_mim = str(gene_map.get("mimNumber") or "")
                gene_ids = [f"OMIM:{gene_mim}"] if gene_mim != id.split(":")[1] and re.fullmatch(r"\d{6}", gene_mim) else []
                records.append({"id": id, "url": f"https://omim.org/entry/{id.split(':')[1]}",
                                "relation": "catalog_entry", "checked_on": date.today().isoformat(),
                                "mapped_gene_ids": gene_ids})
        return outcome("OMIM", records)
    except SourceFailure as exc:
        return outcome("OMIM", status=str(exc))


def umls_lookup(ols, snomed):
    result = ols.lookup("snomed", snomed)
    records = [
        {**xref, "source_id": snomed, "version": term["version"], "url": term["url"]}
        for term in result["records"] if term["id"] == snomed
        for xref in term.get("crossrefs", []) if re.fullmatch(r"UMLS:C\d+", xref["id"])
    ]
    ids = {record["id"] for record in records}
    return outcome("OLS4/UMLS cross-references", records,
                   status="ok" if records else "license_pending",
                   cui=next(iter(ids)).split(":")[1] if len(ids) == 1 else None,
                   ols_status=result["status"])


def enrich(get, ols, monarch, id, gencc):
    if id.startswith("MONDO:"):
        disease = preferred_term(ols, monarch, "mondo", id)
    else:
        disease = monarch.orpha_disease(id)
        if disease["status"] != "ok":
            disease = {**orphadata(get, "rd-cross-referencing", id, lambda row: [{
                "id":id, "label":row.get("Preferred term") or row.get("Name"),
                "crossrefs":orpha_mappings(row),
            }]), "monarch_status":disease["status"]}
    results = {"disease": disease}
    if disease["status"] != "ok":
        return results
    record = disease["records"][0]
    refs = record["crossrefs"]
    mondo = record.get("mondo_id") or (record["id"] if record["id"].startswith("MONDO:") else None)
    if mondo is None:
        candidates = {r["id"] for r in refs if r["relation"] == "skos:exactMatch" and re.fullmatch(IDS["mondo"],r["id"])}
        mondo = next(iter(candidates)) if len(candidates) == 1 else None
    mondo_refs = monarch.mondo_refs(mondo) if mondo else outcome("Monarch v3", status="no_verified_mapping")
    if mondo_refs["records"]:
        refs = list({(r["id"],r["relation"]):r for r in [*refs,*mondo_refs["records"]]}.values())
        record["crossrefs"] = refs
    exact_ids = {r["id"] for r in refs if r["relation"] == "skos:exactMatch"}
    exact_ids.add(record["id"])
    orpha_ids = sorted(id for id in exact_ids if re.fullmatch(r"ORPHA:\d+", id))
    results["orphanet"] = {}
    for orpha_id in orpha_ids:
        xrefs = mondo_refs if mondo_refs["records"] else orphadata(get,"rd-cross-referencing",orpha_id,orpha_mappings)
        exact_ids.update(r["id"] for r in xrefs["records"] if r["relation"] == "skos:exactMatch")
        group = {"crossrefs": xrefs}
        for kind, route, read in (
            ("phenotypes","rd-phenotypes",orpha_phenotypes), ("genes","rd-associated-genes",orpha_genes),
        ):
            evidence = monarch.associations(mondo, ORPHANET_SOURCE, kind=kind, orpha_id=orpha_id) if mondo else None
            if evidence is None or not evidence["records"]:
                evidence = orphadata(get,route,orpha_id,read)
            group[kind] = evidence
        results["orphanet"][orpha_id] = group
    results["omim"] = omim_lookup(get, {id for id in exact_ids if re.fullmatch(r"OMIM:\d+", id)})
    gencc_result = (monarch.associations(mondo, GENCC_SOURCE, kind="genes") if mondo
                    else outcome("Monarch v3", status="no_verified_mapping"))
    if not gencc_result["records"]:
        try:
            data = (gencc or get_gencc)(exact_ids)
            records, version = data if isinstance(data, tuple) else (data, None)
            gencc_result = outcome("GenCC", records, version=version, url=GENCC,
                                   monarch_status=gencc_result["status"])
        except SourceFailure as exc:
            gencc_result = outcome("GenCC", status=str(exc), url=GENCC, monarch_status=gencc_result["status"])
    results["gencc"] = gencc_result
    return results


def case_session():
    spec = importlib.util.spec_from_file_location("kash_gen_case_session", Path(__file__).with_name("case_session.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def is_vocabulary_query(ontology, query):
    if not isinstance(query, str) or not 1 <= len(query) <= 80 or query != query.strip():
        return False
    if re.fullmatch(IDS[ontology], query, flags=re.IGNORECASE):
        return True
    if (len(query.split()) > 9 or not all(c.isalnum() or c in " -'’(),/+" for c in query)
            or not any(c.isalpha() for c in query)):
        return False
    return not re.search(
        r"\b(?:patient|proband|mr|mrs|miss|name|address|dob|mrn|phone|email|reported|diagnosed|presents|yesterday|today|had|has)\b",
        query, re.IGNORECASE,
    )


def validate(request):
    if not isinstance(request, dict) or request.keys() - {"approved", "terms", "named_disease", "umls_for", "case_id", "rewrite_digest"}:
        raise ValueError("Use approved public vocabulary requests and optional local case and rewrite IDs.")
    if request.get("approved") is not True:
        raise ValueError("Explicit approval for outbound vocabulary lookups is required.")
    case_id = request.get("case_id")
    if "case_id" in request and (not isinstance(case_id, str) or not re.fullmatch(r"[a-zA-Z0-9_-]{1,64}", case_id)):
        raise ValueError("Use a de-identified local case ID.")
    digest = request.get("rewrite_digest")
    if "rewrite_digest" in request and (case_id is None or not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest)):
        raise ValueError("Follow-up lookups require a local case ID and a confirmed rewrite digest.")
    terms = request.get("terms", [])
    if not isinstance(terms, list) or len(terms) > MAX_TERMS:
        raise ValueError(f"Provide at most {MAX_TERMS} approved vocabulary queries.")
    for row in terms:
        if not isinstance(row, dict) or set(row) != {"ontology", "query"}:
            raise ValueError("Each vocabulary query needs ontology and query.")
        ontology, query = row["ontology"], row["query"]
        if not isinstance(ontology, str) or ontology not in IDS:
            raise ValueError("Use hp, snomed, mondo, or pato for vocabulary lookups.")
        if not is_vocabulary_query(ontology, query):
            raise ValueError("Use a short, standalone vocabulary label or public ID.")
    for field, pattern in (("named_disease", DISEASE_ID), ("umls_for", IDS["snomed"])):
        if field in request and (not isinstance(request[field], str) or not re.fullmatch(pattern, request[field])):
            raise ValueError(f"{field} requires a validated public identifier.")


def run(request, *, get=get_json, gencc=None, monarch_get=get_json):
    validate(request)
    ols = Ols(get)
    monarch = Monarch(monarch_get)
    result = {"checked_on": date.today().isoformat(), "lookups": []}
    for item in request.get("terms", []):
        ontology, query = item["ontology"], item["query"].strip()
        row = preferred_term(ols, monarch, ontology, query)
        result["lookups"].append({**row, **item})
    if id := request.get("named_disease"):
        result["enrichment"] = enrich(get, ols, monarch, id, gencc)
    if id := request.get("umls_for"):
        result["umls"] = umls_lookup(ols, id)
    return result


def run_approved(request, approval, rewrite_approval=None, **providers):
    validate(request)
    session = case_session()
    session.require(approval, "lookup", request)
    session.check_rewrite_approval(request, rewrite_approval)
    return run(request, **providers)


def run_approved_input(payload, **providers):
    if not isinstance(payload, dict) or payload.keys() - {"request", "approval", "rewrite_approval"}:
        raise ValueError("Create a local approval for this public vocabulary request first.")
    return run_approved(payload.get("request"), payload.get("approval"), payload.get("rewrite_approval"), **providers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="JSON containing only approved labels or IDs")
    args = parser.parse_args()
    try:
        if args.input.stat().st_size > 32_768:
            raise ValueError("Lookup input is too large.")
        result = run_approved_input(json.loads(args.input.read_text(encoding="utf-8-sig")))
    except (OSError, ValueError):
        parser.exit(2, "Invalid lookup input or approval. Use approved public vocabulary labels or IDs only.\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
