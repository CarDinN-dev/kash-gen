"""Build the gene proposal from live OMIM clinical synopses and phenotype maps."""

from collections import defaultdict
from datetime import datetime, timezone
import importlib.util
import os
from pathlib import Path
import re

CLINICAL_SEARCH = "https://api.omim.org/api/clinicalSynopsis/search"
MIM = re.compile(r"[1-9][0-9]{5}")
HPO = re.compile(r"HP:[0-9]{7}")
SYMBOL = re.compile(r"[A-Z0-9][A-Z0-9.-]{0,63}")
INHERITANCE = {
    "autosomal dominant": "HP:0000006", "autosomal recessive": "HP:0000007",
    "x-linked": "HP:0001417", "x-linked dominant": "HP:0001423",
    "x-linked recessive": "HP:0001419", "y-linked": "HP:0001450",
    "mitochondrial": "HP:0001427", "digenic": "HP:0010984",
}


def mim_number(value):
    value = str(value)
    return value if MIM.fullmatch(value) else None


def approved_symbol(entry):
    gene = entry.get("geneMap") or {}
    title = (entry.get("titles") or {}).get("preferredTitle") or ""
    for value in (gene.get("approvedGeneSymbols"), gene.get("approvedGeneSymbol"),
                  title.partition(";")[2], gene.get("geneSymbols")):
        if isinstance(value, str) and SYMBOL.fullmatch(value.strip()):
            return value.strip()
    return None


def synopsis_sections(synopsis, hpo, label, negated):
    marker = re.compile(rf"(?<![a-zA-Z0-9]){re.escape(hpo)}(?![0-9])")
    for section, text in synopsis.items():
        if not isinstance(text, str) or section in {"preferredTitle", "inheritance"}:
            continue
        for item in text.split(";"):
            if marker.search(item) and not negated({"evidence": item}, label, hpo):
                yield section
                break


def collect(lookup, active, *, get=None):
    key = (os.environ.get("OMIM_API_KEY") or "").strip()
    if not key:
        raise lookup.SourceFailure("credential_required")
    if not active or not all(HPO.fullmatch(id) for id in active):
        raise ValueError("OMIM requires confirmed public HPO identifiers.")
    get = get or lookup.get_json
    checked_on = datetime.now(timezone.utc).date().isoformat()
    versions = set()
    spec = importlib.util.spec_from_file_location("kash_gen_omim_assertions", Path(__file__).with_name("export_review.py"))
    export = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(export)

    def query(url, parameters):
        response = get(url, {**parameters, "apiKey": key, "format": "json"}, credentialed=True)
        data = response.get("omim") if isinstance(response, dict) else None
        if not isinstance(data, dict):
            raise lookup.SourceFailure("invalid_response")
        if data.get("version"):
            versions.add(str(data["version"]))
        return data

    def entries(ids):
        numbers = sorted(ids)
        for i in range(0, len(numbers), 20):
            batch = numbers[i:i + 20]
            response = query(lookup.OMIM, {"mimNumber": ",".join(batch), "include": "geneMap"})
            seen = set()
            for wrapper in lookup.require_items(response.get("entryList")):
                entry = wrapper.get("entry", {})
                number = mim_number(entry.get("mimNumber"))
                if number not in batch or number in seen:
                    raise lookup.SourceFailure("invalid_response")
                seen.add(number)
                yield number, entry
            if seen != set(batch):
                raise lookup.SourceFailure("incomplete_response")

    confirmed = defaultdict(dict)
    for hpo, term in sorted(active.items()):
        start, seen, expected_total = 0, set(), None
        while expected_total is None or start < expected_total:
            response = query(CLINICAL_SEARCH, {"search": f'"{hpo}"', "start": start, "limit": 20,
                                               "include": "clinicalSynopsis,externalLinks"})
            report = response.get("searchResponse")
            try:
                total = int(report["totalResults"])
                first = int(report["startIndex"]) if total else start
            except (TypeError, ValueError, KeyError):
                raise lookup.SourceFailure("invalid_response") from None
            if total < 0 or first != start or (expected_total is not None and total != expected_total):
                raise lookup.SourceFailure("incomplete_response")
            expected_total = total
            if total == 0:
                break
            items = lookup.require_items(report.get("clinicalSynopsisList"))
            if not items or start + len(items) > total:
                raise lookup.SourceFailure("incomplete_response")
            for wrapper in items:
                synopsis = wrapper.get("clinicalSynopsis") or {}
                disease_mim = mim_number(synopsis.get("mimNumber"))
                if not disease_mim or disease_mim in seen:
                    raise lookup.SourceFailure("incomplete_response")
                seen.add(disease_mim)
                if synopsis.get("status", "live") != "live" or synopsis.get("prefix") not in {None, "", "#", "%", "+"}:
                    continue
                sections = sorted(synopsis_sections(synopsis, hpo, term["label"], export.directly_negated))
                if sections:
                    confirmed[disease_mim][hpo] = sections
            start += len(items)

    links = defaultdict(dict)
    for disease_mim, entry in entries(confirmed):
        if entry.get("status", "live") != "live":
            continue
        for wrapper in lookup.require_items(entry.get("phenotypeMapList", [])):
            mapping = wrapper.get("phenotypeMap") or {}
            gene_mim = mim_number(mapping.get("mimNumber"))
            if not (gene_mim and mim_number(mapping.get("phenotypeMimNumber")) == disease_mim
                    and str(mapping.get("phenotypeMappingKey")) == "3"):
                continue
            label = str(mapping.get("phenotype") or "")
            if label.startswith(("?", "{", "[")):
                continue
            mapped = links[gene_mim].setdefault(disease_mim, {"inheritance": set(),
                         "title": label or (entry.get("titles") or {}).get("preferredTitle"),
                         "entry_updated": entry.get("dateUpdated")})
            raw_mode = mapping.get("phenotypeInheritance")
            if isinstance(raw_mode, str) and raw_mode.strip():
                mapped["inheritance"].add(raw_mode.strip())

    genes, identifiers, by_symbol, records, unresolved = defaultdict(list), {}, defaultdict(list), [], []
    for gene_mim, entry in entries(links):
        symbol = approved_symbol(entry) if entry.get("status", "live") == "live" else None
        gene_id = f"OMIM:{gene_mim}"
        if symbol:
            identifiers[gene_id] = symbol
        for disease_mim, link in sorted(links[gene_mim].items()):
            disease_id = f"OMIM:{disease_mim}"
            inheritance = sorted(link["inheritance"])
            modes = sorted({INHERITANCE[mode] for value in inheritance for part in re.split(r"[,;]", value)
                            if (mode := part.strip().lower()) in INHERITANCE})
            hpo_ids = sorted(confirmed[disease_mim])
            hypothesis = {
                "disease_id": disease_id, "source_disease_ids": [disease_id],
                "gene_id": gene_id, "gene_disease_status": "supported",
                "verified_overlap": len(hpo_ids), "positive_hpo_ids": hpo_ids,
                "verified_inheritance_ids": modes,
                "gene_disease_assertions": [{"source": "OMIM", "mapping_key": 3,
                    "gene_url": f"https://omim.org/entry/{gene_mim}", "inheritance": inheritance,
                    "updated": entry.get("dateUpdated"), "checked_on": checked_on}],
            }
            if symbol:
                by_symbol[symbol].append(hypothesis)
            for hpo in hpo_ids:
                row = {"source": "OMIM", "hpo_id": hpo, "hpo_name": active[hpo]["label"],
                       "gene_id": gene_id, "gene_symbol": symbol, "disease_id": disease_id,
                       "disease_url": f"https://omim.org/entry/{disease_mim}",
                       "gene_url": f"https://omim.org/entry/{gene_mim}",
                       "disease_label": link["title"], "match": "exact", "phenotype_status": "positive",
                       "clinical_synopsis_sections": confirmed[disease_mim][hpo],
                       "frequency": None, "onset": None, "mapping_key": 3, "inheritance": inheritance,
                       "disease_updated": link["entry_updated"], "checked_on": checked_on}
                records.append(row)
                if symbol:
                    genes[symbol].append(row)
                else:
                    unresolved.append({**row, "reason": "omim_gene_symbol_unresolved"})

    rankings = {}
    for symbol, diseases in sorted(by_symbol.items()):
        best = max(row["verified_overlap"] for row in diseases)
        rankings[symbol] = {"verified_overlap": best, "diseases": diseases,
                            "best_disease_ids": sorted({row["disease_id"] for row in diseases if row["verified_overlap"] == best})}
    evidence = {"records": records, "by_symbol": rankings, "unresolved_gene_links": unresolved,
                "sources": {"omim": {"status": "ok", "source": "OMIM", "url": lookup.OMIM,
                                     "api_versions": sorted(versions), "checked_on": checked_on}},
                "rules": {"phenotypes": "Exact HPO identifiers in OMIM clinical synopses.",
                          "genes": "Exact OMIM disease-to-gene phenotype maps with mapping key 3."}}
    return dict(sorted(genes.items())), identifiers, evidence
