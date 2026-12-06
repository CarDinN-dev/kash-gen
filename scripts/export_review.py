
"""Format a local phenotype review and GA4GH Phenopacket v2 fragment."""

import argparse
from collections import defaultdict
from datetime import date
from functools import cache
import html
import importlib.util
import json
import re
from pathlib import Path

DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device "
    "and does not provide clinical diagnoses. Consult a healthcare professional "
    "before making any medical decisions."
)


def ontology_class(record, pattern):
    if not isinstance(record, dict) or record.get("active") is not True:
        return None
    id, label, version = (record.get(key) for key in ("id", "label", "version"))
    if (all(isinstance(field, str) and field.strip() for field in (id, label, version))
            and re.fullmatch(pattern, id)):
        return {"id": id, "label": label}
    return None


# ISO 8601 unit-delimited, nonnegative ages. Weeks stand alone and only the
# smallest unit may carry a decimal fraction.
NUMBER = r"([0-9]+(?:[.,][0-9]+)?)"
AGE = re.compile(
    rf"P(?:{NUMBER}W|(?:{NUMBER}Y)?(?:{NUMBER}M)?(?:{NUMBER}D)?"
    rf"(?:T(?=[0-9])(?:{NUMBER}H)?(?:{NUMBER}M)?(?:{NUMBER}S)?)?)"
)


def is_age(value):
    if not isinstance(value, str) or not (match := AGE.fullmatch(value)):
        return False
    quantities = [group for group in match.groups() if group is not None]
    return bool(quantities) and all(q.isdigit() for q in quantities[:-1])


def load_lookup():
    spec = importlib.util.spec_from_file_location("kash_gen_export_lookup", Path(__file__).with_name("lookup.py"))
    lookup = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lookup)
    return lookup


def live_verifier(get, monarch_get):
    lookup = load_lookup()
    ols = lookup.Ols(get or lookup.get_json)
    monarch = lookup.Monarch(monarch_get or lookup.get_json)

    @cache
    def check(ontology, id):
        return lookup.preferred_term(ols, monarch, ontology, id)

    def verify(record, ontology="hp"):
        if not (concept := ontology_class(record, lookup.IDS[ontology])):
            return None, "An active, versioned ontology record is required for export."
        result = check(ontology, concept["id"])
        if result["status"] == "no_match":
            return None, "The supplied ID was not found as active in the live ontology API."
        if result["status"] != "ok" or not result["records"]:
            return None, "Live ontology API verification was unavailable."
        term = result["records"][0]
        if term["id"] != concept["id"]:
            return None, "The supplied ID was replaced in the live ontology."
        if lookup.normalize_label(term["label"]) != lookup.normalize_label(concept["label"]):
            return None, "The supplied ID and label disagree with the live ontology."
        return {
            "id": term["id"], "label": term["label"], "verified_source": term["source"],
            "verified_version": term["version"], "verified_version_kind": term["version_kind"],
            "verified_on": date.today().isoformat(),
        }, ""

    return verify


def qualifier_branch(get, id, kind):
    if kind == "severity" and id.startswith("PATO:"):
        return id in {"PATO:0000394", "PATO:0000395", "PATO:0000396"}
    root = {"onset": "HP:0003674", "severity": "HP:0012824"}[kind]
    if id == root or not re.fullmatch(r"HP:\d{7}", id):
        return False
    lookup = load_lookup()
    iri = "http://purl.obolibrary.org/obo/" + id.replace(":", "_")
    try:
        records = lookup.extract_terms((get or lookup.get_json)(
            f"{lookup.OLS}/ontologies/hp/hierarchicalAncestors", {"iri": iri, "size": 500},
        ))
        return any(row.get("obo_id") == root for row in records)
    except lookup.SourceFailure:
        return False


def add_review_reason(finding, reason):
    prior = finding.get("review_reason")
    finding["review_reason"] = f"{prior} {reason}" if prior else reason


def directly_negated(finding, label, term_id=None):
    """Flag bounded negations of the verified concept for assertion review."""
    # Keep the gate narrow, and leave paraphrases or complex scopes for human review.
    phrase = r"\s+".join(map(re.escape, label.split()))
    subject = r"(?:(?:the\s+)?(?:patient|subject|child|infant|baby|adult)\s+(?:(?:has|had)\s+)?)?"
    negator = r"(?:no(?:\s+(?:evidence|signs?)\s+of)?|denies|denied|without|negative\s+for|absence\s+of)"
    context = r"(?:(?:on|at|during)\s+(?:the\s+)?(?:exam(?:ination)?|presentation|admission|assessment|follow[- ]up)\s*,?\s+)?"
    existential = r"(?:there\s+(?:is|was|are|were)\s+)?"
    list_item = r"[a-z][a-z'-]*(?:\s+[a-z][a-z'-]*){0,3}"
    disjunction = rf"(?:{list_item}(?:\s*,\s*{list_item}){{0,3}}\s*,?\s+(?:or|nor)\s+)?"
    before = rf"{subject}{existential}{negator}\s+(?:any\s+)?{disjunction}{phrase}\b"
    after = rf"{phrase}\s+(?:(?:was|were|is|are)\s+)?(?:absent|not\s+(?:present|observed|detected|reported|documented))\b"
    patterns = f"{before}|{after}"
    if term_id == "HP:0001945":
        person = r"(?:(?:the\s+)?(?:patient|subject|child|infant|baby|adult)\s+)?"
        verb = r"(?:(?:is|was|remains?|remained|stayed)\s+)?"
        absent_fever = r"(?:afebrile|fever[- ]free|not\s+febrile)"
        clause_end = r"(?=\s*(?:$|[.;,]|\s+(?:at|on|for|over|during|throughout|since|until|after|before|and|but)\b))"
        # A reported afebrile seizure supplies context about fever during that event.
        event = r"afebrile\s+seizures?\s+(?:was|were)\s+(?:observed|reported|documented)\b"
        patterns += rf"|{person}{verb}{absent_fever}\b{clause_end}|{event}"
    pattern = rf"(?:^|[.;]\s*){context}(?:{patterns})"
    return any(re.search(pattern, text.strip(), re.IGNORECASE)
               for text in (finding["evidence"], finding.get("confirmed_rewrite"))
               if isinstance(text, str))


def build_review(review, *, get=None, monarch_get=None):
    if not isinstance(review, dict) or not isinstance(review.get("findings"), list):
        raise ValueError("Review must contain a findings list.")
    verify = live_verifier(get, monarch_get)
    findings, feature_rows = [], []
    assertions = defaultdict(set)
    for submitted in review["findings"]:
        if not isinstance(submitted, dict) or not isinstance(submitted.get("evidence"), str):
            raise ValueError("Each finding needs a text evidence span.")
        finding = submitted.copy()
        findings.append(finding)
        if finding.get("resolution") != "matched":
            continue
        if "confirmed_rewrite" in finding:
            session = load_lookup().case_session()
            try:
                session.require(finding.get("rewrite_approval"), "rewrite", session.rewrite_payload(review, finding))
            except ValueError:
                finding.update(candidate_hpo=finding.get("hpo"), hpo=None, resolution="awaiting_confirmation")
                add_review_reason(finding, "The exact rewrite must be confirmed for this case and evidence span.")
                continue
        feature_type, reason = verify(finding.get("hpo"))
        if feature_type is None:
            finding.update(hpo=None, resolution="verification_pending")
            add_review_reason(finding, reason)
            continue
        finding["hpo"] = {**finding["hpo"], **feature_type}
        status = finding.get("status")
        if finding.get("subject") != "patient" or status not in ("present", "absent"):
            continue
        if status == "present" and directly_negated(finding, feature_type["label"], feature_type["id"]):
            finding.update(candidate_hpo=finding["hpo"], hpo=None, resolution="assertion_conflict")
            add_review_reason(finding, "The wording explicitly negates this phenotype. Confirm its status and timing before export.")
            continue
        id = feature_type["id"]
        assertions[id].add(status)
        feature = {"type": {field:feature_type[field] for field in ("id","label")}}
        if status == "absent":
            feature["excluded"] = True
        else:
            age = finding.get("onset_age")
            if is_age(age):
                feature["onset"] = {"age": {"iso8601duration": age}}
            elif finding.get("onset") is not None:
                onset, _ = verify(finding["onset"])
                if onset and qualifier_branch(get, onset["id"], "onset"):
                    feature["onset"] = {"ontologyClass": {field:onset[field] for field in ("id","label")}}
                else:
                    add_review_reason(finding, "The term could not be verified as an HPO onset qualifier.")
            if (severity_record := finding.get("severity")) is not None:
                ontology = "pato" if ontology_class(severity_record, r"PATO:[0-9]{7}") else "hp"
                severity, _ = verify(severity_record, ontology)
                if severity and qualifier_branch(get, severity["id"], "severity"):
                    feature["severity"] = {field:severity[field] for field in ("id","label")}
                else:
                    add_review_reason(finding, "The term could not be verified as a severity qualifier.")
        feature_rows.append((id, finding, feature))
    features = []
    for id, finding, feature in feature_rows:
        if len(assertions[id]) > 1:
            finding.update(candidate_hpo=finding["hpo"], hpo=None, resolution="assertion_conflict")
            add_review_reason(finding, "This phenotype is reported as both present and absent. Review its timing and assertion before export.")
        elif feature not in features:
            features.append(feature)
    return {**review, "review_schema": "kash-gen-review-v1", "findings": findings, "needs_clinician_review": True,
            "phenopacket": {"phenotypicFeatures": features}}


def display(value):
    # Treat source spans as text even if the user pasted markup into their note.
    text = html.escape(str(value).replace("\n", " ").replace("\r", " "))
    return re.sub(r"([\\\x60*_\[\]|~])", r"\\\1", text)


def render(review):
    lines = ["# Phenotype harmonization review", "", DISCLAIMER, ""]
    for row in review["findings"]:
        evidence = display(row["evidence"])
        resolution = display(row.get("resolution", "unresolved"))
        status = display(row.get("status", "uncertain"))
        term = row.get("hpo")
        if row.get("resolution") == "matched" and ontology_class(term, r"HP:\d{7}"):
            summary = f"{display(term['label'])} ({display(term['id'])}) · {status}"
        else:
            summary = f"{resolution} · {status}"
        lines.append(f"- “{evidence}” → {summary}")
        if row.get("confirmed_rewrite"):
            lines.append(f"  - Confirmed wording — {display(row['confirmed_rewrite'])}")
        if row.get("review_reason"):
            lines.append(f"  - Review — {display(row['review_reason'])}")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = build_review(json.loads(args.input.read_text(encoding="utf-8-sig")))
    except (OSError, ValueError):
        parser.exit(2, "Invalid review input. Expected a JSON findings list with original evidence spans.\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
