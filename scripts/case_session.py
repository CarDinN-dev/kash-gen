"""Record explicit local approvals and bind them to exact Kash-Gen inputs."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import re

REVIEW_SCHEMA = "kash-gen-review-v1"
GENE_LIST_SCHEMA = "kash-gen-gene-list-v2"
DIGEST = r"[0-9a-f]{64}"
CASE_ID = r"[a-zA-Z0-9_-]{1,64}"


def load_helper(name):
    spec = importlib.util.spec_from_file_location(f"kash_gen_{name}", Path(__file__).with_name(f"{name}.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def receipt(kind, payload):
    encoded = json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return {"version": 1, "kind": kind, "case_id": payload.get("case_id"),
            "digest": hashlib.sha256(encoded).hexdigest()}


def require(approval, kind, payload):
    if approval != receipt(kind, payload):
        raise ValueError(f"A matching {kind} approval is required for these inputs.")


def rewrite_payload(review, finding):
    case_id = review.get("case_id")
    if not isinstance(case_id, str) or not re.fullmatch(CASE_ID, case_id):
        raise ValueError("Rewrites require a local de-identified case ID.")
    fields = ("evidence", "subject", "status", "evidence_location", "observed_at", "confirmed_rewrite")
    data = {key: finding.get(key) for key in fields}
    for key in ("evidence", "confirmed_rewrite"):
        if not isinstance(data[key], str) or not data[key].strip():
            raise ValueError("A rewrite approval needs the original span and proposed sentence.")
    return {"case_id": case_id, **data}


def check_rewrite_approval(request, approval):
    if "rewrite_digest" not in request:
        if approval is not None:
            raise ValueError("The lookup request is missing the confirmed rewrite digest.")
        return
    expected = {"version": 1, "kind": "rewrite", "case_id": request.get("case_id"),
                "digest": request["rewrite_digest"]}
    if approval != expected:
        raise ValueError("This follow-up lookup requires approval of its exact rewrite in this case.")


def file_digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def reviewed_case(raw):
    review = json.loads(raw)
    if not isinstance(review, dict):
        raise ValueError("This workflow needs a completed Part 1 review.")
    case_id = review.get("case_id")
    if (review.get("review_schema") != REVIEW_SCHEMA or not isinstance(case_id, str)
            or not re.fullmatch(CASE_ID, case_id) or not isinstance(review.get("phenopacket"), dict)):
        raise ValueError("This workflow needs a completed Part 1 review with a de-identified case ID.")
    return review


def phenotype_payload(review_raw, ids):
    review = reviewed_case(review_raw)
    if (not isinstance(ids, list) or not ids
            or any(not isinstance(id, str) or not re.fullmatch(r"HP:[0-9]{7}", id) for id in ids)
            or len(ids) != len(set(ids))):
        raise ValueError("Choose distinct public HPO IDs from the completed review.")
    features = review["phenopacket"].get("phenotypicFeatures", [])
    exclusions = {feature.get("type", {}).get("id") for feature in features if feature.get("excluded") is True}
    positive = {feature.get("type", {}).get("id") for feature in features
                if feature.get("excluded") in (False, None)} - exclusions
    present = {row["hpo"].get("id") for row in review.get("findings", [])
               if row.get("subject") == "patient" and row.get("status") == "present"
               and row.get("resolution") == "matched" and isinstance(row.get("hpo"), dict)}
    if not set(ids) <= positive & present:
        raise ValueError("Approve only verified present subject phenotypes from the completed review.")
    return {"case_id": review["case_id"], "review_sha256": hashlib.sha256(review_raw).hexdigest(),
            "hpo_ids": sorted(ids)}


def confirmed_phenotype_ids(review_raw, approval):
    if not isinstance(approval, dict):
        raise ValueError("An approval for the confirmed phenotypes is required for gene selection.")
    payload = phenotype_payload(review_raw, approval.get("hpo_ids"))
    require(approval.get("approval"), "phenotypes", payload)
    return payload["hpo_ids"]


def gene_list_payload(review_raw, gene_raw, *, allow_empty_proposal=False):
    review = reviewed_case(review_raw)
    proposal = json.loads(gene_raw)
    review_hash = hashlib.sha256(review_raw).hexdigest()
    if (not isinstance(proposal, dict) or proposal.get("schema") != GENE_LIST_SCHEMA
            or proposal.get("gene_source") not in ("OMIM", "HPO")):
        raise ValueError("Prepare a gene list using confirmed phenotypes.")
    if proposal.get("case_id") != review["case_id"] or proposal.get("review_sha256") != review_hash:
        raise ValueError("The prepared gene list must come from this exact Part 1 review.")
    confirmed_ids = set(confirmed_phenotype_ids(review_raw, proposal.get("phenotype_approval")))
    if proposal.get("named_disease") and proposal["named_disease"] != review.get("named_subject_disease_id"):
        raise ValueError("The named disease must be recorded in the approved Part 1 review.")
    genes = proposal.get("selected_genes")
    origin = proposal.get("origin", "generated")
    if origin not in ("generated", "custom"):
        raise ValueError("The gene list must identify its selection source.")
    if (not isinstance(genes, list) or (not genes and not (allow_empty_proposal and origin == "generated"))
            or any(not isinstance(gene, str) or not re.fullmatch(r"[A-Z0-9][A-Z0-9.-]{0,63}", gene) for gene in genes)
            or len(genes) != len(set(genes))):
        raise ValueError("The proposal must contain distinct approved gene symbols.")
    links = proposal.get("selected_gene_links")
    if not isinstance(links, dict) or set(links) != set(genes):
        raise ValueError("Record the association evidence for every selected gene.")
    union = proposal.get("genes")
    if origin == "custom" and (not isinstance(union, dict) or any(links[gene] != union.get(gene, []) for gene in genes)):
        raise ValueError("Custom genes must retain exactly the evidence from the generated proposal, if available.")
    for gene, rows in links.items():
        if not isinstance(rows, list) or (origin == "generated" and not rows):
            raise ValueError("The selected gene has no association evidence.")
        for row in rows:
            if not isinstance(row, dict) or row.get("gene_symbol", "").upper() != gene or row.get("hpo_id") not in confirmed_ids:
                raise ValueError("Gene associations must match an approved phenotype and selected gene.")
            if proposal["gene_source"] == "HPO":
                valid = (row.get("source") == "HPO genes_to_phenotype"
                         and re.fullmatch(r"[1-9][0-9]*", str(row.get("ncbi_gene_id")))
                         and re.fullmatch(r"(?:OMIM|ORPHA|ORPHANET|DECIPHER|MONDO):[0-9]+", str(row.get("disease_id"))))
            else:
                valid = (row.get("source") == "OMIM" and row.get("mapping_key") == 3
                         and all(re.fullmatch(r"OMIM:[1-9][0-9]{5}", str(row.get(field))) for field in ("gene_id", "disease_id")))
            if not valid:
                raise ValueError("Invalid source association for selected gene.")
    return {"case_id": review["case_id"], "review_sha256": review_hash,
            "gene_list_sha256": hashlib.sha256(gene_raw).hexdigest()}


def variant_payload(review_file, vcf_file, sample, named_disease=None, gene_list_sha256=None):
    raw = review_file if isinstance(review_file, bytes) else review_file.read_bytes()
    review = reviewed_case(raw)
    case_id = review["case_id"]
    if not isinstance(sample, str) or not sample.strip() or any(c.isspace() for c in sample):
        raise ValueError("Part 2 approval needs the subject's confirmed VCF sample column.")
    if named_disease and named_disease != review.get("named_subject_disease_id"):
        raise ValueError("Named disease enrichment requires the reviewed subject disease in Part 1.")
    payload = {"case_id": case_id, "review_sha256": hashlib.sha256(raw).hexdigest(),
               "vcf_sha256": file_digest(vcf_file), "sample": sample, "named_disease": named_disease}
    if gene_list_sha256:
        payload["gene_list_sha256"] = gene_list_sha256
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    rewrite = actions.add_parser("confirm-rewrite", help="Record the user's approval of the exact proposed sentence.")
    rewrite.add_argument("--review", required=True, type=Path)
    rewrite.add_argument("--finding", required=True, type=int, help="One-based finding position")
    lookup = actions.add_parser("approve-lookup", help="Record authorization for the exact public vocabulary request.")
    lookup.add_argument("--request", required=True, type=Path)
    lookup.add_argument("--rewrite-approval", type=Path)
    phenotypes = actions.add_parser("approve-phenotypes", help="Record approval of the exact HPO IDs for gene selection.")
    phenotypes.add_argument("--review", required=True, type=Path)
    phenotypes.add_argument("--hpo-id", action="append", required=True)
    genes = actions.add_parser("approve-gene-list", help="Record the user's confirmation of the exact gene list.")
    genes.add_argument("--review", required=True, type=Path)
    genes.add_argument("--gene-list", required=True, type=Path)
    variant = actions.add_parser("approve-variant", help="Record Part 2 opt-in and confirmed subject-file pairing.")
    variant.add_argument("--review", required=True, type=Path)
    variant.add_argument("--vcf", required=True, type=Path)
    variant.add_argument("--sample", required=True)
    variant.add_argument("--gene-list", required=True, type=Path)
    variant.add_argument("--gene-approval", required=True, type=Path)
    for action in (rewrite, lookup, phenotypes, genes, variant):
        action.add_argument("--approved", action="store_true", help="The user explicitly authorized this exact action")
        action.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not args.approved:
        parser.error("Record explicit user approval for this action first.")
    try:
        if args.action == "confirm-rewrite":
            review = read_json(args.review)
            findings = review["findings"]
            if not 1 <= args.finding <= len(findings):
                raise ValueError("Select a finding in the review.")
            output = receipt("rewrite", rewrite_payload(review, findings[args.finding - 1]))
        elif args.action == "approve-lookup":
            request = read_json(args.request)
            load_helper("lookup").validate(request)
            confirmation = read_json(args.rewrite_approval) if args.rewrite_approval else None
            check_rewrite_approval(request, confirmation)
            output = {"request": request, "approval": receipt("lookup", request)}
            if confirmation:
                output["rewrite_approval"] = confirmation
        elif args.action == "approve-phenotypes":
            payload = phenotype_payload(args.review.read_bytes(), args.hpo_id)
            output = {"hpo_ids": payload["hpo_ids"], "approval": receipt("phenotypes", payload)}
        elif args.action == "approve-gene-list":
            output = receipt("gene-list", gene_list_payload(args.review.read_bytes(), args.gene_list.read_bytes()))
        else:
            stage = load_helper("prioritize_vcf")
            review_raw, gene_raw = args.review.read_bytes(), args.gene_list.read_bytes()
            choice = gene_list_payload(review_raw, gene_raw)
            require(read_json(args.gene_approval), "gene-list", choice)
            with stage.open_vcf(args.vcf) as stream:
                stage.vcf_header(stream, args.sample, require_csq=False)
            disease = json.loads(gene_raw).get("named_disease")
            payload = variant_payload(review_raw, args.vcf, args.sample, disease, choice["gene_list_sha256"])
            output = {**receipt("variant", payload), "sample": args.sample}
        with args.output.open("x", encoding="utf-8") as stream:
            json.dump(output, stream, indent=2)
            stream.write("\n")
    except ValueError as exc:
        parser.error(str(exc))
    except (OSError, EOFError, KeyError, TypeError, AttributeError):
        parser.error("Could not read the approval inputs or write a new local approval file.")


if __name__ == "__main__":
    main()

