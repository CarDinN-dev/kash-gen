"""Propose a gene list from HPO associations for approved patient phenotypes."""

import argparse
import hashlib
import json
from pathlib import Path
import re



def choose_genes(text, identifiers, generated):
    tokens = [value.upper() for value in re.split(r"[,;\s]+", text.strip()) if value]
    if tokens and tokens[0] in ("GENE", "SYMBOL", "GENE_SYMBOL", "GENE_ID", "HGNC_ID"):
        tokens.pop(0)
    known = {symbol.upper(): symbol for symbol in generated}
    stable = {identifier.upper(): symbol for identifier, symbol in identifiers.items()}
    known.update((symbol.upper(), symbol) for symbol in stable.values())
    resolved = [stable.get(re.sub(r"^(ENSG\d+)\.\d+$", r"\1", value)) or known.get(value) for value in tokens]
    unknown = [value for value, gene in zip(tokens, resolved) if not gene]
    if unknown:
        raise ValueError(f"Unrecognized gene identifiers: {', '.join(unknown[:10])}. Check the HGNC or OMIM identifiers.")
    if not resolved:
        raise ValueError("Provide at least one gene for review.")
    return list(dict.fromkeys(resolved))


def main():
    from case_session import GENE_LIST_SCHEMA, confirmed_phenotype_ids, gene_list_payload, load_helper, read_json, reviewed_case

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review", required=True, type=Path)
    parser.add_argument("--phenotype-approval", type=Path, required=True)
    parser.add_argument("--custom-genes", type=Path, help="User-supplied gene symbols or stable gene IDs")
    parser.add_argument("--proposal", type=Path, help="Previously displayed full HPO proposal for this review")
    parser.add_argument("--named-disease", help="Approved named subject disease ID already recorded in the review")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    stage, lookup, hpo_release = map(load_helper, ("prioritize_vcf", "lookup", "disease_evidence"))
    try:
        raw = args.review.read_bytes()
        review = reviewed_case(raw)
        proposal = {"schema": GENE_LIST_SCHEMA, "case_id": review["case_id"], "gene_source": "HPO",
                    "review_sha256": hashlib.sha256(raw).hexdigest(), "named_disease": args.named_disease}
        # Validate the review and named disease before any provider call.
        if args.named_disease and args.named_disease != review.get("named_subject_disease_id"):
            raise ValueError("The named disease must be recorded in the approved Part 1 review.")
        if args.output.exists():
            raise ValueError("Choose a new gene-list output file.")
        if args.named_disease and not re.fullmatch(lookup.DISEASE_ID, args.named_disease):
            raise ValueError("Named disease enrichment requires an approved public MONDO or ORPHA ID.")
        if args.custom_genes and args.custom_genes.stat().st_size > 128 * 1024:
            raise ValueError("The supplied gene list is too large.")
        if args.proposal and not args.custom_genes:
            raise ValueError("Use --proposal when preparing a custom list.")
        approval = read_json(args.phenotype_approval)
        confirmed = confirmed_phenotype_ids(raw, approval)
        if args.proposal:
            generated_raw = args.proposal.read_bytes()
            gene_list_payload(raw, generated_raw, allow_empty_proposal=True)
            proposal = json.loads(generated_raw)
            if proposal.get("origin") != "generated" or proposal["phenotype_approval"] != approval:
                raise ValueError("Use the full proposal for these confirmed phenotypes.")
            identifiers = proposal["gene_identifiers"]
            gene_source, hgnc = hpo_release.fetch_table(lookup.open_source, stage.HGNC, "HGNC", stage.hgnc_ids)
            identifiers = {**hgnc, **identifiers}
            proposal["gene_disease_evidence"]["sources"]["gene_identifiers"] = gene_source
            select_proposal(proposal, identifiers, args.custom_genes)
            write_proposal(raw, proposal, args.output, gene_list_payload)
            return
        active, pending = stage.confirmed_hpo(review, set(confirmed))
        if not active:
            raise ValueError("None of the approved present subject phenotypes could be verified live.")
        genes, identifiers, evidence, pinned = hpo_release.collect(lookup, stage, active, {})
        pending.extend({"id": id, "reason": "ID is not active in the pinned HPO release."}
                       for id in sorted(set(active) - pinned))
        if not pinned:
            raise ValueError("None of the approved HPO IDs are active in the pinned release.")
        unresolved = evidence["unresolved_gene_links"]
        proposal.update(
            genes=genes, phenotype_approval=approval,
            unresolved_gene_links=unresolved,
            gene_disease_evidence=evidence,
            named_disease_evidence={},
            hpo=[term for id, term in active.items() if id in pinned], hpo_pending=pending,
            hpo_without_gene_links=sorted(pinned - {row["hpo_id"] for rows in genes.values() for row in rows}),
        )
        select_proposal(proposal, identifiers, args.custom_genes)
        write_proposal(raw, proposal, args.output, gene_list_payload)
    except lookup.SourceFailure as exc:
        parser.error("The open gene-reference workflow could not complete. Check source accessibility or retry.")
    except (OSError, ValueError, TypeError, AttributeError) as exc:
        parser.error(str(exc))


def select_proposal(proposal, identifiers, custom):
    genes = proposal["genes"]
    keep = choose_genes(custom.read_text(encoding="utf-8-sig"), identifiers, genes) if custom else sorted(genes)
    selected = set(keep)
    proposal.update(
        origin="custom" if custom else "generated", selected_genes=keep,
        selected_gene_links={gene: genes.get(gene, []) for gene in keep},
        gene_identifiers={identifier: symbol for identifier, symbol in identifiers.items() if symbol in selected},
    )


def write_proposal(raw, proposal, output, validate):
    validate(raw, json.dumps(proposal).encode(), allow_empty_proposal=True)
    with output.open("x", encoding="utf-8") as stream:
        json.dump(proposal, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    if proposal["selected_genes"]:
        print(f"Prepared {len(proposal['selected_genes'])} genes for review. Confirm the chosen list before requesting a VCF.")
    else:
        print("HPO found no screenable genes. Offer the user the option to supply a custom list.")
    if proposal["unresolved_gene_links"]:
        print(f"{len(proposal['unresolved_gene_links'])} source links lack a screenable gene symbol and remain in the audit.")


if __name__ == "__main__":
    main()

