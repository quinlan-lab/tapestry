"""Assemble the IGV candidate index from both audits and the local correction."""
import argparse
import csv
from pathlib import Path


def indexed(path):
    with path.open() as handle:
        return {r["event_id"]: r for r in csv.DictReader(handle, delimiter="\t")}


def summarize(exact, revised, corrected):
    junctions = "runs/2-evidence/evidence/junctions.tsv"
    prior = indexed(exact / junctions)
    audit = indexed(revised / "runs/2-evidence/audit/calls.tsv")
    held_out = indexed(revised / "holdout.tsv")
    for event, row in indexed(revised / junctions).items():
        evidence = audit.get(event, {})
        held_phase = held_out.get(event, {}).get("held_phase", "unavailable")
        audited = row["selection"] == "eligible"
        start, end = row["position1"], row["position2"]
        outside = audited and (int(row["audit_left"]) < int(start)
                               or int(row["audit_right"]) > int(end))
        phase_switch = row["outcome"] == "continuity"
        regenerated = phase_switch and corrected
        yield dict(
            event_id=event, parent=row["parent"], original_left=start, original_right=end,
            informative_left=row["informative_left"], informative_right=row["informative_right"],
            read_audit_left=row["audit_left"], read_audit_right=row["audit_right"],
            audited=int(audited), audited_beyond_original_bracket=int(outside),
            previous_outcome=prior[event]["outcome"], current_outcome=row["outcome"],
            audit_status=row["audit_status"], audit_reasons=row["reasons"],
            parental_phased_pair_read_counts=evidence.get("parent_haplotype_read_counts", ""),
            child_transmitted_pair_reads=evidence.get("child_recombinant_reads", ""),
            alternative_parental_pair_read_counts=row["alternate_counts"],
            held_out_parent_phase=held_phase,
            phase_switch_error="read_supported" if phase_switch else "not_established",
            stitched_and_methylation_regenerated=int(regenerated),
            incorrect_methylation_phasing="verified_in_local_window" if regenerated else "not_assessed",
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("exact", "revised", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--correction", type=Path, help="Verified 45.23 Mb window.tsv")
    args = parser.parse_args()
    corrected = False
    if args.correction:
        with args.correction.open() as handle:
            corrected = any(r["delta_pp"] and r["old_delta_pp"] and
                            abs(float(r["delta_pp"]) - float(r["old_delta_pp"])) > 1e-9
                            for r in csv.DictReader(handle, delimiter="\t"))
        if not corrected:
            parser.error("The correction table contains no changed scored CpGs")
    rows = list(summarize(args.exact, args.revised, corrected))
    with args.output.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
