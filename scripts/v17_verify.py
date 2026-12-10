"""Independently read the sealed private catalogue and optionally import returned grades."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from html.parser import HTMLParser

csv.field_size_limit(32 << 20)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


class ReviewLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.inside = False
        self.objects = []
        self.review = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "section" and a.get("id") == "review":
            self.inside = True
        if tag == "article":
            self.objects.append(a["id"].removeprefix("obj-"))
        if self.inside and tag == "a":
            self.review.append(a["href"].removeprefix("#obj-"))

    def handle_endtag(self, tag):
        if tag == "section":
            self.inside = False


def check(root, public):
    seal = json.loads((root / "manifest.json").read_text())
    assert (
        digest(root / "manifest.json")
        == json.loads(public.read_text())["private_manifest_sha256"]
    )
    for path, h in {**seal["files"], **seal["figures"]}.items():
        # The three supporting disposition tables are held in the private NERSC archive.
        if (
            path in {"mode_status.csv", "record_terminal.csv", "seed_terminal.csv"}
            and not (root / path).is_file()
        ):
            continue
        assert digest(root / path) == h, path
    catalog = rows(root / "science_master.csv")
    ids = []
    for r in catalog:
        alts = json.loads(r["alternate_measurements"])
        admitted = set()
        for alt in alts:
            e = alt["entry_evidence"]
            env = e["environment"]
            clean = (
                env.get("sga_radius") in (None, "") or float(env["sga_radius"]) > 3
            ) and float(env["separation"]) > max(5, 2 * float(env["known_rh"] or 0))
            passes = (
                clean
                and e["dual_checks_pass"]
                and alt["state"] == "matched_sky_supported"
                and alt["sky_N"] >= 16
                and alt["sky_k"] == 0
            )
            assert passes == e["qualifies"]
            if passes:
                admitted.add(alt["branch"])
        assert admitted == set(json.loads(r["qualifying_branches"]))
        wanted = not r["assessment"] and bool(admitted)
        assert wanted == (r["catalog_disposition"] == "remaining_assessment")
        if wanted:
            assert r["primary_characterization_mode"] in admitted and r["figure_sha256"]
            assert r["colour_pull_dm"] and r["colour_model_reference"]
            ids.append(r["number"])
    reader = ReviewLinks()
    reader.feed((root / "index.html").read_text())
    assert len(reader.objects) == len(set(reader.objects)) == len(catalog)
    assert set(reader.objects) == {r["number"] for r in catalog}
    form = rows(root / "remaining_assessment.csv")
    assert all(not r["assessment"] for r in form)
    assert sorted(ids) == seal["ids"] == reader.review == [r["number"] for r in form]
    print(
        f"{len(catalog)} unique objects, {len(ids)} fixed assessments; master, reader, form and evidence hashes agree."
    )
    return catalog, seal


def ingest(root, public, returned, out):
    catalog, seal = check(root, public)
    grades = rows(returned)
    assert sorted(r["number"] for r in grades) == seal["ids"]
    assert all(r["assessment"] in {"0", "1"} for r in grades)
    by = {r["number"]: r for r in grades}
    original_ids = {r["number"] for r in catalog}
    previous = {r["number"]: dict(r) for r in catalog if r["assessment"]}
    result = []
    for r in catalog:
        if r["number"] in by:
            assert not r["assessment"]
            f = by[r["number"]]
            r.update(assessment=f["assessment"], human_notes=f.get("notes", ""))
        # catalog_disposition and followup_priority describe the historical selection.
        if r["assessment"]:
            status = "assessed"
        elif r["catalog_disposition"] == "remaining_assessment":
            status = "needs_assessment"
        else:
            status = "not_selected_for_review"
        r["current_review_status"] = status
        result.append(r)
    final_ids = {r["number"] for r in result}
    preserved = sum(
        all(r[k] == value for k, value in previous[r["number"]].items())
        for r in result
        if r["number"] in previous
    )
    assigned = sum(r["current_review_status"] == "assessed" for r in result)
    pending = sum(r["current_review_status"] == "needs_assessment" for r in result)
    assert preserved == len(previous) == seal["old_assessments"]
    assert assigned == preserved + len(by) and not pending and final_ids == original_ids
    out.mkdir(parents=True, exist_ok=False)
    with (out / "science_master.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=result[0].keys())
        w.writeheader()
        w.writerows(result)
    retained = [
        r["number"]
        for r in result
        if r["assessment"] == "1" and r["science_state"] != "known_positive_control"
    ]
    receipt = dict(
        selection_release=seal["release"],
        selection_manifest=digest(root / "manifest.json"),
        submitted_file=digest(returned),
        labelled_catalog=digest(out / "science_master.csv"),
        retained_science_positions=retained,
        retained_count=len(retained),
        final_set_assessed=len(by),
        earlier_assessments_preserved=preserved,
        total_assessed=assigned,
        eligible_with_blank_assessment=pending,
        candidate_ids_added=len(final_ids - original_ids),
        candidate_ids_removed=len(original_ids - final_ids),
        manual_review_status="complete",
    )
    (out / "label_snapshot.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(
        f"{len(by)} final assessments imported, {preserved} earlier preserved, {assigned} assessed, {pending} pending."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("public_summary", type=Path)
    p.add_argument("--returned", type=Path)
    p.add_argument("--snapshot", type=Path)
    a = p.parse_args()
    if a.returned and a.snapshot:
        ingest(a.root, a.public_summary, a.returned, a.snapshot)
    elif a.returned or a.snapshot:
        p.error("--returned and --snapshot are used together")
    else:
        check(a.root, a.public_summary)
