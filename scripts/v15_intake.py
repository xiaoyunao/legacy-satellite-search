"""Rebuild next-stage private human bindings from the exact three accepted releases."""

from pathlib import Path
from ls_satsearch.run import sha, read_csv, write_csv, write_json
from scripts.v15_candidate import OLD, OUT, read
from scripts.v14_post_review import verify


def main():
    inputs = read(OLD / "intake.json")["files"]
    for k, v in inputs.items():
        verify(OLD / k, v["filled"])
    nform = OUT / "N_filled.csv"
    verify(nform, "5760ecb6266312aea8dfb1b78e0e61bd80aadf6e6c072cd9c4c613159ac80d6e")
    receipt = read(OLD / "additional_receipt.private.json")
    verify(OLD / "additional_review.pdf", receipt["proof"]["sha256"])
    grades = read_csv(nform)
    ids = [r["number"] for r in grades]
    assert ids == read(OLD / "new_review_ids.json") == [r["number"] for r in receipt["sources"]]
    master = read_csv(OLD / "private_master.csv")
    evidence = {r["number"]: r for r in read_csv(OLD / "new_screen_summary.csv")}
    for h, s in zip(grades, receipt["sources"]):
        r = evidence[h["number"]].copy()
        assert r["scan_hash"] == s["scan"] and r["membership_hash"] == s["membership"]
        r.update(
            batch="N",
            assessment=h["assessment"],
            notes=h.get("notes", ""),
            confidence_archived_only=h.get("confidence", ""),
        )
        master.append(r)
    assert (
        len(master) == 195
        and sum(r["assessment"] == "1" for r in master) == 115
        and len({r["unit"] for r in master}) == 195
    )
    dest = OUT / "joined.csv"
    if dest.exists():
        assert list(read_csv(dest)) == master or all(
            all(v == b.get(k, "") for k, v in a.items()) for a, b in zip(master, read_csv(dest))
        )
    else:
        write_csv(dest, master)
    eligible = [
        r["number"]
        for r in master
        if r["assessment"] == "1"
        and r["disposition"] in ("locally_supported_pending_controls", "photometric_follow_up")
    ]
    assert len(eligible) == 81
    write_json(
        OUT / "plan.json",
        dict(
            eligible=eligible,
            pilot=["22", "65", "67", "80", "S02", "S06", "S01", "24", "119", "28", "N140"],
            grade_sha=sha(nform),
            pdf_sha=receipt["proof"]["sha256"],
        ),
    )


if __name__ == "__main__":
    main()
