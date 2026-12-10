"""Record the final DR11 grades authorized in chat using the standard importer."""
import argparse
import csv
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.v17_verify import digest, ingest, rows

MANIFEST = "ae2cbde8049932e73dedd291ecb969a3d6d469572b5d510be926f84460a6dfa5"
ORDER = "8a000cf63944a5ee459499d47a4ab2e5409b085796fabbce87def45baa2e5945"
QUOTE = (
    "And I've already checked these 48 new candidates and the conclusion is: "
    "all of them seem to be true. So I won't give you the csv file."
)


def main(root, public, dest):
    assert digest(root / "manifest.json") == MANIFEST
    seal = json.loads((root / "manifest.json").read_text())
    form = rows(root / "remaining_assessment.csv")
    ids = [row["number"] for row in form]
    assert ids == seal["ids"] and len(set(ids)) == 48
    assert hashlib.sha256(("\n".join(ids) + "\n").encode()).hexdigest() == ORDER
    with TemporaryDirectory() as tmp:
        returned = Path(tmp) / "authorized.csv"
        with returned.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=("number", "assessment", "notes"))
            writer.writeheader()
            writer.writerows(dict(number=n, assessment="1", notes="") for n in ids)
        ingest(root, public, returned, dest)
        (dest / "authorized.csv").write_bytes(returned.read_bytes())
    master = rows(dest / "science_master.csv")
    assert len(master) == 407
    assert Counter(r["assessment"] for r in master) == {"1": 163, "0": 80, "": 164}
    selected = [r for r in master if r["assessment"] == "1"
                and r["science_state"] != "known_positive_control"]
    assert len(selected) == 161
    supported = sum(r["science_state"] == "locally_supported" or r["number"] in ids for r in selected)
    assert supported == 115
    snapshot = dest / "label_snapshot.json"
    receipt = json.loads(snapshot.read_text())
    assert receipt["eligible_with_blank_assessment"] == 0
    receipt.update(provenance=dict(
        type="explicit_user_chat",
        quotation=QUOTE,
        recorded_at=datetime.now(timezone.utc).isoformat(),
        source_thread="6b18d7d8-997c-83ea-8976-4bf18b7e5ed9",
        ordered_assessment_id_sha256=ORDER,
        scope="sealed 48 IDs",
    ), retained_with_local_support=supported, retained_with_limitations=len(selected)-supported)
    snapshot.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("public", type=Path)
    parser.add_argument("dest", type=Path)
    main(**vars(parser.parse_args()))
