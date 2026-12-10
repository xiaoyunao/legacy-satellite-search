"""Convert actual parent allocations and step telemetry into one cost ledger."""

import argparse
import csv
from pathlib import Path


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="|"))


def cpu_seconds(elapsed):
    parts = elapsed.split(":")
    return sum(float(v) * 60**i for i, v in enumerate(reversed(parts)))


def rss_kb(record):
    val = record["MaxRSS"]
    if not val:
        return 0
    return (
        float(val[:-1]) * {"K": 1, "M": 1024, "G": 1024**2}.get(val[-1], 1)
        if val[-1].isalpha()
        else float(val) / 1024
    )


def main(parents, steps, out):
    rows = []
    steps = read(steps)
    for r in read(parents):
        if not r["JobName"].startswith("ls16-"):
            continue
        tres = dict(kv.split("=", 1) for kv in r["AllocTRES"].split(",") if "=" in kv)
        units = int(tres.get("billing", 0))
        seconds = int(r["ElapsedRaw"])
        workers = [
            s
            for s in steps
            if s["JobIDRaw"].startswith(r["JobIDRaw"] + ".") and not s["JobIDRaw"].endswith(".extern")
        ]
        cpu = sum(cpu_seconds(s["TotalCPU"]) for s in workers)
        core_s = sum(int(s["ElapsedRaw"]) * int(s["AllocCPUS"]) for s in workers)
        rows.append(
            dict(
                job=r["JobIDRaw"],
                scope=r["JobName"],
                qos=r["QOS"],
                state=r["State"].split()[0],
                exit=r["ExitCode"],
                elapsed_s=seconds,
                billing_tres=units,
                mem=tres.get("mem", ""),
                step_cpu_seconds=round(cpu, 3),
                step_cpu_efficiency=round(cpu / core_s, 4) if core_s else "",
                max_step_rss_gib=round(max(map(rss_kb, workers), default=0) / (1024**2), 3),
                estimated_node_hours=units * seconds / (256 * 3600),
            )
        )
    assert rows and all(
        r["state"] in ("COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY") for r in rows
    ), rows
    assert sum(r["estimated_node_hours"] for r in rows) <= 2
    with out.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), sum(r["estimated_node_hours"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for key in ("parents", "steps", "out"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    main(args.parents, args.steps, args.out)
