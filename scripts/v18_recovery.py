"""Publish named frozen benchmark recovery and finite-sample intervals."""
import argparse
import csv
from pathlib import Path

from scipy.stats import beta

SOURCE = Path("results/v14/census_comparison/known_recovery_summary.csv")
TEMPLATES = Path("results/v14/science_v1_20261209/known_population_scope.csv")


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write(path, data):
    with path.open("w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def exact(k,n):
    if not n:
        return "", ""
    return (float(beta.ppf(.025,k,n-k+1)) if k else 0.,
            float(beta.ppf(.975,k+1,n-k)) if k<n else 1.)


def main(out):
    templates = {r["name"]:r for r in rows(TEMPLATES)}
    data = []
    for r in rows(SOURCE):
        model = templates.get(r["name"],{})
        qualifying = r["formal_main_distance"]=="True" and r["centre_in_qualified_mask"]=="True"
        spatial = r["ordinary_spatial_match"]=="True"
        joint = r["retained_dm_within_0p25"]=="True"
        step = ("outside_formal_DM" if r["formal_main_distance"]!="True"
                else "outside_qualified_mask" if not qualifying
                else "position_and_distance" if joint else "position_only" if spatial
                else "no_spatial_detection")
        data.append(dict(**r,eligible=qualifying,recovery_stage=step,template_scope=model.get("group",""),
                         benchmark_iso_age_Gyr=model.get("age_model_Gyr",""),
                         benchmark_iso_feh=model.get("FeH_iso","")))
    eligible = [r for r in data if r["eligible"]]
    groups = dict(
        all_formal=eligible,
        rh_3_15=[r for r in eligible if 3<=float(r["r_h_pc"])<15],
        rh_15_30=[r for r in eligible if 15<=float(r["r_h_pc"])<30],
        rh_3_30=[r for r in eligible if 3<=float(r["r_h_pc"])<30],
        theta_below_0p5=[r for r in eligible if float(r["theta_h_arcmin"])<.5])
    groups.update({f"distance_{lo}_{hi}":[r for r in eligible if lo<=float(r["D_kpc"])<hi]
                   for lo,hi in [(20,45),(45,90),(90,142)]})
    groups.update({f"M_V_{lo}_{hi}":[r for r in eligible if r["M_V"] and lo<=float(r["M_V"])<hi]
                   for lo,hi in [(-21,-6),(-6,-3),(-3,-1),(-1,5)]})
    groups.update({f"Tan_{s}":[r for r in eligible if r["tan_assignment"]==s]
                   for s in sorted({r["tan_assignment"] for r in eligible}) if s})
    result=[]
    for name,g in groups.items():
        n=len(g)
        a=sum(r["ordinary_spatial_match"]=="True" for r in g)
        j=sum(r["retained_dm_within_0p25"]=="True" for r in g)
        low,high=exact(a,n)
        dl,dh=exact(j,n)
        result.append(dict(stratum=name,N=n,spatial=a,joint=j,spatial_lo=low,spatial_hi=high,joint_lo=dl,joint_hi=dh))
    assert [(r["N"],r["spatial"],r["joint"]) for r in result[:5]]==[(67,49,40),(17,5,3),(13,11,9),(30,16,12),(12,3,1)]
    out.mkdir(exist_ok=True,parents=True)
    write(out/"known_recovery.csv",data)
    write(out/"known_recovery_intervals.csv",result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    main(p.parse_args().out)
