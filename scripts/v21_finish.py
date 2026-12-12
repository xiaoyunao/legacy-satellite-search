"""Finalize the host-sensitive rows and assemble the author products."""
from pathlib import Path
import sys
from scripts.v21_environment import main as environment
from scripts.v21_hosts import main as hosts
from scripts.v21_delivery import deliver
from scripts.v20_inputs import read,write_json

def main(out):
    environment(out,'hosts')
    environment(out,'positives')
    hosts(out)
    stress=[]
    for path in sorted((out/'environment').glob('control*.json')):
        v=read(path);h=v['host'] or {};model=out/'host_models'/path.name
        stress.append(dict(positive_control={'control-119':'DELVE 4','control-24':'DELVE 5'}.get(path.stem),host=h.get('name'),host_elliptical_rh=h.get('elliptical_radius'),host_dm=h.get('dm'),core=v['core_on'],host_sequence=v['host_on'],candidate_only=v['candidate_only_on'],disjoint_apertures=len(v['matched']),expected=v['matched_median'],profile=read(model) if model.exists() else None))
    write_json(out/'delivery/supporting/host_control_test.json',stress)
    deliver(out,out/'depth_raster.npz')
if __name__=='__main__':main(Path(sys.argv[1]))
