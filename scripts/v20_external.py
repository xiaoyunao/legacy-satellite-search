"""Reapply the native SDSS flag requirements at the fixed positions."""
from pathlib import Path
import sys
from scripts.v19_phot import measure, MASTER, read_csv
from scripts.v20_inputs import OLD,read,write_json

def main(out):
    stage=out/'external'
    stage.mkdir(exist_ok=True)
    for name in ('stars','fits','native','pixels','transfer','transfer2'):
        p=stage/name
        if not p.exists():p.symlink_to(OLD/name)
    rows={r['number']:r for r in read_csv(MASTER)}
    result=read(stage/'measurements.json') if (stage/'measurements.json').exists() else {}
    for key,g in read(OLD/'mapping.json').items():
        if key in result and result[key].get('sdss',{}).get('status')!='unavailable':continue
        result[key]={}
        for arm in ('ps1','sdss','delve','cadc'):
            p=OLD/'phot'/f'{key}-{arm}.json'
            if not p.exists():continue
            prior=read(p); data=prior
            if arm=='sdss' and (prior.get('source')=='local_DR12_PRIMARY' or prior.get('status')!='measured'):
                try:data=measure(stage,key,g,rows[g['anchor']],arm)
                except (ValueError,KeyError,OSError,IndexError) as error:data=dict(status='unavailable',reason=str(error))
            result[key][arm]=data
        write_json(stage/'measurements.json',result)
if __name__=='__main__':main(Path(sys.argv[1]))

