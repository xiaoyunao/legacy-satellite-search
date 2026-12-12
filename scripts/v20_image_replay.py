"""Apply the registered native-background model to saved blind image-trial positions."""
import sys,json
from pathlib import Path
import numpy as np
import yaml
from scripts.v18_replay import native,ROOT,MATCHED,DATA,read,combine,sha,select
from scripts.v20_window import window
from scripts.v20_inputs import save_field,write_json,OLD
from scripts.v20_native import fit
from scripts.v20_physical import run

def main(out,site):
    d=out/'trials'/site;d.mkdir(parents=True,exist_ok=True);(d/'fields').mkdir(exist_ok=True)
    archived=OLD.parent/'post_review_analysis_20261210/evidence/replay'
    cfg=read(ROOT/'registration.json')['configuration']; reg=read(ROOT/'registration.json')
    info,plan,_=native.context(site)
    spec=next(v for v in yaml.safe_load(MATCHED.read_text())['fields'] if v['id']==info['background'])
    spec=dict(spec,width=reg['width_deg'],buffer_arcmin=reg['buffer_arcmin'],role='injection_control')
    scan=dict(field=spec,config=cfg,inputs=read(ROOT/(site+'.json'))['real_mask_inputs'],model_sha256=sha(DATA/'resources'/cfg['isochrone']))
    write_json(d/'native_scan.json',scan)
    b=dict(scan=str(d/'native_scan.json'),mode=dict(fit_ra_deg=info['ra_deg'],fit_dec_deg=info['dec_deg']))
    f,area,raw,_,_,_,model,cfg,_=window(b,58);x,y=f.xy(raw['RA'],raw['DEC']);center=f.xy(float(info['ra_deg']),float(info['dec_deg']));splice=plan['splice_radius_arcmin']
    outer=raw[np.hypot(x-center[0],y-center[1])>=splice];work={}
    for p in sorted(archived.glob(site+'-[0-9][0-9].json')):
        rr=read(p);modes=[m for m in rr['modes'] if m.get('truth_position_match')]
        if not modes or rr['input']['spatial']!='True':continue
        mode=max(modes,key=lambda m:m['C_TS'])
        key='control-trial'+rr['input']['trial']
        work[key]={'aliases':[],'trial':rr['input']['trial'],'seed_mode':mode}
        target=d/'fields'/(key+'.npz')
        if target.exists():continue
        folder=DATA/'image-v14_repeat'/site/f"trial{int(rr['input']['trial']):02d}"
        inner,actual=native.native_table(folder)
        if sha(actual)!=rr['tractor_sha256']:raise ValueError('injected catalog changed')
        raw=combine(f,outer,inner,center,splice)
        s,_,valid,mag,ok=select(raw,f,area,cfg);ids=raw[['RELEASE','BRICKID','OBJID']][ok]
        bind=dict(mode=dict(fit_ra_deg=mode['ra_deg'],fit_dec_deg=mode['dec_deg'],fit_rh_arcmin=mode['rh_arcmin']))
        save_field(target,bind,scan,(f,area,raw,s,valid,mag,model,cfg,ids))
    write_json(d/'inputs.json',work)
    for k in work:
        fit(d,k,.0625,0,1024);run(d,k,d/'inference/0.0625-0')
        print(site,k,flush=True)
if __name__=='__main__':
    out=Path(sys.argv[1])
    if sys.argv[2]=='three':
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(3) as pool:
            list(pool.map(main,[out]*3,[f'v14_south_response_{i}' for i in (1,2,3)]))
    else:
        main(out,sys.argv[2])

