"""Re-measure radial transfer on cached image injections, without rendering new images."""
import json,sys
from pathlib import Path
import numpy as np
import yaml
from scripts.v20_inputs import DATA
from scripts.v13_image_trials import native_table,match_to,photometry,local_coordinates
from scripts.v14_post_images import ROOT
from scripts.v20_selection import read,save

from ls_satsearch.matched import joint_coverage
from ls_satsearch.data import sample_pixels
def run(root, *, with_cmd=False):
    rows=read(Path('results/v14/repeat_full/statistics/all_trial_diagnostics.csv'))
    cfg=yaml.safe_load(Path('configs/v13/matched/south/search.yaml').read_text())
    plan=yaml.safe_load(Path('configs/v13/matched/south/matched.yaml').read_text())
    cfg.update(radii_arcmin=plan['radii_arcmin'])
    records=[]
    for site in read(Path('configs/v14_paired_radius/image_fields.csv')):
        name=site['field'];loc=local_coordinates(site)
        spec=next(r for r in plan['fields'] if r['id']==site['background'])
        spec=dict(spec,width=plan['width_deg'],buffer_arcmin=plan['buffer_arcmin'])
        from ls_satsearch.data import Field
        saved=root.parent/'fixed_20261212'/'trials'/name
        with np.load(next((saved/'fields').glob('*.npz'))) as t:
            f=Field(**json.loads(str(t['field'])))
            ls=np.unpackbits(t['area'])[:np.prod(t['shape'])].reshape(t['shape']).astype(bool)
            cfg=json.loads(str(t['config']))
        area=joint_coverage(f,ls,DATA/'resources/ps1/ps1d_mask_v2.1.fits')
        base=DATA/'image-v14_repeat'/name
        blank,_=native_table(base/'blank');sky0=np.column_stack([blank['RA'],blank['DEC']])
        for row in rows:
            if row['arm']!='ls_base' or row['site']!=name:continue
            d=base/f"trial{int(row['trial']):02d}"
            truth=np.load(d/'truth.npy');s,_=native_table(d);sky=np.column_stack([s['RA'],s['DEC']])
            pos=np.column_stack([truth['ra'],truth['dec']])
            obs=(np.load(d/'injected_exposures.npy')[:,:2]>0).all(1)
            obs &=area[sample_pixels(f,area,*f.xy(*pos.T))]
            novel=match_to(sky,sky0,.8,loc)<0
            found=match_to(pos,sky[novel],.8,loc)
            link=np.where(found>=0,np.flatnonzero(novel)[np.maximum(found,0)],-1) if novel.any() else found
            psf,keep=photometry(s,link,f,area,cfg)
            if with_cmd:
                from scripts.v13_image_trials import template_paths
                from ls_satsearch.search import CMD, load_isochrone
                from ls_satsearch.data import select
                locus=load_isochrone(template_paths(DATA,cfg)[0])[2]
                chosen,_,_,_,index=select(s,f,area,cfg)
                sequence=np.zeros(len(s),bool)
                sequence[index]=CMD.top_hat(chosen[:,2:4],chosen[:,4:6],20.,locus)
                in_cmd=(link>=0)&sequence[np.maximum(link,0)]
                assert int(row['N_cmd_at_truth_dm'])==int((obs&in_cmd).sum()),(name,row['trial'],row['N_cmd_at_truth_dm'],int((obs&in_cmd).sum()))
            xy=np.stack(f.xy(*pos.T),axis=-1)-f.xy(float(row['truth_ra_deg']),float(row['truth_dec_deg']))
            rad=np.linalg.norm(xy,axis=1)/float(row['theta_h_arcmin'])
            assert [int(row[key]) for key in ('N_exposed','N_psf','N_used')]==[obs.sum(),(obs&psf).sum(),(obs&keep).sum()]
            for lo,hi in [(0,1),(1,2),(2,4),(4,np.inf)]:
                for mag,g in [('all',np.ones(len(rad),bool)),('20-22',(truth['g0']>=20)&(truth['g0']<22))]:
                    a=(rad>=lo)&(rad<hi)&g
                    records.append(dict(site=name,trial=row['trial'],population=row['latent_population_id'],radius=row['rh_pc'],brightness=row['expected_MV_proxy'],
                        recovered=row['spatial'],g=mag,r_over_rh_lo=lo,rendered=a.sum(),exposed=(a&obs).sum(),assigned=(a&obs&(link>=0)).sum(),psf=(a&obs&psf).sum(),selected=(a&obs&keep).sum()))
                    if with_cmd:
                        records[-1].update(cmd=int((a&obs&in_cmd).sum()),g_min=truth['g0'].min(),g_max=truth['g0'].max())
        print(name,len(records),flush=True)
    assert len(records)==144*8
    save(root/'radial.csv',records)
if __name__=='__main__':
    from scripts.v22_response import responses
    root=Path(sys.argv[1])
    if '--cmd' in sys.argv:
        run(root,with_cmd=True)
        sys.exit(0)
    if not (root/'radial.csv').exists():run(root)
    responses(root,root/'delivery/figures')
