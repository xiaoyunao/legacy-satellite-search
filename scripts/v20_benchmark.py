"""Publish the named benchmark, exact-binomial intervals and documented scope."""
from pathlib import Path
import csv,json,sys
from scipy.stats import beta
from scripts.v20_selection import read,save
def clean(name):
    return name.replace('Munoz','Muñoz').replace('Bootes','Boötes').replace('Gemini_I_DELVE_8','Gemini I (DELVE 8)').replace('_',' ')
def main(source,dest):
    dst=Path(dest);dst.mkdir(parents=True,exist_ok=True)
    rows=read(Path(source));internal=read(Path('references/census_comparison/lvdb_20261212.csv'))
    out=[]
    for r in rows:
        st='eligible' if r['eligible']=='True' else ('outside_distance' if r['formal_main_distance']=='False' else 'outside_qualified_footprint')
        out.append(dict(name=clean(r['name']),ra_deg=r['ra_deg'],dec_deg=r['dec_deg'],distance_kpc=r['D_kpc'],dm=r['literature_dm'],MV_mag=r['M_V'],rh_pc=r['r_h_pc'],theta_h_arcmin=r['theta_h_arcmin'],eligibility=st,match_radius_arcmin=r['position_match_radius_arcmin'],position_and_distance=int(r['ordinary_spatial_match']=='True' and r['retained_dm_within_0p25']=='True') if st=='eligible' else '',position_only=int(r['ordinary_spatial_match']=='True') if st=='eligible' else '',reference=r['reference']))
    assert len({r['name'] for r in out})==len(out)
    save(dst/'known_recovery.csv',out)
    eligible=[r for r in out if r['eligibility']=='eligible']
    summary={}
    for label,a,b in [('all',0,1e8),('3_to_under_15_pc',3,15),('15_to_under_30_pc',15,30),('3_to_30_pc',3,30.00000001)]:
        sub=eligible if label=='all' else [r for r in eligible if a<=float(r['rh_pc'] or -1)<b]
        n=len(sub);k=sum(r['position_and_distance'] for r in sub)
        summary[label]=dict(matched=k,eligible=n,fraction=k/n,interval_95=[beta.ppf(.025,k,n-k+1) if k else 0.,beta.ppf(.975,k+1,n-k) if k<n else 1.],position_matches=sum(r['position_only'] for r in sub))
    (dst/'benchmark_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary
if __name__=='__main__':print(main(*sys.argv[1:]))

