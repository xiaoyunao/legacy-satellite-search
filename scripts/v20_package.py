"""Build one author-facing package from the frozen decision and private measurements."""
from pathlib import Path
import csv,json,sys,shutil
import numpy as np
from scripts.v20_selection import save,read
from scripts.v20_figures import base,sky,views,selection

def validation_figures(root, package, figures):
    from matplotlib.font_manager import findfont
    from scripts.v14_double_pdf import make_pdf,verify_pdf
    from scripts.v20_figures import controls
    evidence=json.loads((root/'evidence_summary.json').read_text())
    controls(figures,evidence,json.loads((root/'control_diagnostics.json').read_text()))
    source=root/'package/validation'
    pages=[]
    for name,key in [('DELVE 4','control-119'),('DELVE 5','control-24')]:
        fit=evidence['controls'][key]
        lo,mid,hi=fit['properties']['rh_pc']
        pages.append(dict(label=name,parameter_line=f'Native circularized radius {mid:.1f} pc (68% interval {lo:.1f} to {hi:.1f} pc)',
                          images=[dict(path=str(source/'atlas'/f'{name}-{scale}.png')) for scale in ['wide','core']]))
        for path in (source/'figures').glob(name+'*'):
            shutil.copy2(path,figures/path.name)
    pdf=package/'known_weak_controls.pdf'
    make_pdf(pdf,pages,Path(findfont('DejaVu Sans')),subject='Published weak systems used for calibration')
    verify_pdf(pdf,pages)
    for path in (source/'atlas').glob('*-values.npz'):
        shutil.copy2(path,figures/path.name)


def main(root,mask):
    if (root/"reconciliation.json").exists():
        from scripts.v21_delivery import deliver
        return deliver(root,mask)
    d=json.loads((root/'selection.json').read_text());tab=Path('results/v14/fixed_catalog_20261212')
    package=root/'delivery';package.mkdir(exist_ok=True);f=package/'figures';f.mkdir(exist_ok=True)
    for name in ['known_recovery.csv','benchmark_summary.json','compact_efficiency.csv','resolved_content.csv','compact_loss_mechanisms.csv','johnson_v_check.csv']:
        shutil.copy2(tab/name,package/name if name=='known_recovery.csv' else f/name)
    rows=[];data={};pages=[];mrows=[];srows=[];base()
    for key,label in d['mapping'].items():
        v=json.loads((root/'physical'/(key+'.json')).read_text());modes=sorted(v['modes'],key=lambda r:-r['mass'])
        pr=v['properties'];ra,dec=v['adopt_ra_dec']
        row=dict(name=label,ra_deg=ra,dec_deg=dec,l_deg=v['sky'][0],b_deg=v['sky'][1])
        for n in ['dm','distance_kpc','theta_arcmin','rh_pc','MV','L_V_solar','living_mass_msun','muV','Rgal_kpc','Zgal_kpc','members','bright_members']:
            lo,mid,hi=pr[n];row.update({n:mid,n+'_lo':lo,n+'_hi':hi})
        row.update(distance_mode_probability=modes[0]['mass'],field_log_evidence=v['score'],effective_stellar_members=v['quality']['neff'],
                   shape_status=v['shape']['status'],posterior_effective_samples=v['posterior_ess'],grid_edge_mass=v['fraction_edge'],
                   systematic_light='SSP and selection conditional',evidence='photometric candidate')
        for n in ('candidate_ra_deg','candidate_dec_deg'):
            row[n+'_lo'],_,row[n+'_hi']=pr[n]
        shape=v['shape']; row.update(ellipticity_moment=shape.get('moment_ellipticity',[None]*3)[1],
            position_angle_deg=shape.get('position_angle_deg'),position_angle_offsets_deg=json.dumps(shape.get('offset_interval_deg',[])),
            pmra_mas_yr=json.dumps(v['motion'][0]) if v['motion'] else None,pmdec_mas_yr=json.dumps(v['motion'][1]) if v['motion'] else None,
            dominant_source_sensitivity=v['quality']['after_top3'],secure_foreground_count=d['decisions'][key].get('secure_foreground_count',0),
            followup_g0_lo=v['forecast']['dereddened_native_g_bin'][0],followup_g0_hi=v['forecast']['dereddened_native_g_bin'][1],
            followup_additional_stars=json.dumps(v['forecast']['predicted_additional']),followup_diameter_arcmin=v['forecast']['proposed_diameter_arcmin'],
            followup_seeing_arcsec=v['forecast']['fwhm_arcsec'],followup_reason=v['forecast']['criterion'])
        rows.append(row)
        with np.load(root/'physical'/(key+'.npz')) as p:
            a={str(n):x.copy() for n,x in zip(p['columns'],p['draws'].T)}
            a['Rgal_kpc']=p['galactocentric'];a['modes']=modes;data[label]=a
            for g,lo,mid,hi in zip(p['stellar_g_edges'][:-1],*np.percentile(p['stellar_lf'],[16,50,84],axis=0)):
                srows.append(dict(name=label,g0_lo=g,g0_hi=g+.5,members_lo=lo,members_median=mid,members_hi=hi))
        for m in modes:mrows.append(dict(name=label,dm_peak=m['dm_peak'],mass=m['mass'],range_lo=m['range'][0],range_hi=m['range'][1],properties=json.dumps(m['physical'])))
        nalt=sum(m['mass']>=.1 for m in modes)-1
        pages.append(dict(label=label,parameter_line=f"DM {row['dm']:.2f} [{row['dm_lo']:.2f}, {row['dm_hi']:.2f}] mag   |   rₕ {row['rh_pc']:.1f} [{row['rh_pc_lo']:.1f}, {row['rh_pc_hi']:.1f}] pc   |   Mᵥ {row['MV']:.1f} [{row['MV_lo']:.1f}, {row['MV_hi']:.1f}]",note='Additional distance mode carries at least 10% probability.' if nalt>0 else '',
                          images=[dict(path=str(root/'package/atlas'/(label+'-'+s+'.png'))) for s in ('wide','core')]))
    assert [r['name'] for r in rows]==[f'DR11-{j:03d}' for j in range(1,len(rows)+1)]
    assert [r['ra_deg'] for r in rows]==sorted(r['ra_deg'] for r in rows)
    if d['frozen'] and rows:
        save(package/'DR11_candidates.csv',rows);save(f/'distance_modes.csv',mrows);save(f/'stellar_luminosity_distributions.csv',srows)
        from scripts.v14_double_pdf import make_pdf,verify_pdf
        from matplotlib.font_manager import findfont
        make_pdf(package/'DR11_candidates.pdf',pages,Path(findfont('DejaVu Sans')),subject='DR11 stellar-system candidates')
        verify_pdf(package/'DR11_candidates.pdf',pages)
        for v in (root/'package/figures').iterdir():
            if v.is_file():shutil.copy2(v,f/v.name)
        views(f,rows,data,read(Path('references/census_comparison/lvdb_20261212.csv')))
    if not d['frozen']:
        views(f,[],{},read(Path('references/census_comparison/lvdb_20261212.csv')))
    sky(f,mask,rows);selection(f,rows,data,tab,d['frozen'])
    if (root/'evidence_summary.json').exists():validation_figures(root,package,f)
    print('frozen',d['frozen'],'catalog rows',len(rows),'package',package)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
