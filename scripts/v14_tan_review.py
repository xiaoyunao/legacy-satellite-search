"""Use the frozen DR11 review draw and saved C fits for Tan-format diagnostics."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from ls_satsearch.data import load_bricks, select
from ls_satsearch.run import field_cache, read_csv, sha, write_json
from ls_satsearch.search import load_isochrone
from ls_satsearch.tan_diagnostic import EDGES, DISPLAY, STEP, density, draw, mode_arrays, offsets
from scripts.v14_review_science import saved_members
from scripts.v14_review_science_batch import INPUT_KEY, name, read, source_tasks
from scripts.v14_tan_native import BRIGHT, boundary_comparison, edge_stats, native_grid, stats

VERSION = 'v14-final-3'
IMPLEMENTATION = tuple(Path(p) for p in (
    'scripts/v14_tan_review.py', 'scripts/v14_tan_native.py', 'src/ls_satsearch/tan_diagnostic.py'))
LABELS = ('all_psf','cmd_psf','all_extended','cmd_extended')
PILOT_IDS = {'P001':'galaxy_fragment','P007':'known_environment','P002':'ordinary_L0'}


@lru_cache(maxsize=2)
def bricks(root, region):
    return load_bricks(root, region)


def data_for_review(scan):
    root, data = (Path(os.environ[k]) for k in ('LS_DR11_ROOT', 'LS_SAT_DATA'))
    cfg = scan['config']
    template = data/'resources'/cfg['isochrone']
    if scan['status']!='complete' or sha(template)!=scan['model_sha256']:
        raise ValueError('Original complete scan and stellar template required')
    field, raw, area, _ = field_cache(root,data,scan['field'],cfg,None)
    sample, _, valid, mags, chosen = select(raw,field,area,cfg)
    types = np.char.strip(raw['TYPE'].astype('U'))
    ext = valid & np.isin(types,('REX','EXP','DEV','SER'))
    errors = np.column_stack([2.5/np.log(10)/(raw[f'FLUX_{b}'][ext]*np.sqrt(raw[f'FLUX_IVAR_{b}'][ext]))
                              for b in 'GR'])
    galaxies = np.column_stack((*field.xy(raw['RA'][ext],raw['DEC'][ext]),mags[ext],errors))
    return (field,area,sample,galaxies,raw[['RELEASE','BRICKID','OBJID']][chosen],load_isochrone(template)[2],
            raw['RA'][types=='PSF'],raw['DEC'][types=='PSF'],raw['MASKBITS'][chosen],hash_array(raw))


def plot_audit(path, geom, native, figures, counts):
    fig, panels = plt.subplots(2, 3, figsize=(12,8), layout='constrained')
    for ax, arr, title in zip(panels.flat,(native,geom,*counts[:3],figures[1]),
                              ('Native common g/r plus mask','Production support','Raw usable PSF counts',
                               'CMD PSF counts','Usable non-PSF counts','Normalized CMD density')):
        ax.imshow(arr,origin='lower',extent=[EDGES[0],EDGES[-1]]*2,cmap='Greys',
                  interpolation='nearest',aspect='equal')
        ax.set(xlim=(-30,30),ylim=(-30,30),xlabel='East (arcmin)',ylabel='North (arcmin)',title=title)
    fig.savefig(path,dpi=150)
    plt.close(fig)


def measure(path, scan, data, context, member_path, pilot=False, context_path=None):
    field, area, sample, galaxies, selected_ids, locus, psf_ra, psf_dec, source_bits, catalog_sha = data
    mode = context['mode']
    centre = tuple(float(mode[k]) for k in ('fit_ra_deg','fit_dec_deg'))
    previous, xy, points = mode_arrays(field,area,sample,galaxies,locus,mode,centre)
    directory = Path(os.environ['LS_DR11_ROOT'])
    cfg = scan['config']
    region = cfg.get('region','south')
    actual, gr, bits, g_depth, coadds = native_grid(directory,region,bricks(directory,region),field,centre)
    native = actual & (gr == 3) & ((bits & (1 | sum(1<<b for b in cfg['reject_maskbits'])))==0)
    geom = previous & native
    def grid_cut(p, good):
        p = p[np.max(abs(p),axis=1)<EDGES[-1]]
        j,i = ((p-EDGES[0])/STEP).astype(int).T
        return p[good[i,j]]
    points = [grid_cut(p,geom) for p in points]
    maps, counts = zip(*(density(p,geom) for p in points))
    near = ((abs((psf_ra-centre[0]+180)%360-180)<1.4/max(.04,np.cos(np.deg2rad(centre[1])))) &
            (abs(psf_dec-centre[1])<1.4))
    raw_psf = offsets(psf_ra[near],psf_dec[near],centre)
    from ls_satsearch.paper_diagnostic import histogram
    raw_psf_counts = histogram(raw_psf,EDGES)
    members, prob, integrity = saved_members(member_path,mode,selected_ids)
    radius = min(7.,max(2.,1.5*float(mode['fit_rh_arcmin'])))
    evidence = {key:stats(p,geom,radius) for key,p in zip(LABELS,points)}
    wide_evidence = (stats(points[1],geom,min(15.,float(mode['fit_rh_arcmin'])))
                     if float(mode['fit_rh_arcmin'])>8 else None)
    footprint = edge_stats(geom,actual,gr,bits,radius)
    images = context.get('outputs',{})
    image_checks = []
    for f,h in images.items():
        p = Path(f)
        if p.name != 'images.png':
            continue
        if not p.is_absolute():
            p = context_path.parent/p
        if sha(p) != h:
            raise ValueError('Saved native image evidence changed')
        image_checks.append(h)
    seed = context.get('original_discovery_seed',{})
    fit_shift = offsets([float(seed.get('ra_deg',centre[0]))],
                        [float(seed.get('dec_deg',centre[1]))],centre)
    top = members[np.argsort(prob)[-3:]]
    plotted_ids = np.column_stack([selected_ids[k] for k in ('RELEASE','BRICKID','OBJID')]).astype('<i8')
    metrics = dict(radius_arcmin=radius, footprint=footprint, native_coadds=coadds,
                   native_image_hashes=image_checks, footprint_pixel_counts=dict(
                       production=int(previous[DISPLAY].sum()),native=int(native[DISPLAY].sum()),
                       intersection=int(geom[DISPLAY].sum())),
                   boundary=boundary_comparison(previous,native,dict(zip(LABELS,maps)),
                       dict(zip(LABELS,counts),raw_psf=raw_psf_counts)),
                   counts=evidence, wider_cmd_counts=wide_evidence, membership_integrity=integrity,
                   C={k:mode.get(k) for k in ('ts','C_refit_TS_without_top3','top3_membership_fraction',
                       'effective_members','fit_dm','fit_rh_arcmin')},
                   fit_shift_arcmin=float(np.hypot(*fit_shift[0])),
                   membership_sha256=sha(member_path), production_coverage_sha256=hash_array(area),
                   native_review_map_sha256=hash_array(np.stack((native,geom))),
                   selected_source_ids_sha256=hash_array(plotted_ids),
                   scan_cache_catalog_array_sha256=catalog_sha,
                   fit_centre=list(centre),
                   strong_member_keys=sorted(hash_array(row) for row in plotted_ids[members[prob>=.10]]),
                   strongest_sources_bright_mask_count=int(((source_bits[top]&BRIGHT)!=0).sum()),
                   strongest_sources_galaxy_mask_count=int(((source_bits[top]&(1<<12))!=0).sum()),
                   local_observing=context.get('environment',{}))
    observed_depth = g_depth[DISPLAY & (gr==3) & np.isfinite(g_depth) & (g_depth>0)]
    metrics['native_brick_g_depth_p10_p90'] = np.quantile(observed_depth,[.1,.9]).tolist() if len(observed_depth) else []
    path.mkdir(exist_ok=True,parents=True)
    plot = path/'tan.png'
    metrics['display'] = draw(plot,xy,sample,locus,float(mode['fit_dm']),maps[1],members,prob)
    metrics['plot_sha256'] = sha(plot)
    if pilot:
        diagnostic = path/'support.png'
        plot_audit(diagnostic,previous,native,maps,(raw_psf_counts, *counts[1:]))
        metrics['support_figure_sha256'] = sha(diagnostic)
    return metrics


def hash_array(a):
    from hashlib import sha256
    return sha256(np.ascontiguousarray(a)).hexdigest()


def work(job):
    spec, tasks, dest, pilot = job
    manifest = Path(spec['manifest'])
    if sha(manifest) != spec['scan_sha256']:
        raise ValueError('Frozen scan manifest changed')
    scan = read(manifest)
    needed = []
    for task in tasks:
        folder = dest/task.get('label',name(task))
        p = folder/'measurement.json'
        if p.exists():
            result = read(p)
            if (sha(folder/'tan.png') != result['plot_sha256'] or
                result['source_context_sha256'] != task['context_manifest_sha256'] or
                result['membership_sha256'] != task['membership_sha256']):
                raise ValueError('A prior result does not match the registered mode')
        else:
            needed.append((task,folder))
    if not needed:
        return len(tasks)
    data = data_for_review(scan)
    for task,folder in needed:
        context,member = (Path(task[k]) for k in ('context_manifest','membership'))
        if (sha(context) != task['context_manifest_sha256'] or
            sha(member) != task['membership_sha256']):
            raise ValueError('Frozen source context or C member archive changed')
        metrics = measure(folder,scan,data,read(context),member,pilot=pilot,context_path=context)
        write_json(folder/'measurement.json',dict(metrics,source_context_sha256=sha(context),
                   source_scan_sha256=sha(manifest),slurm_job=os.getenv('SLURM_JOB_ID')))
        print(folder.name, 'verified', flush=True)
    return len(tasks)


def find_pilot(reg):
    held = read(INPUT_KEY)['units']
    modes = [(spec,task) for pack in reg['packs'] for spec in pack for task in spec['views']]
    result = []
    for old,label in PILOT_IDS.items():
        choices = [(s,t) for s,t in modes if old in held[t['unit']]['old_ids']]
        def rank(x):
            m = read(Path(x[1]['context_manifest']))['mode']
            return int(float(m['rank'])) == ({'P001':17,'P007':100}.get(old,0)),float(m['ts'])
        spec,task = max(choices,key=rank)
        result.append((spec,dict(task,label=label)))
    for control in ('DELVE_4','DELVE_5'):
        choices = [(s,t) for s,t in modes if held[t['unit']]['control']==control]
        spec,task = max(choices,key=lambda x:float(read(Path(x[1]['context_manifest']))['mode']['ts']))
        result.append((spec,dict(task,label=control)))
    # Wide modes of more than 22 arcmin are the only ones that could show
    # the reported 33.6 arcmin old core. Include a bounded set to locate it.
    wide = ((s,t,read(Path(t['context_manifest']))['mode']) for s,t in modes)
    wide = sorted((x for x in wide if float(x[2]['fit_rh_arcmin'])>=22.39),
                  key=lambda x:float(x[2]['fit_rh_arcmin']),reverse=True)
    for i,(spec,task,mode) in enumerate(wide[:5]):
        result.append((spec,dict(task,label=f'wide_{i}')))
    return result


def hercules(dest):
    data = Path(os.environ['LS_SAT_DATA'])
    manifest = Path('../holdout-v4/results/summary/fresh_06-base/manifest.json')
    table = Path('results/v4/holdout/group_review_modes.csv')
    modes = [r for r in read_csv(table) if r['candidate_group_id']=='fresh_06-A_base-0.3-001'
             and r['fit_status']=='complete']
    m = max(modes,key=lambda r:float(r['ts']))
    member = data/'runs/v4/fresh_06-base'/f"membership-main-A-{m['rank']}.npz"
    scan = read(manifest)
    context = dict(mode=m,environment={},outputs={})
    metrics = measure(dest,scan,data_for_review(scan),context,member,pilot=True)
    write_json(dest/'measurement.json',dict(metrics,source_scan_sha256=sha(manifest),source_fit_sha256=sha(table)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('register','pilot','pack','all'))
    p.add_argument('root',type=Path)
    p.add_argument('--index',type=int,default=0)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--repeat-pilot',action='store_true')
    a = p.parse_args()
    root = a.root
    if 'final_private' not in root.parts or not os.environ.get('SLURM_JOB_ID'):
        raise ValueError('Run on NERSC compute CPUs with private products')
    if a.action=='register':
        root.mkdir(parents=True,exist_ok=True)
        path = root/'registration.json'
        if path.exists():
            raise ValueError('Preserve the first frozen source registration')
        write_json(path,source_tasks())
        return
    reg = read(root/'registration.json')
    if sha(INPUT_KEY) != reg['original_key_sha256']:
        raise ValueError('Frozen identity roster changed')
    dest = root/a.action
    if a.action=='pilot':
        if a.repeat_pilot:
            dest = root/'pilot_final'
        items = [(s,[t],dest,True) for s,t in find_pilot(reg)]
    else:
        gate = read(root/'pilot_acceptance.json')
        if not gate['visual_checked'] or gate['implementation_sha256'] != {
                str(p):sha(p) for p in IMPLEMENTATION}:
            raise ValueError('Bulk render must use the visually accepted implementation')
        dest = root/'pack'
        packs = reg['packs'] if a.action=='all' else [reg['packs'][a.index]]
        items = [(s,s['views'],dest,False) for pack in packs for s in pack]
        # Dispatch long fields first to reduce the queue tail on shared nodes.
        items.sort(key=lambda task:len(task[1]),reverse=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        processed = sum(pool.map(work,items))
    if a.action=='pilot':
        hercules(dest/'Hercules')
    print(dict(action=a.action,processed=processed),flush=True)


if __name__=='__main__':
    main()
