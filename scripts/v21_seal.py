"""Verify and archive the approved fixed-position evidence and the author handoff."""
from collections import Counter
from pathlib import Path
import hashlib,json,shutil,sys,zipfile
from scripts.v20_inputs import read,write_json
from scripts.v20_selection import read as table
from scripts.v21_catalog import previous
from ls_satsearch.run import sha

def seal(out):
    dest=out/'delivery';summary=read(dest/'summary.json')
    rows=table(dest/'DR11_candidates.csv');names=[v['name'] for v in rows]
    qa=read(dest/'atlas_qa.json')
    assert names==qa['ordered_names'] and sha(dest/'DR11_candidates.pdf')==qa['sha256']
    assert len(rows)==len(set(names))==summary['candidate_positions'] and all(v['assessment']=='1' and v['discovery_score'] and v['measured_reason'] for v in rows)
    assert len(table(dest/'known_recovery.csv'))==88
    assert len(table(dest/'supporting/versioned_known_roster.csv'))==313
    num=summary['recommendations'];good=summary['light_status'].get('conditionally_supported',0)
    ranges=summary['measured_ranges'];lo,hi=ranges.get('MV',[None,None])
    affected=[v['name']+' ('+v['changed_native_checks']+')' for v in rows if v['changed_native_checks']]
    unresolved=[v['name'] for v in rows if v['recommendation']=='additional_data_needed']
    bounds=[v['name'] for v in rows if v['radius_bound_type']]
    controls=read(dest/'supporting/weak_controls_and_locus.json');weak=next(r for r in controls if r['name']=='DELVE 5')
    comparison=read(dest/'supporting/host_control_test.json')
    weak_comparison=[r for r in comparison if r.get('positive_control')]
    archive=Path('/global/cfs/cdirs/desicollab/users/yunao/legacy-satellite-search/private')/out.name
    text=f"""# DR11 fixed-position candidate science package

**{len(rows)} distinct reviewed, previously unpublished concentrations.** Revised native centers and shared DR11 member identities give zero further duplicate links among 139 groups. Three published recoveries (Draco III, UNIONS 2 and Muñoz 1) are accounted for separately. The historical visual assessment is retained for every row. The 136 PDF bookmarks and CSV rows have identical RA order.

The photometric evidence supports including **{num.get('supported',0)}** objects as discovery-paper candidates. **{len(unresolved)}** require additional data. **{num.get('explained_by_environment_or_artifact',0)}** have their residual adequately explained by the tested environment or image defect. These are object-level photometric recommendations. Dynamical status, purity and Galactic abundance remain undetermined.

## Reading the master table

Start with name, RA, Dec, recommendation, measured_reason, size_status and light_status. Columns ending in _lo and _hi normally give the 16th and 84th posterior percentiles, conditional on the model. Joint estimates marginalize over saved distance modes. refined_* columns are independent, circular Plummer sensitivity fits at the adopted photometric distance with a locally measured field. Entries in radius_bound_pc give the indicated conditional 5th or 95th percentile where grid support terminates. Use the status and the numerical intervals together. Distance modes with at least 1% mass are stored in supporting/distance_modes.csv. Material modes at 10% or above appear on the physical plots.

The original discovery score is the one-sided conditional binomial count-tail statistic for frozen on/off areas. native_marginal_log_evidence compares the native SSP-plus-Plummer model to smooth, structured and field-CMD alternatives. The failed cutoff 1196.74 admitted neither weak positive and none of 39 recovered injection fields. local_profile_TS compares the best positive-richness fit and the field-only model on the same sample, field CMD and mask. Distance is fixed for this sensitivity test. Center, radius and richness are profiled. Its null distribution has not been calibrated.

A supported recommendation requires positive native evidence, distributed effective membership, usable area, residual stellar excess over the extended population, paired image evidence or an archived verified core, and an excess above the 84th percentile of at least four **disjoint, matched local apertures**. At a host, excess in distinct CMD stars must also survive the host comparison and host-profile sensitivity test. A background-galaxy field requires paired stamps and no implicated surviving core fragment for support. The percentile describes a local contrast in previously selected peaks. It has no blind-search false-alarm interpretation. Survey CMD measurements and shared-photon or overlapping-aperture limitations are retained per object.

DR11 CMD selections use the canonical contiguous PARSEC segments. The former within-phase interpolation crossed the RGB-tip/ZAHB handoff. Correcting that interpolation changed native aperture star counts at {summary['locus_count_changes']['candidate']['on_change']} positions. Foreground-cleaned checks passed at {summary['native_passed_after']} positions, previously {summary['native_passed_before']}. Changed flags: {', '.join(affected)}. Atlas membership comes from the saved native gr hypothesis. Display thinning changes plotted markers only.

## Structure and luminosity

The conditional profile spans 0.035 arcmin to at least 4 arcmin, on 49 radii and 25 centers. Coarse and fine grids share the same support. The 3 pc injected size at 100 kpc lies inside this grid. Conditional radii and light are marked for grid edges, mode ambiguity and sensitivity to field or fit choice. The observed luminosity distribution uses exactly {good} supported objects with a dominant distance basin (mass at least 0.68), checked distance convergence, effective posterior size at least 30, low edge and unsampled basin mass, coarse/fine median radii within 0.15 dex, and overlapping refined/joint 68% radius and light intervals. Each object's full marginal light distribution contributes unit weight. Median-light range for this conditional subset: {lo} to {hi} mag. The selection of this subset depends on signal quality. An intrinsic luminosity function or dark-matter inference requires additional calibration.

For DELVE 5 the native membership beyond 2 arcmin sums to {weak['outer_sum_p']:.1f}; {weak['outer_sum_p_on_sequence']:.1f} lies on the published-distance color locus and {weak['outer_sum_p_g_fainter_22']:.1f} comes from stars fainter than g=22. The 2–6 arcmin annulus has {weak['outer_on_2to6']} selected stars versus {weak['outer_expected_2to6']:.1f} area-scaled field stars. Center and background changes leave a large fitted radius. Field stars with compatible colors can carry substantial aggregate membership. The local data alone do not establish an extended bound halo. The control and truth tables retain alternate distance, center and field solutions, posterior and maximum-likelihood values.

The earlier observational image record accompanies the local 15×15 pixel g/r image, model and inverse-variance checks. Three Sagittarius fields and three positions near SGA isophotes require explicit local testing. Candidate and host sequences use identical sources and masks. Off-core cells constrain nonnegative elliptical host and constant field components at three radial scales. Sparse matched apertures, extrapolation into a host core and limited stamp coverage are recorded. Follow-up columns specify depth, seeing, field diameter, expected members and the observation most likely to resolve each ambiguity.

## Figures and calibration

Two views on each PDF page use 1.5 degrees at Gaussian sigma 1.62 arcmin and 0.5 degrees at sigma 0.5 arcmin. Primary color information is native BASS or DECam gr. Open points or diamonds in the physical context figure mark conditional results or alternate modes. An arrow represents the stated 95% conditional bound. Probability-weighted alternative modes belong to the same object. Gray comparison objects and their plotted values are from the pinned LVDB literature roster.

The selection figure splits the two registered input-light populations at 100 kpc. Blue denotes blind spatial recovery and teal the archived automatic endpoint. Error bars resample latent populations and backgrounds on crossed axes. Each cell contains eight populations observed on three backgrounds. Each zero is 0/24; these realizations cannot estimate an upper uncertainty through an ordinary percentile bootstrap. Thirty-pc finite stamps lose 445 of 3050 magnitude-eligible stars. Realized IMF light also varies across radii. The point-source retention figure gives PSF detections per exposed injected star at realized native magnitude. The radius groups in this figure have different stellar realizations, while the separately archived paired-radius test reuses the same stars. N-selected relationships are available as supporting measurements. The truth table conditions on the 39 recovered cases and compares physical light against the original input V proxy.

The known-system denominator is 88 centers with formal joint-gr support and eligible distance; 54 have a spatial match and 44 also have a compatible distance mode. The full 313-entry roster and references are in supporting/. Frozen searched area is 26,886.647579 square degrees, with formal distance modulus 16.50–20.75. Characterization may favor an alternative distance outside that interval.

## Object-specific questions and reproducibility

Unresolved photometric positions: {', '.join(unresolved)}. Their individual evidence and observations are in the final columns of the master table. Conditional radius limits: {', '.join(bounds)}.

The private CFS archive is {archive}. The preceding sibling fixed_20261212 holds the immutable fields, native likelihood/posterior files and input manifest. The current archive includes the new native loci and segment boundaries, corrected physical and residual products, updated profiles, environment tests, rendered numerical atlas data, release files, code, inputs and integrity manifest. Each native source uses the release/brickid/objid tuple. The private reconciliation file maps the historical sources to the permanent DR11 identifiers.

Method references: Bechtol et al. (2015), section IV, https://arxiv.org/abs/1503.02584 ; Tan et al., discovery paper, sections III–IV, https://arxiv.org/abs/2510.11684 ; Drlica-Wagner et al. (2020), section VI.2, https://arxiv.org/abs/1912.03302 . The photometric interpretation uses their sequence of spatial detection, stellar-population evidence and targeted confirmation. DES and ugali numerical thresholds depend on their own samples and statistics.
"""
    (dest/'READ_ME.md').write_text(text)
    for p in (out/'package/figures').glob('DR11-*'):shutil.copy2(p,dest/'figures'/p.name)
    # Use the current figure code after the visual check on the first rendered pages.
    import matplotlib as mpl
    from scripts.v21_figures import injection
    from scripts.v20_figures import base
    with mpl.rc_context():
        base();injection(dest/'figures',Path('results/v14/fixed_catalog_20261212'))
    manifest={p.relative_to(dest).as_posix():sha(p) for p in sorted(dest.rglob('*')) if p.is_file() and p.name!='checksums.json'}
    write_json(dest/'checksums.json',manifest)
    archive.mkdir(parents=True,exist_ok=True,mode=0o700)
    inventory={}
    def copy(p,rel):
        target=archive/rel;target.parent.mkdir(parents=True,exist_ok=True)
        expected=sha(p)
        if not target.exists() or sha(target)!=expected:shutil.copy2(p,target)
        if sha(target)!=expected:raise ValueError(target)
        inventory[str(rel)]=expected
    for name in ['reconciliation.json','inputs.json','structure','physical','loci','residual','environment','host_models','delivery','injection_population.json']:
        path=out/name
        for p in ([path] if path.is_file() else path.rglob('*')):
            if p.is_file():copy(p,p.relative_to(out))
    for p in (out/'trials').glob('*/*/*'):
        if p.parent.name in ('physical','loci') and p.is_file():copy(p,p.relative_to(out))
    for p in (out/'package/atlas').glob('*-values.npz'):copy(p,p.relative_to(out))
    for p in [*Path('scripts').glob('v21*.py'),*Path('scripts').glob('v20*.py'),Path('src/ls_satsearch/search.py'),Path('src/ls_satsearch/paper_diagnostic.py'),Path('references/census_comparison/host_geometry_20261212.csv')]:copy(p,Path('source')/p)
    write_json(archive/'private_manifest.json',inventory)
    write_json(out/'seal_receipt.json',dict(archive=str(archive),files=len(inventory),private_manifest_sha256=sha(archive/'private_manifest.json'),delivery_sha256=sha(dest/'checksums.json'),atlas_sha256=qa['sha256']))
if __name__=='__main__':seal(Path(sys.argv[1]))
