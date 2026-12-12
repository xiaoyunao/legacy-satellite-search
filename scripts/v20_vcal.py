"""Check SDSS-to-Johnson V on public Gaia XP standards in named sky cells."""
from pathlib import Path
import hashlib,io,csv,sys,json
import numpy as np
from urllib.request import urlopen
from urllib.parse import urlencode
from astropy_healpix import HEALPix
import astropy.units as u
from scripts.v20_selection import read,save

def main(dest,cache):
    cache.mkdir(exist_ok=True);hp=HEALPix(nside=32,order='nested')
    results=[];rows=[]
    for r in read(Path('references/census_comparison/lvdb_20261212.csv')):
        if r['name'] not in ('Draco III','NGC 2419','Palomar 5','Sculptor','Hercules','Segue 1'):continue
        cell=int(hp.lonlat_to_healpix(float(r['ra_deg'])*u.deg,float(r['dec_deg'])*u.deg));base=2**(59-10)
        q=f"SELECT TOP 500 source_id,c_star,g_sdss_mag,r_sdss_mag,v_jkc_mag,v_jkc_flag,g_sdss_flag,r_sdss_flag FROM gaiadr3.synthetic_photometry_gspc WHERE source_id BETWEEN {cell*base} AND {(cell+1)*base-1} AND g_sdss_mag BETWEEN 13 AND 17 AND r_sdss_mag BETWEEN 12 AND 17 AND v_jkc_mag BETWEEN 12 AND 17 AND abs(c_star)<0.03 ORDER BY source_id"
        f=cache/f'xp-{cell}.csv'
        if not f.exists():
            url='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
            with urlopen(url,timeout=90) as resp:body=resp.read().decode()
            if not body.startswith('source_id,'):raise ValueError(body[:120])
            f.write_text(body)
        source=read(f);results.append(dict(field=r['name'],n=len(source),query=q,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
        for s in source:
            g,red,v=map(float,(s['g_sdss_mag'],s['r_sdss_mag'],s['v_jkc_mag']));rows.append((g-red,g-.5784*(g-red)-.0038-v))
    arr=np.array(rows);by=[]
    for lo,hi in [(-.5,0),(0,.3),(.3,.6),(.6,1),(1,1.4),(1.4,2.0)]:
        sub=arr[(arr[:,0]>=lo)&(arr[:,0]<hi),1]
        if len(sub):by.append(dict(gr_lo=lo,gr_hi=hi,n=len(sub),residual_16=float(np.percentile(sub,16)),residual_median=float(np.median(sub)),residual_84=float(np.percentile(sub,84))))
    save(dest/'johnson_v_check.csv',by);(dest/'johnson_v_provenance.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main(*map(Path,sys.argv[1:]))

