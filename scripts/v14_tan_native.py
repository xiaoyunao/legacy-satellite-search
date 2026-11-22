"""Measure native DR11 exposure/mask support and validate its impact on review maps."""

import numpy as np
import fitsio
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
from scipy.special import ndtri
from scipy.stats import binom

from ls_satsearch.tan_diagnostic import DISPLAY, STEP, SIGMA, RHO, X, Y, sky_grid

# DR11 bits 1/11 mark bright/medium stars; 2/3 saturation; 12 galaxy.
# Use bits independently of the production reject mask.
BRIGHT = (1 << 1) | (1 << 2) | (1 << 3) | (1 << 11)
WCS_KEYS = ('CTYPE','CUNIT','CRPIX','CRVAL','CDELT','CD1_','CD2_','PC1_','PC2_','PV')


def coadd_values(path, ra, dec):
    with fitsio.FITS(path) as f:
        h = f[1]
        wcs = WCS({k:v for k,v in dict(h.read_header()).items() if k.startswith(WCS_KEYS)}, naxis=2)
        x, y = wcs.world_to_pixel_values(ra, dec)
        x, y = np.rint(x).astype(int), np.rint(y).astype(int)
        height,width = h.get_dims()
        good = (x >= 0) & (x < width) & (y >= 0) & (y < height)
        values = np.zeros(len(ra), dtype=np.int64)
        if good.any():
            i,j = x[good],y[good]
            patch = h[int(j.min()):int(j.max())+1,int(i.min()):int(i.max())+1]
            values[good] = patch[j-j.min(),i-i.min()]
    return good, values


def native_grid(root, region, bricks, field, centre):
    ra, dec = sky_grid(centre, X, Y)
    x0,y0 = field.xy(*centre)
    bx,by = field.xy(bricks['RA'],bricks['DEC'])
    close = (abs(bx-x0) < 90) & (abs(by-y0) < 90)
    seen = np.zeros(X.shape,dtype=bool)
    gr = np.zeros(X.shape,dtype=np.uint8)
    flags = np.zeros(X.shape,dtype=np.int64)
    depth = np.full(X.shape,np.nan)
    paths = []
    for brick in bricks[close]:
        start,stop = float(brick['RA1']),float(brick['RA2'])
        pixels = (((ra-start)%360 < (stop-start)%360) &
                  (dec >= brick['DEC1']) & (dec < brick['DEC2']))
        if not pixels.any():
            continue
        name = brick['BRICKNAME'].strip()
        prefix = root/region/'coadd'/name[:3]/name/f'legacysurvey-{name}'
        files = [prefix.with_name(prefix.name+'-'+k+'.fits.fz') for k in ('maskbits','nexp-g','nexp-r')]
        exists = [p.is_file() for p in files]
        data = [coadd_values(p,ra[pixels],dec[pixels]) if ok else
                (np.zeros(int(pixels.sum()),dtype=bool),np.zeros(int(pixels.sum()),dtype=int))
                for p,ok in zip(files,exists)]
        (_,bits),(gi,g),(ri,r) = data
        seen[pixels] = data[0][0]
        flags[pixels] = bits
        gr[pixels] = (gi & (g>0)).astype(np.uint8) + 2*(ri & (r>0))
        depth[pixels] = float(brick['PSFDEPTH_G'])
        paths.append(dict(brick=name, available=exists))
    return seen,gr,flags,depth,paths


def stats(points, valid, radius):
    # Fixed background at 2r to 5r with a compact floor. Large fits
    # use the admitted inner 36 arcmin and retain support fractions.
    rho = np.hypot(*points.T)
    on,off = RHO <= radius, (RHO > 2*radius) & (RHO <= min(5*radius,36))
    a,b = (int((valid & mask).sum()) * STEP**2 for mask in (on,off))
    n,m = (int(use.sum()) for use in (rho <= radius, (rho > 2*radius) & (rho <= min(5*radius,36))))
    z = float(ndtri(1-np.clip(binom.sf(n-1,n+m,a/(a+b)),1.e-12,.5))) if a and b else None
    return dict(on=n,off=m,area_on=a,area_off=b,z=z,
                relative_density=(n*b/(a*m) if a and m else None))


def edge_stats(valid, native, gr, flags, radius):
    support = gaussian_filter(valid.astype(float),SIGMA/STEP,mode='constant')
    gy,gx = np.gradient(support,STEP)
    gradient = np.hypot(gx,gy)
    core = RHO <= radius
    peak = RHO <= 2
    return dict(display_good_fraction=float(valid[DISPLAY].mean()),
                native_gr_display_fraction=float((gr[DISPLAY] == 3).mean()),
                native_mask_available_display_fraction=float(native[DISPLAY].mean()),
                core_good_fraction=float(valid[core].mean()),
                native_gr_core_fraction=float((gr[core] == 3).mean()),
                core_missing_g_fraction=float(((gr[core]&1)==0).mean()),
                core_missing_r_fraction=float(((gr[core]&2)==0).mean()),
                core_bright_fraction=float(((flags[core]&BRIGHT)!=0).mean()),
                core_centre_support=float(support[peak].mean()),
                core_max_area_gradient_per_arcmin=float(gradient[core].max()),
                core_interior_fraction=float((valid[core] & (support[core]>=.8)).mean()))


def boundary_comparison(valid, native_clean, maps, raw_counts):
    """Document a WCS or selection edge and test coincident density changes."""
    from ls_satsearch.tan_diagnostic import EDGES
    support = gaussian_filter(valid.astype(float),SIGMA/STEP,mode='constant')
    gy,gx = np.gradient(support,STEP)
    edge = DISPLAY & (support >= .2) & (support <= .8)
    magnitude = np.hypot(gx,gy)
    if not edge.any():
        return {'boundary_present': False}
    row,col = np.unravel_index(np.argmax(np.where(edge,magnitude,-1)), edge.shape)
    direction = np.array((gx[row,col],gy[row,col]))
    direction /= max(np.linalg.norm(direction),1e-8)
    projection = (X-X[row,col])*direction[0] + (Y-Y[row,col])*direction[1]
    along = abs((Y-Y[row,col])*direction[0] - (X-X[row,col])*direction[1]) <= 8
    side_bins = [(projection >= a) & (projection < b) & along for a,b in ((-8,-2),(2,8))]
    summaries = []
    for side in side_bins:
        summaries.append(dict(production_area_fraction=float(valid[side].mean()),
            native_area_fraction=float(native_clean[side].mean()),
            counts={label:int(count[side].sum()) for label,count in raw_counts.items()},
            median_normalized_density={label:(float(np.nanmedian(arr[side]))
                if np.isfinite(arr[side]).any() else None) for label,arr in maps.items()}))
    return dict(boundary_present=True, strongest_offset_arcmin=[float(X[row,col]),float(Y[row,col])],
                max_area_gradient_per_arcmin=float(magnitude[row,col]), sides_low_high=summaries)
