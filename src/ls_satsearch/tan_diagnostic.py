"""Fixed-footprint review visualization and coverage diagnostics for saved C fits."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter
from scipy.ndimage import gaussian_filter

from .paper_diagnostic import histogram
from .search import CMD

STEP = .25  # arcmin per equal-area pixel
SIGMA = 2.  # arcmin, Tan et al. (2026)
EDGES = np.arange(-38, 38 + STEP, STEP)
MID = (EDGES[:-1] + EDGES[1:]) / 2
X, Y = np.meshgrid(MID, MID)
DISPLAY = (abs(X) < 30) & (abs(Y) < 30)
RHO = np.hypot(X, Y)
ARC = 180 * 60 / np.pi


def offsets(ra, dec, centre):
    """Lambert equal-area offsets, east and north, in arcmin."""
    a, d, d0 = np.deg2rad((np.asarray(ra) - centre[0], dec,
                           np.broadcast_to(centre[1], np.shape(ra))))
    h = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a)
    k = np.sqrt(2 / (1 + h))
    return np.column_stack((k * np.cos(d) * np.sin(a),
                            k * (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a)))) * ARC


def sky_grid(centre, x, y):
    a, d = np.deg2rad(centre)
    x, y = x / ARC, y / ARC
    z = np.sqrt(1 - (x*x + y*y) / 4)
    h = 2*z*z - 1
    dec = np.arcsin(h * np.sin(d) + y * z * np.cos(d))
    ra = a + np.arctan2(x*z, h*np.cos(d) - y*z*np.sin(d))
    return np.rad2deg(ra) % 360, np.rad2deg(dec)


def density(points, valid):
    counts = histogram(points, EDGES)
    support = gaussian_filter(valid.astype(float), SIGMA / STEP, mode='constant')
    blurred = gaussian_filter(counts, SIGMA / STEP, mode='constant')
    # Reject the near-edge band, including pixels centred on a narrow gap.
    displayed = valid & (support >= .80)
    result = np.divide(blurred, support * STEP**2, out=np.full_like(blurred, np.nan), where=displayed)
    return result, counts


def mode_arrays(field, area, sample, galaxies, locus, mode, centre):
    ra, dec = sky_grid(centre, X, Y)
    xp, yp = field.xy(ra, dec)
    inside = (abs(xp) < field.limit) & (abs(yp) < field.limit)
    scale = len(area) / (2*field.limit)
    i = np.clip(((yp + field.limit) * scale).astype(int), 0, len(area)-1)
    j = np.clip(((xp + field.limit) * scale).astype(int), 0, len(area)-1)
    geometry = inside & area[i, j]
    dx = offsets(*field.sky(*sample[:, :2].T), centre)
    gx = offsets(*field.sky(*galaxies[:, :2].T), centre)
    dm = float(mode['fit_dm'])
    stars = (np.max(abs(dx), axis=1) < EDGES[-1])
    ext = (np.max(abs(gx), axis=1) < EDGES[-1])
    selected = CMD.top_hat(sample[stars, 2:4], sample[stars, 4:6], dm, locus)
    selected_ext = CMD.top_hat(galaxies[ext, 2:4], galaxies[ext, 4:6], dm, locus)
    return geometry, dx, (dx[stars], dx[stars][selected], gx[ext], gx[ext][selected_ext])


def thin(indices, limit, seed):
    if len(indices) <= limit:
        return indices
    return np.sort(np.random.default_rng(seed).choice(indices, limit, replace=False))


def label(ax, title):
    ax.text(.035, .963, title, transform=ax.transAxes, va='top', fontsize=12,
            bbox=dict(boxstyle='square,pad=.28', facecolor='white', edgecolor='black', lw=.85))


def draw(path, dx, sample, locus, dm, density_map, members, prob):
    # Positions of the axes and bars measured relative to the published figure.
    # Axis limits match the figure's visible data region and ticks.
    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 10,
                         'axes.labelsize': 12, 'axes.linewidth': .8,
                         'xtick.labelsize': 9, 'ytick.labelsize': 9,
                         'xtick.major.size': 3, 'ytick.major.size': 3,
                         'xtick.major.pad': 3, 'ytick.major.pad': 3}):
        fig = plt.figure(figsize=(18.0, 4.15), facecolor='white')
        axes = [fig.add_axes((x, .138, .181, .785)) for x in (.055, .268, .550, .770)]
        den, cmd, pos, mem = axes
        colors = plt.get_cmap('Greys').with_extremes(bad='#dce2e6')
        values = density_map[DISPLAY & np.isfinite(density_map)]
        limits = np.quantile(values, (.02, .995)) if len(values) else (0., 1.)
        lo, hi = limits
        den.imshow(density_map, extent=np.array([EDGES[0], EDGES[-1]]*2)/60,
                   origin='lower', cmap=colors, vmin=lo, vmax=max(hi,lo+.001),
                   interpolation='nearest', aspect='auto')
        for ax, half, ticks in ((den,.5,np.arange(-.4,.401,.2)), (pos,.15,np.arange(-.15,.151,.05))):
            ax.set(xlim=(-half, half), ylim=(-half, half),
                   xlabel=r'$\Delta$ RA (deg)', ylabel=r'$\Delta$ Dec (deg)')
            ax.set_xticks(ticks)
            ax.set_yticks(ticks)
            if ax is pos:
                ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
                ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))

        color, mag = sample[:, 2] - sample[:, 3], sample[:, 2]
        visible = (color >= -.50) & (color <= 1) & (mag >= 16) & (mag <= 24.5)
        distance = 2 * np.arcsin(np.minimum(np.hypot(*dx.T) / (2*ARC),1)) * ARC / 60
        near = np.flatnonzero((distance <= .067) & visible)
        blue = thin(near, 450, 121)
        blue = blue[np.argsort(-distance[blue], kind='stable')]
        ink = plt.get_cmap('Blues')(np.linspace(.24,1,256))[::-1]
        from matplotlib.colors import ListedColormap
        dots = cmd.scatter(color[blue], mag[blue], c=distance[blue], cmap=ListedColormap(ink),
                           vmin=0, vmax=.067, s=33, linewidths=0)
        cb = fig.colorbar(dots, cax=fig.add_axes((.463,.138,.009,.785)),
                          ticks=np.arange(.01,.061,.01))
        cb.set_label('Offset from centroid (deg)', fontsize=10, labelpad=5)

        shown_sky = shown_cmd = 0
        if members is not None:
            region = (np.max(abs(dx[members]), axis=1) <= 9)
            for ax, subset, coordinates, max_low in (
                    (pos,region,dx.T/60,1600),
                    (mem,(distance[members] <= .067) & visible[members],np.array([color,mag]),450)):
                # Keep every scientifically important point. Bound only the low-weight layer.
                low = thin(np.flatnonzero(subset & (prob < .05)), max_low, 121)
                high = np.flatnonzero(subset & (prob >= .05))
                order = np.r_[low, high]
                order = order[np.argsort(prob[order], kind='stable')]
                actor = ax.scatter(*coordinates[:,members[order]], c=prob[order], cmap='viridis',
                                   vmin=0, vmax=1, s=30 if ax is mem else 23,
                                   edgecolors='#1b1720', linewidths=.42)
                if ax is pos:
                    shown_sky = len(order)
                else:
                    shown_cmd = len(order)
            cb = fig.colorbar(actor, cax=fig.add_axes((.964,.138,.009,.785)),
                              ticks=np.arange(0,1,.2))
            cb.set_label('C Membership Probability', fontsize=10, labelpad=5)
        else:
            for ax in (pos,mem):
                ax.text(.5,.5,'Saved C probabilities unavailable', ha='center',
                        transform=ax.transAxes, fontsize=9)
        track = np.column_stack((locus[:, 0] - locus[:, 1], locus[:, 0] + dm))
        breaks = np.flatnonzero(np.linalg.norm(np.diff(locus, axis=0), axis=1) > .08) + 1
        for ax in (cmd, mem):
            for segment in np.split(track, breaks):
                ax.plot(*segment.T, color='#882f32', ls='--', lw=2.3, alpha=.89)
            ax.set(xlim=(-.50,1.), ylim=(24.5,16), xlabel=r'$(g-r)_0$ (mag)', ylabel=r'$g_0$ (mag)')
            ax.xaxis.set_major_locator(FixedLocator(np.arange(-.4,1.01,.2)))
            ax.yaxis.set_major_locator(FixedLocator(np.arange(16,25)))
        for ax, title in zip(axes, ('Stellar Density','CMD','Stellar Position','CMD')):
            label(ax,title)
        fig.savefig(path, dpi=180)
        plt.close(fig)
    return dict(local_cmd_available=len(near), local_cmd_shown=len(blue),
                membership_sky_shown=shown_sky, membership_cmd_shown=shown_cmd)
