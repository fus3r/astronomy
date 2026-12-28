"""Draw the paper's figures from the supplied measurements."""
from pathlib import Path
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle

root = Path(__file__).resolve().parent
data, figures = root / 'data', root / 'figures'
sys.path.insert(0, str(root / 'code'))
ink, slate, light = 'black', 'black', '#DDDDDD'
blue, orange, green = '#1F6FD0', '#D4551A', '#00A07F'
TARGET = 3318035546681086336
plt.rcParams.update({
    'font.size': 9.4, 'axes.labelsize': 9.4, 'font.family': 'serif', 'font.serif': ['cmr10'], 'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False, 'text.color': ink,
    'axes.labelcolor': ink, 'axes.edgecolor': slate, 'xtick.color': slate, 'ytick.color': slate,
    'axes.linewidth': .5, 'xtick.labelsize': 8.6, 'ytick.labelsize': 8.6, 'xtick.major.size': 2.6,
    'ytick.major.size': 2.6, 'xtick.major.width': .5, 'ytick.major.width': .5, 'pdf.fonttype': 42,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'legend.fontsize': 8.8,
    'mathtext.fontset': 'cm'})


GROW = 1.12


MATH = {'−': r'$-$', '±': r'$\pm$', '°': r'$^{\circ}$', '×': r'$\times$', '″': r"$^{\prime\prime}$", '<': '$<$', '>': '$>$', '–': '-'}


def lettering(fig):
    """Labels in the type of the text. Computer Modern lacks some signs, so math mode draws them."""
    def clean(t):
        part = t.split('$')
        part[::2] = [''.join(MATH.get(c, c) for c in p) for p in part[::2]]
        return '$'.join(part)
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            f = axis.get_major_formatter()
            if hasattr(f, 'seq'):
                f.seq = [clean(t) for t in f.seq]
            named = getattr(getattr(f, 'func', None), 'args', ())
            if named:
                named[0].update({k: clean(t) for k, t in named[0].items()})
        for t in [ax.title, ax._left_title, ax._right_title, *ax.texts]:
            t.set_fontsize(t.get_fontsize() * GROW)
        for t in [ax.title, ax._left_title, ax._right_title, *ax.texts, ax.xaxis.label, ax.yaxis.label]:
            t.set_text(clean(t.get_text()))
        if ax.get_legend():
            for t in ax.get_legend().get_texts():
                t.set_text(clean(t.get_text()))
    for t in fig.texts:
        t.set_fontsize(t.get_fontsize() * GROW)
        t.set_text(clean(t.get_text()))


def save(fig, name):
    figures.mkdir(exist_ok=True)
    lettering(fig)
    fig.savefig(figures / (name + '.pdf'), dpi=300, metadata={'CreationDate': None, 'ModDate': None})
    plt.close(fig)


def day(mjd):
    return (np.datetime64('1858-11-17') + np.timedelta64(int(np.floor(mjd)), 'D')).astype(object)


def visits():
    d = pd.read_csv(data / 'binary/final5-visits.csv')
    lut = LinearSegmentedColormap.from_list('stellar', ['#07131f', '#12344f', '#2b6076', '#5b98a0', '#b4d5c6', '#fbe7a8', '#fffaf0'])
    fig = plt.figure(figsize=(6.22, 1.52))
    with np.load(data / 'figures.npz') as z:
        for k, r in d.iterrows():
            a = fig.add_axes([.002 + .2 * k, .01, .194, .795])
            a.imshow(np.arcsinh(np.maximum(z[r.visit], 0.) / .31), origin='lower', extent=(200, -200, -200, 200), vmin=0., vmax=4.8, cmap=lut)
            a.set_axis_off()
            a.text(0., 1.05, f'{day(r.mjd):%-d %b %Y}', transform=a.transAxes, size=7.8)
            a.text(.955, .9, f'{np.hypot(r.e, r.n):.0f} mas', color='white', ha='right', transform=a.transAxes, size=7.6)
            if k == 0:
                a.plot([172, 72], [-165, -165], c='white', lw=1.4)
                a.text(172, -152, '100 mas', color='white', size=6.8, ha='left')
            if k == 4:
                a.text(.05, .07, 'Reserved', color='#fbe7a8', transform=a.transAxes, size=7.4)
    save(fig, 'visits')


def orbits():
    from twinorbit import calculate
    d = pd.read_csv(data / 'binary/final5-visits.csv')
    t = d[d.visit != 'if8h04'].sort_values('mjd')
    mjd = np.linspace(60981.5, 61040.5, 1200)
    q = pd.DataFrame({c: np.interp(mjd, t.mjd, t[c]) for c in ('ra', 'dec', 'kmmas')})
    q['tdb'] = mjd + np.interp(mjd, t.mjd, t.tdb - t.mjd)
    best = pd.read_csv(data / 'recon/final6-best.csv').sort_values('loss').drop_duplicates('model').set_index('model')
    v = calculate(best.loc[['T5', 'T3']], q)
    fig = plt.figure(figsize=(6.22, 2.3))
    a = fig.add_axes([.075, .185, .50, .665])
    for k, (c, ls, name) in enumerate([(blue, '-', '12.79 days'), (orange, (0, (4, 1.6)), '6.40 days')]):
        a.plot(mjd, np.linalg.norm(v[k], axis=1), color=c, lw=1.6, ls=ls, label=name)
    a.errorbar(t.mjd, np.hypot(t.e, t.n), yerr=t.sigma, fmt='o', ms=5.6, mec='white', mew=.9, c=ink, ecolor=ink, lw=1., capsize=1.6, zorder=5)
    ticks = [60983, 60997, 61011, 61025, 61037]
    a.set_xticks(ticks, [f'{day(x):%-d %b}' for x in ticks])
    a.set(xlim=(mjd[0], mjd[-1]), ylim=(0, 135), yticks=[0, 40, 80, 120], ylabel='Separation (mas)')
    a.grid(axis='y', color=light, lw=.6); a.set_axisbelow(True)
    a.legend(loc='upper left', bbox_to_anchor=(-.02, 1.23), ncols=2, handlelength=2.4, columnspacing=1.6)
    p = pd.read_csv(data / 'recon/blind.csv')
    b = fig.add_axes([.665, .185, .33, .665]); b.set_aspect('equal')
    for code, c in [('T5', blue), ('T3', orange)]:
        for vis, ls in [('ifm606', (0, (2, 1.2))), ('ifm612', '-')]:
            r = p[(p.visit == vis) & (p.model == code)].iloc[0]
            b.annotate('', (r.east, r.north), (0, 0), arrowprops=dict(arrowstyle='-|>,head_width=.28,head_length=.5', color=c, lw=1.6 if ls == '-' else 1.1, ls=ls, shrinkA=0, shrinkB=0))
    b.plot(0, 0, 'o', ms=5, c=ink, mec='white', mew=.8, zorder=6)
    b.text(8, -9, 'brighter body', size=7.2, ha='right', va='top', color=slate)
    b.text(88, 47, '26 Sep, 12.79 days', size=7.2, ha='left', va='bottom'); b.text(-118, -47, '26 Sep, 6.40 days', size=7.2, ha='right', va='top')
    b.text(-118, 8, '18 Sep, either orbit', size=7.2, ha='right', va='bottom')
    b.plot([-62, -48], [7, -20], color=slate, lw=.5)
    b.set(xlim=(125, -125), ylim=(-83, 83), xlabel='East (mas)', ylabel='North (mas)', xticks=[100, 0, -100], yticks=[-50, 0, 50])
    b.yaxis.labelpad = -2
    b.grid(color=light, lw=.6); b.set_axisbelow(True)
    b.text(0., 1.09, 'Forecast for September 2026', transform=b.transAxes, size=7.8)
    save(fig, 'orbits')


def occultation():
    fig = plt.figure(figsize=(6.22, 1.9))
    o = np.array([[0, 0], [36.2, 11.05], [1.81, 15.79], [38.01, 26.84]])
    for k, (title, star) in enumerate([('Published reading', 1), ('Exchanged reading', 2)]):
        a = fig.add_axes([.004 + .29 * k, .05, .275, .77]); a.set_aspect('equal')
        for i, j in [(0, 1), (2, 3), (0, 2), (1, 3)]:
            a.plot(*o[[i, j]].T, color=orange if j - i == star else blue, lw=2. if i == 0 else 1., ls='-' if i == 0 else (0, (3, 2)), zorder=0)
        for j, (x, y) in enumerate(o):
            seen = j < 3
            a.add_patch(Circle((x, y), 4., fc='#EEF3F6' if seen else 'white', ec=ink if seen else slate, lw=.9, ls='-' if seen else (0, (2, 1.4))))
        a.set(xlim=(43, -15), ylim=(-9, 32)); a.set_axis_off()
        a.text(0., 1.05, title, transform=a.transAxes, size=8.2)
        a.text(23, 1.8, 'stars, 38 mas' if k == 0 else 'bodies', size=7.2, ha='center', va='top')
        a.text(-3.2, 8.4, 'bodies' if k == 0 else 'stars,\n16 mas', size=7.2, ha='left', va='center', linespacing=1.05)
    a = fig.add_axes([.735, .205, .255, .615])
    order = ['T5', 'P3', 'T3', 'M5', 'T6', 'M6']
    for k in ['rms', 'circle', 'ellipse', 'flat', 'wide', 'track']:
        e = pd.read_csv(data / f'recon/evidence-{k}.csv'); e = e[e['mode'] == 'either'].set_index('model').logz
        y = np.maximum(np.exp(e[order] - e['T5']), 1.2e-3)
        style = dict(ms=4.4, mfc='white', mec=slate, mew=.9, zorder=2) if k == 'rms' else dict(ms=5., mec='white', mew=.6, color=ink, zorder=3)
        a.plot(y, np.arange(6), 'o', ls='none', **style)
    a.set_yticks(range(6), ['T5, exchanged', 'P3', 'T3, exchanged', 'M5, published', 'T6, exchanged', 'M6, published'])
    a.set_xscale('log'); a.set(xlim=(8e-4, 2.), ylim=(5.5, -.5), xlabel='Support relative to T5'); a.minorticks_off()
    a.grid(axis='x', color=light, lw=.6); a.set_axisbelow(True)
    a.text(0., 1.065, 'Light curves of 2018', transform=a.transAxes, size=8.2)
    save(fig, 'occultation')


def gaia():
    d = pd.read_csv(data / 'epoch/target13-transits.csv'); t = d[d.source_id == TARGET]
    f = pd.read_csv(data / 'epoch/target13-fit.csv').set_index('source_id'); r = f.loc[TARGET]; c = f.drop(TARGET)
    fig = plt.figure(figsize=(6.22, 2.43))
    a = fig.add_axes([.088, .165, .47, .60])
    x = (t.angle.to_numpy() + 90) % 180 - 90; g = np.linspace(-90, 90, 361)
    y = t.res.to_numpy(); w = t.w.to_numpy()
    case = [('Short pair, 17 mas at 7°', 17., 7., .5, green), ('Published pair, 38 mas at 73°', 38., 73., .54, orange), ('Third reading, 35 mas at 100°', 34.8, 100., .55, blue)]
    for name, sep, pa, p, col in case:
        q = 4 * p * (1 - p) * sep**2 / 8
        m = lambda u: q * (1 + np.cos(2 * np.deg2rad(u - pa)))
        off = np.sum(w * (y - m(x))) / w.sum()
        a.plot(g, off + m(g), color=col, lw=1.7, label=name)
    a.errorbar(x, y, yerr=t.err, fmt='o', ms=3.6, c=ink, mec='white', mew=.5, ecolor='#B9C5CC', lw=.6, zorder=1)
    a.set(xlim=(-90, 90), ylim=(-190, 270), xticks=[-90, -45, 0, 45, 90], xlabel='Scan direction east of north (degrees)', ylabel='Excess width (mas$^2$)')
    a.grid(axis='y', color=light, lw=.6); a.set_axisbelow(True)
    a.legend(loc='lower left', bbox_to_anchor=(-.03, .985), handlelength=1.6, labelspacing=.25, borderpad=0); a.yaxis.labelpad = 0
    b = fig.add_axes([.655, .165, .335, .72])
    ok = (np.hypot(c.c, c.s) < 260)
    b.plot(c.c[ok], c.s[ok], 'o', ms=2.6, color='#B0B0B0', mec='none', label=f'{len(c)} comparison stars')
    for name, sep, pa, p, col in case:
        q = 4 * p * (1 - p) * sep**2 / 8
        b.plot(q * np.cos(np.deg2rad(2 * pa)), q * np.sin(np.deg2rad(2 * pa)), 'D', ms=6, color=col, mec='white', mew=.9, zorder=4)
    b.errorbar(r.c, r.s, xerr=r.ec, yerr=r.es, fmt='o', ms=5.6, c=ink, mec='white', mew=.9, lw=1., zorder=5)
    b.annotate('occulted star', (r.c, r.s), (62, 74), size=7.6, ha='center', arrowprops=dict(arrowstyle='-', color=slate, lw=.6, shrinkB=4))
    b.text(-188, 121, 'published pair', size=7.4, ha='left'); b.text(-143, -80, 'third\nreading', size=7.4, ha='center', va='top', linespacing=1.05)
    b.text(8, -58, 'comparison stars', size=7.4, ha='center', color=slate)
    b.set(xlim=(-205, 130), ylim=(-165, 165), xlabel='Cosine term (mas$^2$)', ylabel='Sine term (mas$^2$)', xticks=[-200, -100, 0, 100], yticks=[-100, 0, 100])
    b.yaxis.labelpad = -3; b.axhline(0, color=light, lw=.6, zorder=0); b.axvline(0, color=light, lw=.6, zorder=0)
    print('comparison stars outside the right panel', int((~ok).sum() + (ok & ((abs(c.s) > 165) | (c.c > 130) | (c.c < -205))).sum()))
    save(fig, 'gaia')


if __name__ == '__main__':
    for f in (visits, orbits, occultation, gaia): f()
