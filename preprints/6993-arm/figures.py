"""Recreate the manuscript figures from the archived measurements."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

root = Path(__file__).resolve().parent
data = root / 'data'
figures = root / 'figures'
figures.mkdir(exist_ok=True)
ink, rust, sea, slate, light = 'black','#A44421','#006862','black','#DDDDDD'
plt.rcParams.update({
    'font.size':10.,'axes.labelsize':10.,'font.family': 'serif', 'font.serif': ['cmr10'], 'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False,
    'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':slate,
    'xtick.color':slate,'ytick.color':slate,'axes.linewidth':.5,
    'xtick.labelsize':9.,'ytick.labelsize':9.,'xtick.major.size':2.8,
    'ytick.major.size':2.8,'pdf.fonttype':42,'axes.titlelocation':'left',
    'mathtext.fontset': 'cm'
})

def rows(file):
    with (data / file).open() as f:
        return list(csv.DictReader(f))

GROW = 1.1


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


def save(fig,name):
    lettering(fig)
    fig.savefig(figures / (name+'.pdf'),dpi=320,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)

def science():
    # Weight a pixel by the average of its recorded bilinear footprints.
    # This display has no role in the native-pixel test.
    with np.load(data/'individual.npz') as z, np.load(data/'measurement.npz') as image:
        coeff=z['coefficient'].astype(float)*1.e-8
        pos=np.cumsum(z['sample'].astype(np.int64))
        flux=image['flux']*1.e-6
        span=z['span']
    v=np.repeat(flux,span)
    k=np.exp(-.5*(np.arange(-16,17)/3.)**2)
    k/=k.sum()
    def splat(w):
        a=np.bincount(pos,w,minlength=801**2).reshape(801,801)
        def smooth(x):return np.convolve(x,k,mode='same')
        return np.apply_along_axis(smooth,0,np.apply_along_axis(smooth,1,a))
    im=splat(coeff*v)/np.maximum(splat(coeff),1.e-8)
    col=LinearSegmentedColormap.from_list('teal',[
         '#081925','#113441','#1B5862','#237974','#55A594','#95C9AB','#F7E5A1','#FFF6D6'])
    fig=plt.figure(figsize=(6.18,2.52))
    ax=fig.add_axes([.09,.255,.885,.592])
    brightness=lambda x:np.arcsinh((x-.175)/.035)
    ax.imshow(brightness(im),origin='lower',extent=(-10.0125,10.0125,-10.0225,10.0025),
         cmap=col,vmin=brightness(.17),vmax=brightness(.46),interpolation='bilinear',aspect='auto')
    ax.set(xlim=(-9,9),ylim=(-2.45,2.45),yticks=[-2,0,2],xticks=np.arange(-8,9,2))
    ax.set_ylabel('Across (″)',labelpad=3)
    ax.set_xlabel('Along the projected orbital velocity (arcsec)',labelpad=2)
    ax.plot([2.4,8.6,8.6,2.4,2.4],[-.36,-.36,.24,.24,-.36],color='white',lw=.72)
    fig.text(.09,.903,'Trailing light',weight='bold',ha='left')
    fig.text(.532,.903,'Nucleus',ha='center',color=slate)
    fig.text(.975,.903,'Forward light',ha='right',weight='bold',color=sea)
    save(fig,'sky')

def geometry():
    from paired import reference,N,Z
    _,a,_=reference(root/'refined',slabs=24)
    x=np.arange(0.,9.5001,.005)
    z=np.zeros((340,len(x)))
    y=np.arange(-1.70,1.70,.01)+.005
    for j in np.flatnonzero(np.any(a!=0,axis=1)):
        lo=(j-N)*.025-.01
        z[(y>=lo)&(y<lo+.025)]=np.interp(x,np.arange(-N,N+1)*.025,a[j]/Z)
    fig=plt.figure(figsize=(6.18,2.75))
    ax=fig.add_axes([.092,.218,.88,.67])
    scale=LinearSegmentedColormap.from_list('test',[rust,'#F9FAF9',sea])
    ax.imshow(z,origin='lower',extent=(-.0025,9.5025,-1.7,1.7),
              vmin=-1,vmax=1,cmap=scale,aspect='auto',interpolation='none')
    d0,b=.85,.45
    y0=-.115
    for center in (3.4,5.8):
        q=(center+d0)**2+(b+y0)**2
        arc=lambda t:np.sqrt(q-(t+b)**2)-d0
        ax.plot(arc(y),y,lw=1,color=ink)
        for t in (y0,1.13-y0,-1.12-y0):
            ax.plot(arc(t),t,'o',mec=ink,mew=.85,mfc='white',ms=4.8)
    ax.set(xlim=(1.1,9.2),ylim=(-1.70,1.70),yticks=[-1,0,1],xticks=np.arange(2,10))
    ax.set_xlabel('Forward distance (arcsec)',labelpad=2)
    ax.set_ylabel('Across (″)',labelpad=3)
    fig.text(.092,.935,'Central weight',weight='bold',color=sea)
    fig.text(.379,.935,'Comparison weights',weight='bold',color=rust)
    fig.text(.972,.935,'Equal-radius arcs',ha='right',color=ink)
    save(fig,'transfer')

def control():
    records=rows('refinement/control/masked.csv')
    fig,axes=plt.subplots(1,2,figsize=(6.18,2.65),sharey=True)
    fig.subplots_adjust(left=.117,bottom=.228,top=.75,right=.976,wspace=.10)
    for ax,v,label in zip(axes,('6993','ifm502'),('(6993) 1995 BJ4','Haumea, visit 2')):
        r=[a for a in records if a['visit']==v]
        def col(key):return np.array([float(d[key]) for d in r])
        x=col('seconds')/60.
        y=col('full')
        z=y-col('cut_peak')
        ax.axhline(0,color=slate,lw=.6)
        ax.set_axisbelow(True)
        ax.grid(axis='y',color=light,lw=.65)
        ax.vlines(x,1000*z,1000*y,color=slate,lw=.65)
        ax.scatter(x,1000*y,edgecolor=rust,facecolor='white',lw=1.,s=18,label='Full measurement')
        ax.scatter(x,1000*z,color=sea,lw=.3,s=9,label='Fixed source masked')
        ax.set_title(label,fontweight='bold',fontsize=9.4,pad=6)
        ax.set(ylim=(-50,125),xlim=(-2,43),xticks=[0,10,20,30,40],
               yticks=[-40,0,40,80,120],xlabel='Minutes from first frame')
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Matched contrast × 1,000')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',
               ncols=2,frameon=False,handletextpad=.35,columnspacing=2,fontsize=8.5)
    save(fig,'control')

def quotient(label):
    from paired import reference,Z
    with np.load(data/'measurement.npz') as m, np.load(data/'adjusted.npz') as p:
        w=p[label].astype(float)/1.e8
        flux=m['flux'].astype(float)/1.e6
    c,_,_=reference(root/'refined',slabs=24)
    n=c.sum()/Z
    a=w@flux/n
    b=w.sum(axis=1)/n
    return lambda sky:(a[0]-b[0]*sky, b[1]*sky-a[1])

def ratio():
    sky=np.linspace(0,.18,901)
    d,u=quotient('refined')(sky)
    fig=plt.figure(figsize=(6.18,2.51))
    ax=fig.add_axes([.105,.255,.864,.685])
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',color=light,lw=.65)
    ax.axvline(.10,color=slate,ls=(0,(3,3)),lw=.75)
    for change,color,label in [(0.,sea,'No additional allowances'),
                               (.008,rust,'0.008 on each measurement')]:
        v=100*np.maximum(0,(d-change)/(u+change))
        ax.plot(sky,v,color=color,lw=1.6,label=label)
        i=np.argmin(abs(sky-.1))
        ax.scatter([.10],[v[i]],color=color,s=15,zorder=3)
        ax.text(.0975,v[i]+(1.0 if not change else -2.0),format(v[i],'.1f')+'%',
                color=color,fontsize=8.5,ha='right',va='bottom' if not change else 'top')
    ax.set(xlim=(0,.171),ylim=(-1,44),yticks=[0,10,20,30,40],xticks=np.arange(0,.171,.025))
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x,pos:f'{x:.3f}'))
    ax.set_xlabel('Assumed foreground (electrons per second per pixel)')
    ax.set_ylabel('Lower bound (%)')
    ax.legend(loc='upper left',frameon=False,fontsize=8.5,borderaxespad=.12)
    save(fig,'ratio')

def foreground():
    from foreground import POINTS,LAG
    from foreground import run
    m=run()
    poly=np.array([np.array(row[:6])/row[-1] for row in LAG])
    u=m@poly.T
    assert u.min()>.018
    colors=['#006862','#B14B27','#436893','#AF771B','#6D477E','#607D39']
    fig,axes=plt.subplots(1,2,figsize=(6.18,2.77),gridspec_kw={'width_ratios':[1.,1.62]})
    fig.subplots_adjust(left=.085,bottom=.228,top=.827,right=.974,wspace=.31)
    ax=axes[0]
    ax.add_patch(plt.Circle((0,0),8,fc='#F5F8F9',ec=slate,lw=.6))
    ax.add_patch(plt.Rectangle((2.4,-.36),6.2,.6,facecolor=sea,lw=.4,alpha=.27))
    ax.plot(0,0,'+',color=ink,ms=6,mew=.9)
    for k,((x,y),c) in enumerate(zip(POINTS,colors)):
        ax.scatter(x,y,s=19,color=c,lw=0)
        ox,oy=[(-8,3),(-8,1),(-8,-5),(3,3),(-8,-2),(3,6)][k]
        ax.annotate(str(k+1),(x,y),xytext=(ox,oy),textcoords='offset points',
                    fontsize=8,color=c,weight='bold')
    ax.set(xlim=(-9,9),ylim=(-9,9),xticks=[-8,-4,0,4,8],yticks=[-8,-4,0,4,8],aspect='equal')
    ax.set_xlabel('Forward (″)',labelpad=1.5)
    ax.set_ylabel('Across (″)',labelpad=1)
    ax.set_title('Six evaluation points',weight='bold',fontsize=9.2,pad=7)
    ax=axes[1]
    bottom=np.zeros(36)
    x=np.arange(1,37)
    for k,c in enumerate(colors):
        z=u[:,k]*100
        ax.bar(x,z,width=.95,bottom=bottom,color=c,lw=0)
        ax.text(37.1,bottom[-1]+.5*z[-1],str(k+1),va='center',color=c,fontsize=7.6,weight='bold')
        bottom+=z
    ax.axvline(18.5,color='white',lw=2.2)
    ax.set(xlim=(0,39.6),ylim=(0,100),xticks=[1,6,12,18,24,30,36],
           yticks=[0,20,40,60,80,100])
    ax.set_xlabel('Exposure in time order',labelpad=1.5)
    ax.set_ylabel('Share (%)',labelpad=1.5)
    ax.set_title('All six coefficients stay positive',weight='bold',fontsize=9.2,pad=7)
    for ax in axes:ax.spines[['top','right']].set_visible(False)
    save(fig,'foreground')

def compare():
    fig=plt.figure(figsize=(6.18,2.43))
    ax=fig.add_axes([.267,.25,.69,.68])
    a=rows('refinement/primary.csv')
    b=rows('refinement/expanded.csv')
    primary=next(t for t in a if t['upper']=='False' and t['method']=='fit1e-06' and t['steps']=='350')
    extra=[t for t in b if t['steps']=='125']
    base=next(t for t in rows('first.csv') if t['which']=='d1' and t['passes']=='230')
    ax.set(xlim=(-.5,10),ylim=(-.6,3.8),yticks=[0,1,2,3],xticks=np.arange(0,11,2))
    ax.set_yticklabels(['45 profiles','31 profiles','2 profiles','Earlier, 2 profiles'])
    ax.tick_params(axis='y',length=0,pad=5)
    ax.grid(axis='x',lw=.55,color=light)
    ax.set_axisbelow(True)
    for i,d in enumerate([base,primary]+extra):
        r=float(d['prop'])
        z=[float(d[k])/r for k in ['raw','nominal']]
        ax.plot(z,[3-i,3-i],lw=1.2,color='#9EB4BC')
        for x,c in zip(z,[rust,sea]):
            ax.plot(x,3-i,'o',color=c,ms=4.8)
            ax.text(x+(.19 if c==sea else -.19),3-i,f'{x:.2f}',fontsize=8,color=c,
                    va='center',ha='left' if c==sea else 'right')
    ax.spines[['top','right','left']].set_visible(False)
    ax.set_xlabel('Excess divided by propagated pixel noise')
    fig.text(.269,.927,'All sky counts kept',color=rust,weight='bold')
    fig.text(.948,.927,'After subtracting 0.10',ha='right',color=sea,weight='bold')
    save(fig,'compare')

def sidereal():
    d=rows('sidereal/estimate.csv')
    a=next(t for t in d if t['label']=='flc-main-base' and t['subset']=='all')
    f=rows('sidereal/flc-main-base-pairs.csv')
    fig,axes=plt.subplots(1,2,figsize=(6.18,2.68),gridspec_kw={'width_ratios':[1.45,1.]})
    fig.subplots_adjust(left=.113,bottom=.257,top=.785,right=.965,wspace=.34)
    ax=axes[0]
    for j,col,title in [(0,sea,'First'),(1,rust,'Second'),(2,slate,'Both')]:
        u=[p for p in f if int(p['half'])==j]
        x=np.array([int(p['i'])+1 for p in u])
        y=np.array([float(p['diff'])*1000 for p in u])
        ax.scatter(x,y,s=12,edgecolor=col,facecolor='white' if j==2 else col,lw=.9,label=title,zorder=3)
    ax.axhline(float(a['value'])*1000,color=ink,lw=.95,ls=(0,(4,2)))
    ax.set(xlim=(-.5,31),xticks=[1,6,12,18,24,30],ylabel='Near minus far × 1,000',
           xlabel='Earlier exposure')
    ax.set_title('32 matched pairs',weight='bold',fontsize=9.2,pad=7)
    q=axes[1]
    t=[r for r in rows('sidereal/shifts.csv') if r['subset']=='all']
    pos=np.array([float(r['shift']) for r in t])
    values=np.array([float(r['value'])*1e3 for r in t])
    err=np.array([float(r['jack'])*1e3 for r in t])
    q.errorbar(pos,values,yerr=err,fmt='o-',color=sea,ecolor=slate,lw=.75,elinewidth=.7,ms=3,capsize=1.7)
    q.scatter([0],[float(a['value'])*1e3],color=rust,zorder=4,s=20)
    q.set_xlabel('Cross-track shift (″)')
    q.set(xlim=(-1.43,1.43),xticks=[-1,0,1],ylim=(-32,36),yticks=[-20,0,20])
    q.set_title('Moving the bands',weight='bold',fontsize=9.2,pad=7)
    for q in axes:
        q.axhline(0,color=slate,lw=.55)
        q.spines[['top','right']].set_visible(False)
        q.set_axisbelow(True)
        q.grid(axis='y',color=light,lw=.6)
    save(fig,'sidereal')

if __name__=='__main__':
    science()
    geometry()
    control()
    ratio()
    foreground()
    compare()
    sidereal()
