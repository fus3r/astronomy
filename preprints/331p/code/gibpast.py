"""Direct range extraction of released CALWF3 frames of 331P, 2015–18."""
from gibimage import *
import io,hashlib
URL="https://mast.stsci.edu/api/v0.1/Download/file"
store=root/'parts'
store.mkdir(exist_ok=True)
def readpart(tag,lo,hi):
    dest=store/f"{tag}-{lo}-{hi}.bin"
    if not dest.exists():
        import os
        if os.environ.get("REQUIRE_CACHED_331P") == "1":
            raise FileNotFoundError(dest)
        uri='mast:HST/product/'+tag+'_flc.fits'
        with requests.get(URL,params={'uri':uri},headers={'Range':f'bytes={lo}-{hi-1}'},stream=True,timeout=140) as r:
            if r.status_code in (403,429):raise SystemExit(r.status_code)
            r.raise_for_status()
            assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {lo}-{hi-1}/')
            (store/(tag+'.size')).write_text(r.headers['Content-Range'].split('/')[-1]+'\n')
            buf=r.content
            assert len(buf)==hi-lo
            dest.write_bytes(buf)
        time.sleep(.7)
    z=dest.read_bytes()
    assert len(z)==hi-lo
    return z
def decode(tag):
    h=io.BytesIO(readpart(tag,0,2880*26))
    p=fits.Header.fromfile(h)
    assert p['ROOTNAME']==tag and p['FILTER']=='F350LP'
    off=h.tell()
    sci=fits.Header.fromfile(h)
    return p,sci,off,h.tell()

def end(p):
    size=p['NAXIS1']*p['NAXIS2']*(abs(p['BITPIX'])//8)
    return 2880*((size+2879)//2880)

def inventory():
    a=pd.read_csv(root/'earlier.csv').sort_values('t_min').reset_index(drop=True)
    assert a.dataRights.eq('PUBLIC').all() and (a.t_max<58400.).all()
    assert a.filters.eq('F350LP').all() and a.target_name.eq('P2012F5').all()
    a['jd']=2400000.5+(a.t_min+a.t_max)/2.
    a['orbit']=(a.jd.diff()>.037).cumsum()
    a['name']=Time(a.jd.to_numpy(),format='jd',scale='utc').isot
    return a
def heads(q):
    rows=[]
    for t in q.itertuples(index=False):
        try:
            p,h,i,j=decode(t.obs_id)
            a=dict(obs_id=t.obs_id,visit=t.visit,aperture=p['APERTURE'],status=p.get('QUALITY',''),chip=h['CCDCHIP'],
                   ra=p['RA_TARG'],dec=p['DEC_TARG'],xc=h['CRPIX1'],yc=h['CRPIX2'],width=h['NAXIS1'],rows=h['NAXIS2'],
                   cd11=h['CD1_1'],cd12=h['CD1_2'],cd21=h['CD2_1'],cd22=h['CD2_2'],sci=j,size=int((store/(t.obs_id+'.size')).read_text()))
            rows.append(a)
            print(t.obs_id,t.orbit,p['APERTURE'],p.get('QUALITY',''),h['CCDCHIP'],a['width'],a['rows'],a['size'],j,round(a['xc']),round(a['yc']),flush=True)
        except (requests.RequestException,AssertionError,ValueError) as e:
            print("miss",t.obs_id,str(e)[:120],flush=True)
    return pd.DataFrame(rows)

stamps=root/'stamps';stamps.mkdir(exist_ok=True)
def rawhd(tag):
    p,h,j,k=decode(tag)
    assert h['CCDCHIP']==2 and h['NAXIS1']==4096 and h['NAXIS2']==2051
    if 'GSFAIL' in p.get('QUALITY',''):return p,None,None
    if p['APERTURE'].startswith('UVIS1'):
        f=k+2*end(h)+2880*((4096*2051*2+2879)//2880)
        hd=readpart(tag,f,f+2880*19)
        j=next(i for i in range(0,len(hd),2880) if hd[i:i+8]==b'XTENSION')
        b=io.BytesIO(hd[j:])
        h=fits.Header.fromfile(b)
        assert h['CCDCHIP']==1 and h['EXTNAME']=='SCI' and h['EXTVER']==2
        k=f+j+b.tell()
    total=int((store/(tag+'.size')).read_text())
    extra=readpart(tag,total-126*2880,total)
    start=next(j for j in range(0,len(extra),2880) if extra[j:j+8]==b'XTENSION')
    with fits.open(io.BytesIO(fits.PrimaryHDU().header.tostring().encode('ascii')+extra[start:])) as ex:
        # Only the distortion arrays are required. Discard trailer tables.
        assert any(t.name=='D2IMARR' for t in ex)
        assert any(t.name=='WCSDVARR' for t in ex)
        w=WCS(h,ex)
        x,y=w.all_world2pix([[p['RA_TARG'],p['DEC_TARG']]],0)[0]
    assert 20.<x<4076. and 20.<y<2031.,(tag,x,y)
    pos=k;ranges={'SCI':(h,k)}
    for name in ['ERR','DQ']:
        pos+=end(h)
        buf=io.BytesIO(readpart(tag,pos,pos+2880*5))
        h=fits.Header.fromfile(buf)
        assert h['EXTNAME']==name and h['EXTVER']==ranges['SCI'][0]['EXTVER']
        assert h.get("BZERO",0)==0 and h.get("BSCALE",1)==1
        pos+=buf.tell()
        ranges[name]=(h,pos)
    return p,(w,x,y),ranges
def section(tag,ranges,cx,cy,dx,dy):
    cx,cy=int(np.rint(cx)),int(np.rint(cy))
    assert 0<=cy-dy and cy+dy<2051 and 0<=cx-dx and cx+dx<4096
    v={}
    for name in ['SCI','DQ']:
        h,pos=ranges[name];b=abs(h['BITPIX'])//8
        data=readpart(tag,pos+(cy-dy)*4096*b,pos+(cy+dy+1)*4096*b)
        z=np.frombuffer(data,dtype='>f4' if name=='SCI' else '>i2').reshape(-1,4096)
        v[name]=z[:,cx-dx:cx+dx+1].copy()
    v['xy']=np.array([cx-dx,cy-dy])
    return v
def pilot(tag):
    p,u,r=rawhd(tag)
    if not u:return
    w,x,y=u
    cuts=section(tag,r,x,y,100,54)
    a=cuts['SCI'].astype(float);g=cuts['DQ']==0
    bg=np.median(a[g]);s=mad(a[g])
    h=ndi.gaussian_filter(np.where(g,np.clip(a-bg,-20,125),0.),1.08)
    j,i=np.where(h==ndi.maximum_filter(h,7))
    k=h[j,i].argsort()[::-1][:6]
    print(tag,p['APERTURE'],round(x,2),round(y,2),'background',round(bg,1),round(s,1),p['EXPTIME'],flush=True)
    print(np.c_[i[k]-100,j[k]-54,h[j[k],i[k]],a[j[k],i[k]]].round(1),flush=True)
    np.savez_compressed(stamps/(tag+'-pilot.npz'),**cuts,x=x,y=y)
