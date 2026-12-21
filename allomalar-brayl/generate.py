"""Allomalar byustlari postamentining old tomoniga bo'rtma Brayl yozuvli lavha qo'shadi.
Old lavhadagi harfli yozuv yangi lavha ichida qoladi; original mesh o'zgarmaydi: lavha va nuqtalar alohida yopiq qobiqlar sifatida qo'shiladi
(slicer ularni birlashtiradi)."""
import numpy as np, sys, os

# O'zbek (kirill asosidagi) Brayl alifbosi, nuqta raqamlari
BR = {'А':'1','Б':'12','В':'2456','Г':'1245','Д':'145','Е':'15','Ж':'245','З':'1356',
      'И':'24','Й':'12346','К':'13','Л':'123','М':'134','Н':'1345','О':'135','П':'1234',
      'Р':'1235','С':'234','Т':'2345','У':'136','Ф':'124','Х':'125','Ц':'14','Ч':'12345',
      'Ш':'156','Ў':'1236','Қ':'13456','Ғ':'12456','Ҳ':'1456','-':'36','#':'3456',' ':''}
DIG = {'1':'1','2':'12','3':'14','4':'145','5':'15','6':'124','7':'1245','8':'125','9':'24','0':'245'}

def cells(text):
    out=[]; innum=False
    for ch in text:
        if ch.isdigit():
            if not innum: out.append(BR['#']); innum=True
            out.append(DIG[ch])
        else:
            innum=False; out.append(BR[ch])
    return out

def unicode_braille(cs):
    s=''
    for c in cs:
        v=0
        for d in c: v|=1<<(int(d)-1)
        s+=chr(0x2800+v)
    return s

DOT_D=1.5; DOT_H=0.6; DOT_P=2.5; CELL_P=6.2; LINE_P=10.0

def box(x0,x1,y0,y1,z0,z1):
    v=np.array([[x0,y0,z0],[x1,y0,z0],[x1,y1,z0],[x0,y1,z0],[x0,y0,z1],[x1,y0,z1],[x1,y1,z1],[x0,y1,z1]],float)
    f=[(0,2,1),(0,3,2),(4,5,6),(4,6,7),(0,1,5),(0,5,4),(1,2,6),(1,6,5),(2,3,7),(2,7,6),(3,0,4),(3,4,7)]
    return v[np.array(f)]

def slab_chamfered(x0,x1,y0,y1,z0,z1,c):
    # prism: profile in x-y (chamfer at back corners y1), extruded in z
    cx=abs(c); P=[(x0,y0),(x1,y0),(x1,y1-c),(x1-cx,y1),(x0+cx,y1),(x0,y1-c)]
    n=len(P); tris=[]
    bot=[(x,y,z0) for x,y in P]; top=[(x,y,z1) for x,y in P]
    for i in range(1,n-1):
        tris.append([bot[0],bot[i+1],bot[i]]); tris.append([top[0],top[i],top[i+1]])
    for i in range(n):
        j=(i+1)%n
        tris.append([bot[i],bot[j],top[j]]); tris.append([bot[i],top[j],top[i]])
    return np.array(tris,float)

def dome(cx,y0,cz,sgn=1,seg=20,rings=6):
    """Spherical cap on plane y=y0, bulging to +y, with 0.4 mm embed below."""
    a=DOT_D/2; h=DOT_H; R=(a*a+h*h)/(2*h); emb=0.4
    # profile: radius r(t), height y(t) from base ring (embedded) up to tip
    prof=[(a,-emb),(a,0.0)]
    th_max=np.arcsin(a/R)
    for k in range(1,rings+1):
        th=th_max*(1-k/rings)
        prof.append((R*np.sin(th), R*np.cos(th)-(R-h)))
    ang=np.linspace(0,2*np.pi,seg,endpoint=False)
    def pt(r,yy,t): return (cx+r*np.cos(t), y0+sgn*yy, cz+r*np.sin(t))
    tris=[]
    for (r0,h0),(r1,h1) in zip(prof[:-1],prof[1:]):
        for i in range(seg):
            t0,t1=ang[i],ang[(i+1)%seg]
            if r1<1e-9:
                tris.append([pt(r0,h0,t0),pt(r0,h0,t1),pt(0,h1,0)])
            else:
                tris.append([pt(r0,h0,t0),pt(r0,h0,t1),pt(r1,h1,t1)])
                tris.append([pt(r0,h0,t0),pt(r1,h1,t1),pt(r1,h1,t0)])
    # bottom cap
    for i in range(seg):
        t0,t1=ang[i],ang[(i+1)%seg]
        tris.append([pt(0,-emb,0),pt(a,-emb,t1),pt(a,-emb,t0)])
    T=np.array(tris,float)
    return T

def orient_check(T):
    # make outward: signed volume positive
    v=np.einsum('ij,ij->i',T[:,0],np.cross(T[:,1],T[:,2])).sum()/6
    return T if v>0 else T[:,[0,2,1]]

def load(p):
    with open(p,'rb') as f:
        f.seek(80); c=int(np.frombuffer(f.read(4),'<u4')[0])
        d=np.frombuffer(f.read(c*50),dtype=np.dtype([('n','<f4',3),('v','<f4',(3,3)),('a','<u2')]))
    return d

def save(path, d_orig, extra):
    ex=extra.astype(np.float32)
    n=np.cross(ex[:,1]-ex[:,0],ex[:,2]-ex[:,0]); n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-12
    e=np.zeros(len(ex),dtype=d_orig.dtype); e['n']=n; e['v']=ex
    with open(path,'wb') as f:
        hdr=b'3dp.uz allomalar brayl'.ljust(80,b' ')
        f.write(hdr); f.write(np.uint32(len(d_orig)+len(e)).tobytes())
        f.write(d_orig.tobytes()); f.write(e.tobytes())

def find_back(V):
    """Postament orqa paneli: +y normalli eng katta tekis yuz (z<40)."""
    V=V[V[:,:,2].max(1)<40].astype(np.float64)
    n=np.cross(V[:,1]-V[:,0],V[:,2]-V[:,0]); a=np.linalg.norm(n,axis=1)/2; n/=2*a[:,None]+1e-12
    m=n[:,1]>0.99; y=np.round(V[m][:,:,1].mean(1),2); best=None
    for yy in np.unique(y):
        mm=np.where(m)[0][y==yy]; A=a[mm].sum()
        P=V[mm].reshape(-1,3)
        if P[:,2].min()<12 or P[:,2].max()>37: continue
        if best is None or A>best[0]: best=(A,yy,P[:,0].min(),P[:,0].max(),P[:,2].min(),P[:,2].max())
    # plinth outer back face (z from 0)
    pl=None
    for yy in np.unique(y):
        mm=np.where(m)[0][y==yy]; P=V[mm].reshape(-1,3)
        if P[:,2].min()<0.01 and P[:,2].max()<12:
            if pl is None or yy>pl[0]: pl=(yy,P[:,0].min(),P[:,0].max())
    m2=n[:,1]<-0.99; y2=np.round(V[m2][:,:,1].mean(1),2); plf=None
    for yy in np.unique(y2):
        mm=np.where(m2)[0][y2==yy]; P=V[mm].reshape(-1,3)
        if P[:,2].min()<0.01 and P[:,2].max()<12:
            if plf is None or yy<plf: plf=yy
    return best,pl,plf

def build(name, lines):
    d=load(f'/mnt/project-files/{name}.stl'); V=d['v']
    (A,yb,xb0,xb1,zb0,zb1),(yp,xp0,xp1),ypf=find_back(V)
    print(name,'plinth front y',ypf,'x',xp0,xp1,'panel top z',zb1)
    # Old lavha: plintus enida, old yuzi plintus oldi bilan tekis, balandligi postament tepasigacha.
    # U old tomondagi harfli yozuvni to'liq yopadi (slicer qobiqlarni birlashtiradi).
    sx0,sx1=xp0,xp1; sy0=ypf; sy1=ypf+11.0; sz0=0.0; sz1=zb1
    slab=orient_check(slab_chamfered(sx0,sx1,sy1,sy0,sz0,sz1,-0.8))
    parts=[slab]; xc=(sx0+sx1)/2
    allc=[cells(t) for t in lines]
    nlines=len(allc); zc_mid=11.0+(sz1-11.0)/2
    info=[]
    for li,cs in enumerate(allc):
        width=(len(cs)-1)*CELL_P+DOT_P
        assert width+2*DOT_D < (sx1-sx0)-4, (name,lines[li],width)
        x_start=xc-width/2
        ztop=zc_mid+(nlines-1)*LINE_P/2-li*LINE_P+DOT_P   # dot 1 row
        for ci,c in enumerate(cs):
            # old tomon: o'quvchi +y yo'nalishiga qaraydi, uning chap tomoni -x
            for dch in c:
                dn=int(dch); col=0 if dn in (1,2,3,7) else 1; row=(dn-1)%3
                xr=ci*CELL_P+col*DOT_P            # reader's coordinate left->right
                x=xc-width/2+xr
                z=ztop-row*DOT_P
                parts.append(orient_check(dome(x,sy0,z,-1)))
        info.append((lines[li],unicode_braille(cs),len(cs),round(width,1)))
    extra=np.concatenate(parts)
    os.makedirs('/mnt/project-files/allomalar-brayl',exist_ok=True)
    out=f'/mnt/project-files/allomalar-brayl/{name}_brayl.stl'
    save(out,d,extra); print(' ->',out,info)
    return info

if __name__=='__main__':
    JOBS={'temur':['АМИР ТЕМУР','1336-1405'],
          'bobur':['БОБУР','1483-1530'],
          'ulugbek':['УЛУҒБЕК','1394-1449'],
          'shayboniyxon':['ШАЙБОНИЙХОН','1451-1510'],
          'jaloliddin':['ЖАЛОЛИДДИН','1198-1231']}
    for k in sys.argv[1:] or JOBS:
        build(k,JOBS[k])
