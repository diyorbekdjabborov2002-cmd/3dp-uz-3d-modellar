"""Old lavhadagi bo'rtma harflarni olib tashlab, o'rniga Brayl nuqtalarini qo'yadi.
O'lchamlar temur_brayl.stl namunasidan olingan (standart Braylning 70%):
nuqta diametri 1.05 mm, balandligi 0.42 mm, nuqtalar oralig'i 1.75 mm,
belgilar oralig'i 4.2 mm, qatorlar oralig'i 7.0 mm, qatorlar chapdan tekislangan.
Ishlatish: python3 lavha_brayl.py kirish.stl chiqish.stl "BOBUR" "1483-1530"
"""
import sys, numpy as np

LAT = {'A':'1','B':'12','C':'14','D':'145','E':'15','F':'124','G':'1245','H':'125','I':'24','J':'245',
       'K':'13','L':'123','M':'134','N':'1345','O':'135','P':'1234','Q':'12345','R':'1235','S':'234',
       'T':'2345','U':'136','V':'1236','W':'2456','X':'1346','Y':'13456','Z':'1356',' ':'','-':'36','#':'3456'}
# O'zbek (kirill asosidagi) Brayl harflari
LAT.update({'А':'1','Б':'12','В':'2456','Г':'1245','Д':'145','Е':'15','Ж':'245','З':'1356','И':'24','Й':'12346',
    'К':'13','Л':'123','М':'134','Н':'1345','О':'135','П':'1234','Р':'1235','С':'234','Т':'2345','У':'136',
    'Ф':'124','Х':'125','Ц':'14','Ч':'12345','Ш':'156','Ў':'1236','Қ':'13456','Ғ':'12456','Ҳ':'1456'})
DIG = {'1':'1','2':'12','3':'14','4':'145','5':'15','6':'124','7':'1245','8':'125','9':'24','0':'245'}
DOT_D, DOT_H, DOT_P, CELL_P, LINE_P = 1.05, 0.42, 1.75, 4.2, 7.0
LEFT_OFF = 2.522      # lavha chap chetidan 1-nuqta markazigacha (namunadan)
ZTOP_OFF = 15.282     # lavha pastidan 1-qator 1-nuqta markazigacha (29.79 - 14.508)
FRAME_TOL = 0.01

def cells(t):
    out=[]; num=False
    for ch in t.upper():
        if ch.isdigit():
            if not num: out.append(LAT['#']); num=True
            out.append(DIG[ch])
        else: num=False; out.append(LAT[ch])
    return out

def load(p):
    with open(p,'rb') as f:
        f.seek(80); c=int(np.frombuffer(f.read(4),'<u4')[0])
        return np.frombuffer(f.read(c*50),dtype=np.dtype([('n','<f4',3),('v','<f4',(3,3)),('a','<u2')]))

def dome(cx, y0, cz, seg=24, rings=7, emb=0.3):
    a=DOT_D/2; h=DOT_H; R=(a*a+h*h)/(2*h); thm=np.arcsin(a/R)
    prof=[(a,-emb),(a,0.0)]+[(R*np.sin(thm*(1-k/rings)), R*np.cos(thm*(1-k/rings))-(R-h)) for k in range(1,rings+1)]
    ang=np.linspace(0,2*np.pi,seg,endpoint=False)
    pt=lambda r,yy,t:(cx+r*np.cos(t), y0-yy, cz+r*np.sin(t))   # -y tomonga bo'rtadi
    T=[]
    for (r0,h0),(r1,h1) in zip(prof[:-1],prof[1:]):
        for i in range(seg):
            t0,t1=ang[i],ang[(i+1)%seg]
            if r1<1e-9: T.append([pt(r0,h0,t0),pt(r0,h0,t1),pt(0,h1,0)])
            else:
                T.append([pt(r0,h0,t0),pt(r0,h0,t1),pt(r1,h1,t1)]); T.append([pt(r0,h0,t0),pt(r1,h1,t1),pt(r1,h1,t0)])
    for i in range(seg): T.append([pt(0,-emb,0),pt(a,-emb,ang[(i+1)%seg]),pt(a,-emb,ang[i])])
    T=np.array(T)
    vol=np.einsum('ij,ij->i',T[:,0],np.cross(T[:,1],T[:,2])).sum()
    return T if vol>0 else T[:,[0,2,1]]

def main(src,dst,lines):
    d=load(src); V=d['v']
    # old lavha: eng ko'p -y normalli tekis yuz, z 14.5..34.6 oralig'ida
    box=(V[:,:,2].min(1)>=14.4)&(V[:,:,2].max(1)<=34.7)&(V[:,:,1].max(1)<15)
    R=V[box].reshape(-1,3)
    ys,cnt=np.unique(R[:,1].round(3),return_counts=True)
    py=float(ys[np.argmax(cnt)]); fy=float(ys.min())          # lavha yuzi va ramka
    inpl=R[np.abs(R[:,1]-py)<1e-3]
    x0,x1=inpl[:,0].min(),inpl[:,0].max(); z0,z1=inpl[:,2].min(),inpl[:,2].max()
    rem=box&(V[:,:,1].min(1)>fy+FRAME_TOL)&(V[:,:,0].min(1)>=x0-1e-3)&(V[:,:,0].max(1)<=x1+1e-3)
    print(f'lavha y={py:.3f} x {x0:.3f}-{x1:.3f} z {z0:.3f}-{z1:.3f}; olib tashlanadi {rem.sum()} uchburchak')
    Rm=V[rem].astype(np.float64)
    # chegara qirralari (olib tashlangan to'plamda bir marta uchraydi)
    E={}
    for t in Rm:
        for i in range(3):
            a,b=tuple(np.round(t[i],5)),tuple(np.round(t[(i+1)%3],5))
            k=(min(a,b),max(a,b)); E[k]=E.get(k,0)+1
    bnd=[k for k,c in E.items() if c==1]
    BP=np.unique(np.array([p for k in bnd for p in k]),axis=0)
    on_edge=(np.abs(BP[:,0]-x0)<1e-3)|(np.abs(BP[:,0]-x1)<1e-3)|(np.abs(BP[:,2]-z0)<1e-3)|(np.abs(BP[:,2]-z1)<1e-3)
    assert on_edge.all() and (np.abs(BP[:,1]-py)<1e-3).all(), 'chegara to\'rtburchak emas'
    c=np.array([(x0+x1)/2,py,(z0+z1)/2]); ang=np.arctan2(BP[:,2]-c[2],BP[:,0]-c[0]); BP=BP[np.argsort(ang)]
    panel=np.array([[c,BP[i],BP[(i+1)%len(BP)]] for i in range(len(BP))])
    nrm=np.cross(panel[:,1]-panel[:,0],panel[:,2]-panel[:,0])
    if nrm[:,1].mean()>0: panel=panel[:,[0,2,1]]
    parts=[panel]; info=[]
    for li,t in enumerate(lines):
        cs=cells(t); assert len(cs)<=11, t
        ztop=z0+ZTOP_OFF-li*LINE_P
        for ci,cl in enumerate(cs):
            for ch in cl:
                n=int(ch); col=0 if n<=3 else 1; row=(n-1)%3
                parts.append(dome(x0+LEFT_OFF+ci*CELL_P+col*DOT_P, py, ztop-row*DOT_P))
        info.append(''.join(chr(0x2800+sum(1<<(int(k)-1) for k in cl)) for cl in cs))
    ex=np.concatenate(parts).astype(np.float32)
    n=np.cross(ex[:,1]-ex[:,0],ex[:,2]-ex[:,0]); n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-12
    e=np.zeros(len(ex),dtype=d.dtype); e['n']=n; e['v']=ex
    out=np.concatenate([d[~rem],e])
    with open(dst,'wb') as f:
        f.write(b'3dp.uz lavha brayl'.ljust(80,b' ')); f.write(np.uint32(len(out)).tobytes()); f.write(out.tobytes())
    print('->',dst,info,'nuqtalar',len(parts)-1)

if __name__=='__main__':
    main(sys.argv[1],sys.argv[2],sys.argv[3:])
