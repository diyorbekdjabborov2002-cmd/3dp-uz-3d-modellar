import sys, numpy as np, trimesh
m=trimesh.load(sys.argv[1]); lim=float(sys.argv[2])
n=m.face_normals; A=m.area_faces; c=m.triangles_center
ang=np.degrees(np.arcsin(np.clip(-n[:,2],0,1)))
sel=(ang>lim)&(c[:,2]>0.01)
z=c[sel,2]; r=np.hypot(c[sel,0],c[sel,1])
h,e=np.histogram(z,bins=40,range=(0,201),weights=A[sel])
for i in range(40):
  if h[i]>1: 
    s=(z>=e[i])&(z<e[i+1]); print(f"z {e[i]:6.1f}-{e[i+1]:6.1f} area {h[i]:8.1f}  r med {np.median(r[s]):.1f} n={s.sum()}")
