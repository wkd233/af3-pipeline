from pathlib import Path
import numpy as np
import pymol
from pymol import cmd
from PIL import Image,ImageDraw,ImageFont
print(cmd.get_version())
out=Path('structure_figures');out.mkdir(exist_ok=True)
for kind in ('HB','Full'):
 path=Path('models')/(kind+'.cif')
 print(path)
 D={}
 for l in path.read_text().splitlines():
  if l.startswith('ATOM '):
   f=l.split();ch=f[6]
   if ch not in 'AB' or f[2]=='H':continue
   n=int(f[8])+(191 if kind=='HB' and ch=='A' else 0)
   D.setdefault((ch,n),{})[f[3]]=np.array(f[10:13],float)
 def xyz(c,i):return np.array(list(D[c,i].values()))
 aa=[228,276,311,403,431] if kind=='HB' else [366,370,374]
 def dist(i,j):return np.linalg.norm(xyz('A',i)[:,None]-xyz('B',j),axis=2).min()
 for i in aa: print(i,sorted((round(float(dist(i,j)),2),j) for c,j in D if c=='B')[:5])
 bb=[80,81,85] if kind=='HB' else [55,89,74]
 keys=[('A',i) for i in aa]+[('B',j) for j in bb]
 for c,i in keys:print(c,i,next(l.split()[5] for l in path.read_text().splitlines() if l.startswith('ATOM ') and l.split()[6]==c and int(l.split()[8])==i-(191 if kind=='HB' and c=='A' else 0)))
 cmd.reinitialize();cmd.load(str(path),'mol');cmd.remove('not polymer.protein')
 if kind=='HB':cmd.alter('chain A','resi=str(int(resi)+191)')
 cmd.hide('everything');cmd.show('cartoon');cmd.bg_color('white')
 for name,color in [('sea',[.07,.59,.6]),('bluex',[.21,.42,.77]),('hotx',[1,.31,.09]),('sunx',[.97,.68,.04])]:cmd.set_color(name,color)
 cmd.color('sea','chain A');cmd.color('bluex','chain B')
 for k,v in [('orthoscopic',1),('ray_shadows',0),('depth_cue',0),('ambient',.55),('specular',.15),('ray_opaque_background',1),('antialias',1),('max_threads',6),('field_of_view',20)]:cmd.set(k,v)
 def unit(v):return v/np.linalg.norm(v)
 def av(c):return np.mean([d['CA'] for (x,n),d in D.items() if x==c and (c=='B' or n<590)],0)
 def center(k):return xyz(*k).mean(0)
 def sel(k):return 'chain %s and resi %d'%k
 def mark(k,col):
  cmd.show('sticks',sel(k));cmd.color(col,sel(k));cmd.show('spheres',sel(k)+' and name CA')
 points=np.array([d['CA'] for d in D.values()])
 for detail in [False,True]:
  picks=keys if not detail else [k for k in keys if k[1] not in (311,403,431)]
  x=unit(av('B')-av('A'))
  if detail:x=unit(np.mean([center(k) for k in picks if k[0]=='B'],0)-np.mean([center(k) for k in picks if k[0]=='A'],0))
  v=center(picks[0])-center(picks[1 if kind=='HB' else 2])
  if not detail and kind=='HB':v=center(('A',228))-center(('A',403))
  z=unit(np.cross(x,v));y=np.cross(z,x)
  R=np.array([x,y,z])
  if detail:
   cmd.hide('sticks');cmd.hide('spheres');cmd.set('cartoon_transparency',.78);cmd.set('stick_radius',.26);cmd.set('sphere_scale',.22)
   cen=np.mean([center(k) for k in picks],0);span=27 if kind=='HB' else 29
   for k in picks:mark(k,'hotx' if k[0]=='A' else 'sunx')
   for i,j in ([(228,81),(228,85),(276,80),(276,81)] if kind=='HB' else [(366,55),(366,89),(370,89),(374,74)]):
    m,n=np.unravel_index(np.argmin(np.linalg.norm(xyz('A',i)[:,None]-xyz('B',j),axis=2)),(len(D['A',i]),len(D['B',j])))
    cmd.distance('closepairs',sel(('A',i))+' and name '+list(D['A',i])[m],sel(('B',j))+' and name '+list(D['B',j])[n])
   cmd.hide('labels');cmd.set('dash_color','gray20');cmd.set('dash_radius',.085);cmd.set('dash_gap',.18)
  else:
   q=points@R.T;cen=(q.max(0)+q.min(0))/2@R;span=max(np.ptp(q,axis=0)[:2])+12
   cmd.set('sphere_scale',1.25)
   for k in picks:
    if k[0]=='A':mark(k,'hotx' if k[1] not in (311,403,431) else 'magenta')
  distv=span/2/np.tan(np.pi/18)
  cmd.viewport(800,800)
  cmd.set_view([*R.T.flatten(),0,0,-distv,*cen,distv-(18 if detail else 120),distv+(18 if detail else 120),20])
  tag=kind+str(int(detail))
  print(tag,[(c,n,((.5+(center((c,n))-cen)@R.T/span*np.array([1,-1,1]))[:2]*800).astype(int).tolist()) for c,n in picks],flush=True)
  cmd.png(str(out/(tag+'.png')),width=1100,height=1100,ray=1)

