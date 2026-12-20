"""Generate mm-unit CAD references of ONE mold pair, ONE slot and ONE reusable stop type.
The masters have no shrinkage, hydraulic features, fasteners or material compensation.
"""
from pathlib import Path
from collections import Counter
import struct
import numpy as np
from geometry import shape,f,limits,parts,inspect
from native import HOME,OUT,read,put,digest
from tables import csvfile

MFG=HOME/'manufacturing'
def block(x,lo,hi,depth,outer,base):
    # A single connected manifold with opening at Z=0. Triangle rings are
    # oriented outward, the floor rises toward +Z. Depth >0.
    tris=[]
    def quad(a,b,c,d):
        tris.extend([[a,b,c],[a,c,d]])
    def pts(x,y,z=0):
        return np.column_stack([x,np.broadcast_to(y,x.shape),np.broadcast_to(z,x.shape)])
    def band(A,B):
        for i in range(len(A)-1):quad(A[i],A[i+1],B[i+1],B[i])
    xmin,xmax,ymin,ymax=outer
    assert min(x)>xmin and max(x)<xmax and np.all(depth>0) and np.all(depth<base)
    assert min(lo)>ymin and max(hi)<ymax
    b,t=pts(x,lo),pts(x,hi)
    south,north=pts(x,ymin),pts(x,ymax)
    band(south,b);band(t,north)
    bed1,bed2=pts(x,lo,-depth),pts(x,hi,-depth)
    band(bed1,bed2)
    inner=np.vstack([b,t[::-1]])
    lower=np.vstack([bed1,bed2[::-1]])
    for j in range(len(inner)):
        quad(inner[j-1],inner[j],lower[j],lower[j-1])
    for a,idx in [(xmin,0),(xmax,-1)]:
        cut=[ymin,lo[idx],hi[idx],ymax]
        xx=np.sort([a,x[idx]])
        for u,v in zip(cut,cut[1:]):band(pts(xx,u),pts(xx,v))
    rim=np.vstack([pts(np.array([xmin]),ymin),south,pts(np.full(4,xmax),[ymin,lo[-1],hi[-1],ymax]),
                   north[::-1],pts(np.full(3,xmin),[ymax,hi[0],lo[0]])])
    rear=rim-[0,0,base];center=np.array([(xmin+xmax)/2,(ymin+ymax)/2,-base])
    for j in range(len(rim)):
        quad(rim[j-1],rear[j-1],rear[j],rim[j])
        tris.append([rear[j],rear[j-1],center])
    return np.array(tris)
def cuboid(x,y,z):
    a=np.array([[0,-y/2,0],[x,-y/2,0],[x,y/2,0],[0,y/2,0]])
    b=a+[0,0,z]
    quad=[a[::-1],b]
    for j in range(4):quad.append([a[j-1],a[j],b[j],b[j-1]])
    return np.array(quad)[:,[[0,1,2],[0,2,3]]].reshape(-1,3,3)
def stl(name,tris,expected):
    tris=tris.astype('<f4')
    a,b,c=tris.astype(float).transpose(1,0,2)
    n=np.cross(b-a,c-a)
    area2=np.linalg.norm(n,axis=1)
    assert min(area2)>1e-8
    vol=(np.sum(a*np.cross(b,c))/6)
    assert abs(vol-expected)<.03,(name,vol,expected)
    edges=Counter((tuple(t[i-1]),tuple(t[i])) for t in tris for i in range(3))
    assert all(v==1 and edges[(b,a)]==1 for (a,b),v in edges.items())
    vertices=set(a for a,b in edges)
    assert len(vertices)-len(edges)//2+len(tris)==2
    data=np.zeros(len(tris),dtype=[('n','<f4',(3,)),('p','<f4',(3,3)),('att','<u2')])
    data['n']=n/area2[:,None];data['p']=tris
    path=MFG/(name+'.stl')
    path.write_bytes(b'MAG004 V3 - mm - reference interfaces, NOT production tooling'.ljust(80)+struct.pack('<I',len(tris))+data.tobytes())
    return dict(file=path.name,triangles=len(tris),volume_mm3=vol,target_mm3=expected,
                bound_min_mm=tris.min(axis=(0,1)),bound_max_mm=tris.max(axis=(0,1)),
                two_manifold=True,sha256=digest(path))
def generate():
    MFG.mkdir(exist_ok=True)
    plan=read(OUT/'tooling.json')['plans']
    d=plan[0]['after'];z=d['z']
    assert all(p['after']['z']==z for p in plan)
    x=np.linspace(0,24,481);b,t,w=shape(z,x)
    neg=block(x,b,t,w/2,(-3,27,-3,10),5.5)
    pos=neg[:,::-1]*[1,1,-1]
    cad=[stl('body_Zminus',neg,30*13*5.5-337.5),stl('body_Zplus',pos,30*13*5.5-337.5)]
    slotx=np.r_[-9.64,np.linspace(-1,1,101),9.64]
    h=(1+.2*z[4]*f(slotx))/d['a']
    # Slot in local frame. Its opening is at Z=0, Z=-3 is the bed.
    slot=block(slotx,-h,h,0*slotx+3,(-12,12,-4,4),5)
    cad.append(stl('shared_slot',slot,24*8*5-19.28*6/d['a']))
    cad.append(stl('stop_insert',cuboid(.8,2/d['a'],3),.8*6/d['a']))
    csvfile('cad_manifest.csv',cad,folder=MFG)
    paths=[]; margins=[];setting=[]
    for p in plan:
        d=p['after'];k=d['k']
        for mode,d0 in [('O',d),('R',p['reference'])]:
            check=inspect(d0)
            for pair,v in check['distances'].items():
                left,right=pair.split('-')
                threshold=1.2 if right.isdigit() and min(int(left),int(right))>=4 else .5
                assert v[0]>=threshold
                margins.append(dict(route=f'{mode}-K{k}',between=pair,section='XZ' if right=='Z' else 'X' if right=='ends' else 'XY',
                       gap_mm=v[0],eroded_mm=v[0]-.2,min_mm=threshold,pass_eroded=v[0]-.2>=threshold-.2,
                       witness_1=v[1],witness_2=v[2]))
            assert check['h_min']>=1.2
        for j,l,r,fn in parts(d):
            mid=(l+r)/2;low,high=fn(np.array([mid]))
            # All parts have constant central Z width. Each insertion is a rigid Z translation.
            paths.append(dict(route=f'O-K{k}',order=j-1,part=({2:'电池',3:'PCB'}.get(j,'芯'+str(j-3))),
                       X_mm=mid,Y_mm=(low[0]+high[0])/2,part_center_z_mm='5.0 -> 0.0',
                       head_contact_z_mm='6.5 -> 1.5 -> 6.5',motion='−Z 放入，固定后定位头沿 +Z 退出',
                       angle_deg='' if j<4 else d['n'][j-4]*15))
            if j>=4:
                L=r-l
                assert L/2-1>=.38-1e-8 and L/2+.8<=9.64 and abs(L*10-round(L*10))<1e-8
                setting.append(dict(route=f'O-K{k}',chip=j-3,half_ticks=round(L*10),face_L_mm=-L/2,face_R_mm=L/2,
                                flat_each_mm=L/2-1,stop_end_margin_mm=9.64-L/2-.8,width_mm=3,
                                volume_mm3=L*6/d['a'],angle_deg=15*d['n'][j-4]))
    csvfile('paths.csv',paths,folder=MFG);csvfile('clearance.csv',margins,folder=MFG)
    csvfile('stops.csv',setting,folder=MFG)
    return cad
