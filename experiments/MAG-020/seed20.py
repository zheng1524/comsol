"""MAG-020. A new two-pad body in the same material system. No dynamic solve here."""
from pathlib import Path
import sys, os
HERE=Path(__file__).resolve().parent
PREV=HERE.parent/'MAG-019'
sys.path.insert(0,str(PREV))
import engine19 as e
from engine19 import np,mp,load,pack,put,read,hasharray,sha
from scipy.optimize import brentq
OUT=HERE/'results';INPUT=OUT/'design'
TMP=HERE/'local'
for d in [TMP,OUT,INPUT]:d.mkdir(exist_ok=True,parents=True)
# Design axes in this module are X, height above the mould datum, and right.
def ease(v,a,b):
    t=np.clip((v-a)/(b-a),0.,1.)
    return t*t*(3-2*t)
def rounded(a,b,c,r):
    u,v,w=a+r,b+r,c+r
    return r-np.sqrt(np.maximum(u,0.)**2+np.maximum(v,0.)**2+np.maximum(w,0.)**2)-np.minimum(np.maximum(np.maximum(u,v),w),0.)
def new_seed():
    x,z,w=mp.X[:,None,None],mp.Y[None,:,None],mp.Z[None,None,:]
    # Hardware and magnetization are identical to the reference B03.
    pose=dict(Q=[[56.,5.8,0.],[40.,5.,0.]],tilt_deg=[0.,0.],
              angles=[44.19795631765649,-152.41499105482006],parent='K1',symmetric=True)
    def core(mid,half,centre):
        def field(h):return rounded(abs(x-mid)-half,abs(z-centre)-h,abs(w)-6.95,1.35)
        d=brentq(lambda h:mp.volume(field(h))-1400.,2.,5.,xtol=1.e-11)
        return field(d)
    c1=core(21.,7.25,6.75)
    c2=core(75.,8.,6.8)
    # Two broad, level, radiused pads under the active ends. A shallow
    # bridge protects the board datum and leaves clearance under the battery.
    rear=1.-ease(x,22.5,30.)
    front=ease(x,65.,75.)
    waist=ease(x,49.5,55.)*(1.-ease(x,58.,65.))
    floor=1.46-.81*rear-.81*front+.91*waist
    halfwidth=8.70+.79*rear+.79*front-1.17*waist
    def shell(H):
        roof=H+.70*(1.-ease(x,26.,35.)+ease(x,62.,71.))-.65*waist
        return rounded(abs(x-50.)-39.,np.maximum(floor-z,z-roof),abs(w)-halfwidth,1.35)
    top=brentq(lambda H:mp.volume(shell(H))-mp.TARGETS[0],9.,15.,xtol=1.e-11)
    fields=np.stack([shell(top),c1,c2])
    geo=mp.inspect(pose,fields)
    return pose,fields,geo,top
def freeze():
    p,a,g,H=new_seed()
    assert g['ok'],g
    assert abs(g['gel']-10400)<.001 and np.allclose(g['cores'],1400,atol=.001,rtol=0)
    spec=dict(id='K1',pose=p,geometry=g,hashes=[hasharray(f) for f in a],roof_datum_mm=H)
    name=INPUT/'K1.json'
    if name.exists():assert read(name)['hashes']==spec['hashes']
    else:
        pack(INPUT/'K1.npz',a=a)
        put(name,spec)
    print('K1',np.round([g['gel'],*g['cores'],g['mg'],g['min_gap'],H],6),flush=True)
def turned():
    p,a=seed('K1')
    # Rz(pi) in the reporting frame. Swap the core names to preserve rear/front legend.
    assert np.allclose(mp.X,100.-mp.X[::-1]) and np.allclose(mp.Z,-mp.Z[::-1])
    pose=dict(Q=[[100.-x,h,0.] for x,h,z in p['Q']],tilt_deg=[0.,0.],
        angles=[(360.-v)%360.-180. for v in p['angles'][::-1]],parent='K1R',symmetric=True)
    fields=a[[0,2,1],::-1,:,::-1].copy()
    a0=np.deg2rad(p['angles'][::-1]);a1=np.deg2rad(pose['angles'])
    np.testing.assert_allclose(np.cos(a1),-np.cos(a0))
    np.testing.assert_allclose(np.sin(a1),np.sin(a0))
    geo=mp.inspect(pose,fields)
    assert geo['ok']
    return pose,fields,geo
def save_turned():
    p,a,g=turned()
    f=INPUT/'K1R.json'
    rec=dict(id='K1R',pose=p,geometry=g,hashes=[hasharray(k) for k in a],
          origin='K1',mounting='Rz(180deg), reverse core labels, PCB side forward')
    if f.exists(): assert read(f)['hashes']==rec['hashes']
    else:
        pack(INPUT/'K1R.npz',a=a)
        put(f,rec)
def seed(n):
    if n=='B03':return e.seed(n)
    assert n in ('K1','K1R')
    r=read(INPUT/(n+'.json'));a=load(INPUT/(n+'.npz'))['a']
    assert [hasharray(f) for f in a]==r['hashes']
    return r['pose'],a
if __name__=='__main__':
    freeze()
    save_turned()
