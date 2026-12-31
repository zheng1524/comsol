"""Preprocessing only. Use archived rigid window and common 017E Q1 octant/contact mapping.
The robot and its two magnetic volumes are fixed independently of mesh size.
"""
from base18 import *
from scipy.special import expit,softmax
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from itertools import product
from functools import lru_cache
D=ARCH/'MAG-017D-stability'/'repro'
sys.path.insert(0,str(D))
import build as form
H=np.array([32,6,8]);L=np.array([16,6,5])
gc=np.array(list(product([0,1], repeat=3)))[[0,4,2,6,1,5,3,7]]
gp=(1+(2*gc-1)/np.sqrt(3))/2
N=np.where(gc[None],gp[:,None,:],1-gp[:,None,:]).prod(2)
OFS=np.array([0.,1.2,0.])
def placement(h,x=50,z=0,T=150,boot='P'):
    assert T in (120,150,180,210,240) and boot in ('P','R') and h>=45.
    return dict(h=h,x=x,z=z,T=T,boot=boot,Br=1.22,radius=25.,rotation='CW +Z view')
def init(n='A'):
    p,a=historic(n)
    v=sh.inspect(a,p['Q'])
    assert v['ok'],v
    return p,a,v
def grid(g,points):
    size=g['size'];h=g['step']
    a=(points-sh.LO)/h
    ij=np.floor(a).astype(int)
    i=np.full(np.prod(size+1),-1);i[g['ids']]=np.arange(len(g['ids']))
    loc=i[np.ravel_multi_index((ij[:,None]+gc).transpose(2,0,1),size+1)]
    w=np.where(gc[None],(a-ij)[:,None],1.-(a-ij)[:,None]).prod(2)
    assert not np.any((loc<0)&(w>1.e-8))
    return csr_matrix((w.ravel(),loc.clip(0).ravel(),np.arange(len(points)+1)*8),shape=(len(points),len(g['ids'])))
def markers(pose):
    b,p=np.array(pose['Q'])
    pcb=sh.grid([np.linspace(-w/2,w/2,n) for w,n in zip(sh.DIM,(7,3,5))])+p
    a=np.linspace(0,2*np.pi,24,endpoint=False)
    battery=b+np.array([[5*np.cos(t),h,5*np.sin(t)] for t in a for h in (-1.25,1.25)])
    return battery,pcb
def meshdata(root,level,pose,fields):
    size=L if level=='L' else H
    h=(sh.HI-sh.LO)/size
    nodes=sh.grid([np.linspace(a,b,k+1) for a,b,k in zip(sh.LO,sh.HI,size)])
    idx=sh.grid([np.arange(k) for k in size])
    cells=np.ravel_multi_index((idx[:,None]+gc).transpose(2,0,1),size+1)
    q=sh.grid([(np.arange(k)+.5)/k for k in sh.CFG['quadrature']])
    pts=nodes[cells[:,0],None]+q[None]*h
    rate=4.5/sh.CFG['smooth_mm']
    phi=sh.interp(fields[0],pts.reshape(-1,3)).reshape(pts.shape[:2])
    score=expit(rate*phi).mean(1)
    lattice=OUT/'fixed'/(root+'_'+level+'.npz')
    if not lattice.exists():
        assert hasharray(fields)==hasharray(historic(root)[1])
        ix=np.flatnonzero(score>4.e-7)
        pack(lattice,ix=ix,tail=score[ix]<.012)
    data=load(lattice);ix=data['ix'];tail=data['tail']
    miss=np.delete(score,ix)
    assert miss.sum()*h.prod()<.01 and miss.max()<4.e-6 and score[ix].min()>1.e-9,'fixed mesh'
    ids=np.unique(cells[ix]);xyz=nodes[ids]+OFS;elem=np.searchsorted(ids,cells[ix])
    p=pts[ix].reshape(-1,3);dv=h.prod()/len(q)
    geo=sh.inspect(fields,pose['Q']);assert geo['ok'],geo['reason']
    bat,pcb,port=sh.rigid(p,np.array(pose['Q']))
    # Disjoint soft window/PCB as in 014. Normalize exact rigid and material budgets on each level.
    zero=phi[ix].ravel()
    def solids(d):
        e=expit(rate*(zero+d))
        def correct(w,f,v):
            t=brentq(lambda x:w@expit(rate*(x-f))*dv-v,-.7,.7,xtol=1.e-12)
            return expit(rate*(t-f)),t
        b,bh=correct(e,bat,sh.VQ[0]);c,ch=correct(e*(1-b),pcb,sh.VQ[1])
        free=e*(1.-b)*(1.-c-np.minimum(expit(-rate*port),1.-c))
        return free,e*b,e*(1-b)*c,bh,ch
    # Scalar root with independent volume corrections for the two devices.
    d=0.
    for _ in range(10):
        free,b,c,bh,ch=solids(d)
        diff=13200-free.sum()*dv
        if abs(diff)<1.e-6:break
        e=expit(rate*(zero+d));d+=diff/((e*(1-e)).sum()*rate*dv)
    assert abs(diff)<1.e-6
    phi12=np.stack([sh.interp(f,p) for f in fields[1:]],1)
    goal=np.array(read(M13/'next_start/3163_019_A/manifest.json')['geometry']['cores'] if root=='A'
                  else sh.inspect(historic(root)[1],pose['Q'])['cores'])
    assert abs(goal.sum()-2800)<.001
    shift=np.zeros(2)
    for _ in range(12):
        mix=softmax(rate*np.c_[np.zeros(len(p)),phi12+shift],axis=1)
        v=mix[:,1:];vol=free@v*dv
        if max(abs(vol-goal))<1.e-7:break
        shift-=np.linalg.solve(rate*(np.diag(vol)-v.T@(v*free[:,None])*dv),vol-goal)
    assert max(abs(vol-goal))<1e-6
    w=np.column_stack((free[:,None]*mix,b,c))
    assert w.min()>-1e-10 and w.sum(1).max()<=1.+1.e-10
    tile=w.reshape(-1,2,3,2,4,2,3,5)
    octants=tile.mean((2,4,6)).reshape(-1,8,5)
    depth=tile[...,:3].sum(-1).mean((2,6)).transpose(0,1,2,4,3).reshape(-1,8,4)
    table=np.zeros((8*size.prod(),10))
    oi=np.ravel_multi_index((idx[ix,None]*2+sh.grid([np.arange(2)]*3)).transpose(2,0,1),size*2)
    table[oi,:5]=octants;table[oi,5:9]=depth;table[oi,9]=tail[:,None]
    pos=N@xyz[elem]
    jj=np.floor((pos-sh.LO-OFS)*2/h).astype(int)
    weights=table[np.ravel_multi_index(jj.transpose(2,0,1),size*2)]
    np.testing.assert_allclose(weights[:,:,5:9].mean(-1),weights[:,:,:3].sum(-1),atol=1.e-11)
    phases=weights[:,:,:5].sum((0,1))*h.prod()/8
    rho=np.r_[1.07,1.876,1.876,np.array([500.,802.])/sh.VQ]
    mw=weights[:,:,:5]@rho*h.prod()/8
    mass=np.bincount(elem.ravel(),(mw@N).ravel())
    np.testing.assert_allclose(phases,np.r_[10400.,goal,sh.VQ],atol=.001,rtol=0)
    assert abs(mass.sum()-17682.8)<.005
    theta=np.deg2rad(pose['angles'][:2])
    g=dict(x=xyz,e=elem,tb=table,axis=np.array([0.,1.,0.]),mass=mass,ids=ids,
           rho=rho,M=105000*np.c_[np.cos(theta),np.sin(theta)],theta=theta,step=h,size=size)
    for k,u in zip(('battery','pcb'),markers(pose)):
        g[k]=u
        np.testing.assert_allclose(grid(g,u)@xyz,u+OFS,atol=1.e-9)
    rec=dict(level=level,root=root,pose=pose,grid=size,cells=len(elem),vertices=len(xyz),
        tb=hasharray(table),surface=[hasharray(x) for x in fields],mass_mg=mass.sum(),cm=mass@xyz/mass.sum(),
        volume=phases,shifts=[d,bh,ch,*shift],tail=int(tail.sum()),lattice=sha(lattice),
        gap=geo['min_gap'],lost=miss.sum()*h.prod())
    return g,rec
def assemble(g,a,end_ms,solver='hnlin',dt_ms=1):
    assert a['radius']==25 and a['Br']==1.22 and a['rotation']=='CW +Z view'
    src=form.template(form.spec(),solver)
    eq=form.equations(form.spec())
    eq['cy10']=f"t/{a['T']/1000:.3f}[s]"
    if a['boot']=='R':
        eq['ph18']='2*pi*cy10'
        for k in ('ms180','ms181'):
            eq[k]='(min(1,max(0,cy10-2))^2*(3-2*min(1,max(0,cy10-2))))*('+eq[k]+')'
    for i,(v,u) in enumerate(zip('xyz','uvw')):
        q=[a['x'],-a['h'],a['z']][i]*.001
        eq[f'rr18{i}']=f'{v}/1[m]+{u}-({q:.17g})'
    src=form.replaceonce(src,form.java_vars(form.equations(form.spec())),form.java_vars(eq))
    if list(g['size'])==list(L):
        for u,v in [('*64/102','*32/102'),('*16/26','*10/26'),('(i14*12+j14)*16+k14','(i14*12+j14)*10+k14')]:
            src=form.replaceonce(src,u,v)
        h=g['step']*.001
        for (i,j),term in zip([(0,1),(0,2),(1,2)],['2.6562500000000002e-06','2.5898437499999998e-06','2.7083333333333334e-06']):
            assert src.count(term)==3
            src=src.replace(term,format(h[i]*h[j]/4,'.17g'))
        assert src.count('1130874.6335810211')==9
        src=src.replace('1130874.6335810211',format(48*.75/(h@h),'.17g'))
    s=form.convert(src,'mixed')
    for tag in ('PROBE_TABLE','PROBE_SOLVER','EXPORT'):s=s.replace('// '+tag,'')
    tb=g['tb'];x=g['x']*.001;e=g['e']
    words=[str(len(x)),str(len(e)),str(len(tb)),f'{dt_ms/1000:.5f}',f'{end_ms/1000:.3f}']
    words.extend('%.17g'%v for v in x.ravel());words.extend(str(int(v)) for v in e.ravel())
    words.extend('%.17g'%v for v in g['axis']);words.append(str(tb.shape[1]))
    words.extend('%.17g'%v for v in np.r_[1000*g['rho'],g['M'].ravel(),g['theta'],tb.ravel()])
    data=' '.join(words)
    s=form.replaceonce(s,'// INPUT','\n'.join('s.append("'+data[k:k+24000]+'");' for k in range(0,len(data),24000)))
    assert 'range(0,0.001,' in s and 't/0.060[s]' in s and 'body18' in s
    return s.encode('ascii')
if __name__=='__main__':
    for level in 'LH':
        p,a,v=init();g,meta=meshdata('A',level,p,a)
        print(level,len(g['e']),meta['volume'],meta['mass_mg'],meta['cm'],len(assemble(g,placement(65),600)))
