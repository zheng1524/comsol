"""Read only archived COMSOL nodes. Retain the exact 5 ms integer samples for replay."""
from motion19 import (JOB,TMP,INDEX,TRACE,PLAN,HERE,trajectory,sha,read,put,load,
                      pack,obs,mesh,design,hasharray,np,ROT)
import sys
from pathlib import Path
A=HERE/'animation'
S=A/'samples'
STEP=5
CASES='H0 HA HB G1p W1 TA TB TS Mdiff Mpair P02 P04 P06'.split()
def extract(n):
    t,T,m=trajectory(n)
    w=JOB/n
    src=read(INDEX/(n+'.json'))
    assert sha(w/'batch.log')==m['timing']['log_sha']
    assert sha(w/'input.npz')==src['mesh_sha']
    ts=np.arange(2*T,int(src['spec']['end_ms'])+1,STEP)
    assert ts[-1]==int(t['ms'][-1]) and T%STEP==0
    g=load(w/'input.npz')
    with np.load(w/'motion.npz') as raw:
        u=raw['u'][ts]
        assert u.dtype==np.int32
        np.testing.assert_allclose(raw['cm'][ts],np.stack([t[k][::STEP] for k in 'XYZ'],1),rtol=0,atol=1.e-8)
    # Bind each individual frame to the actual archived COMSOL log.
    index=0
    with (w/'batch.log').open('rb') as inp:
        for row in inp:
            if not row.startswith(b'M17 NODE '):continue
            key,vals=row[9:].split(None,1)
            if index<len(ts) and int(key)==ts[index]:
                vec=np.fromstring(vals,sep=' ',dtype=np.float64)
                np.testing.assert_array_equal(vec,u[index]);index+=1
    assert index==len(ts)
    pack(S/(n+'.npz'),t_ms=ts,u=u,**{k:g[k] for k in ['x','mass','size','step','ids','battery','pcb']})
    q=read(INDEX/(n+'.json'))
    return dict(file_sha=sha(S/(n+'.npz')),trace_sha=m['trace_sha'],mesh_sha=q['mesh_sha'],
                log_sha=m['timing']['log_sha'],shape=q['spec']['hashes'],frames=len(ts),start=ts[0],end=ts[-1])
def data(n):
    m=read(A/'samples.json')['cases'][n];f=S/(n+'.npz')
    src=read(INDEX/(n+'.json'))
    assert sha(f)==m['file_sha'] and m['shape']==src['spec']['hashes'] and m['mesh_sha']==src['mesh_sha']
    t,T,r=trajectory(n)
    assert r['timing']['log_sha']==m['log_sha'] and r['trace_sha']==m['trace_sha']
    g=load(f)
    np.testing.assert_array_equal(g['t_ms'],t['ms'][::STEP])
    u=g['u'].reshape(len(g['t_ms']),3,-1).transpose(0,2,1)*1.e-6
    pos=g['x']+u
    cm=np.stack([t[k] for k in 'XYZ'],1)
    np.testing.assert_allclose(g['mass']/g['mass'].sum()@pos,cm[::STEP],atol=1.01e-6,rtol=0)
    R=obs.fit(g,g['pcb'],u)[0]
    np.testing.assert_allclose(np.rad2deg(np.arctan2(R[:,2,0],R[:,0,0])),t['yaw'][::STEP],atol=1.e-6)
    np.testing.assert_allclose(R[:,1,1],t['up'][::STEP],atol=1.e-7)
    return g,pos@ROT.T,cm@ROT.T,R[:,:,0]@ROT.T,t,T
def surfaces(n,g):
    from art18 import surface
    _,a=design(read(PLAN/(n+'.json')))
    assert [hasharray(f) for f in a]==read(INDEX/(n+'.json'))['spec']['hashes']
    out=[]
    for f in a:
        tri=surface(f)
        pts,ix=np.unique(tri.reshape(-1,3).round(8),axis=0,return_inverse=True)
        out.append((mesh.grid(g,pts),ix.reshape(-1,3).astype('i4')))
    return out
if __name__=='__main__':
    if '--extract' in sys.argv:
        assert not (A/'samples.json').exists()
        acc={}
        for n in CASES:
            acc[n]=extract(n)
            print('extracted',n,acc[n]['frames'],flush=True)
        put(A/'samples.json',dict(step_ms=STEP,unit_mm=1e-6,source_axes='X,Z,-Y',cases=acc))
    for n in CASES:
        g,pos,cm,f,t,T=data(n)
        print('checked',n,len(pos),flush=True)
