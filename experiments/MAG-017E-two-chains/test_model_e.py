"""Synthetic branch tests and actual signature validation. No COMSOL launch."""
from paths_e import *
from model_e import *
from selection_e import choose
import copy
def fake(roll=4.,dx=2.,peak=2.):
    v=copy.deepcopy(metrics('B0'));v.update(D=dx/6,S6_mm=dx,peak_bw=peak,roll_deg=roll)
    v['name']='synthetic'
    v['raw'].update(tilt=roll/12-1,impact_peak=peak/3-1,net=-1.)
    v['soft'].update(tilt=roll/12-1-.02,impact_peak=peak/3-1-.015,net=-1.)
    bad=[k for k in KEYS if v['raw'][k]>0]
    v.update(active=bad,failed=bad,route='REPAIR_ONLY' if bad else 'CANDIDATE',eligible=not bad)
    return v
def test():
    mdl=dict(indices=list(range(5)),G=np.zeros((1+2*K,5)))
    G=mdl['G'];G[0]=[.01,.012,-.003,.014,-.002]
    G[1,0]=G[1+K,0]=-.21
    ip=1+KEYS.index('impact_peak')
    G[ip,1]=G[ip+K,1]=-.13
    for mode,v in [('advance',fake()),('repair',fake(16.)),('prevention',fake(10.))]:
        line=dict(chain='P' if mode=='advance' else 'S',purpose=mode,focus='tilt',bottom=1.8,radius=1.)
        x,res=direction(v,line,mdl,1.)
        assert res['status']=='proposal' and np.linalg.norm(x)<=1.000001
        if mode!='advance':assert x[0]>.99
        idx=scale(v,line)
        y=values(v);z=y+G@x
        delta=objective(z,mode,idx)-objective(y,mode,idx)
        p=dict(analysis=dict(mode=mode,index=idx,eps=.003 if mode=='advance' else 1.e-5,
                             prediction=delta,protected=True),actual_radius=1.)
        a=fake(roll=v['roll_deg']+12*(G@x)[1],dx=v['S6_mm']+6*(G@x)[0])
        result=mark(v,a,p,line)
        assert result['accepted'] and abs(result['rho']-1)<1e-6,result
        bad=fake(roll=v['roll_deg']+12*(G@x)[1],dx=v['S6_mm']+6*(G@x)[0],peak=3.7)
        assert not mark(v,bad,p,line)['accepted']
        rejected=mark(v,v,p,line)
        assert not rejected['accepted'] and rejected['next_radius']==.5
        print(mode,'PASS independent gate; predicted',delta)
    low=fake(3.,4.,2.85);low['name']='C0'
    high=fake(17.,2.,3.1);high['name']='G0'
    pick=choose([low,high])
    assert pick['P']=='C0' and pick['S']=='G0' and pick['focus']=='tilt'
    a=copy.deepcopy(metrics('B0'));a['name']='synthetic_b'
    b=copy.deepcopy(a);b['name']='synthetic_c'
    b['S6_mm']-=1.;b['raw']['net']+=1.;b['raw']['impact_peak']+=.10
    pick=choose([a,b])
    assert pick['S']==b['name'] and pick['S_mode']=='repair_with_prevention' and pick['focus']=='impact_peak'
    rec=dict(chain='S',joint=True,focus='impact_peak',purpose='repair',bottom=a['S6_mm'],radius=1.)
    j=1+KEYS.index('net')
    G[j]=G[j+K]=-10*G[0]
    x,res=direction(a,rec,mdl,1.)
    assert res['status']=='proposal' and (G@x)[ip]<0 and (G@x)[0]>0
    obs=copy.deepcopy(a)
    for k in ('raw','soft'):
        obs[k]['net']+=(G@x)[j];obs[k]['impact_peak']+=(G@x)[ip]
    obs['S6_mm']+=6*(G@x)[0];obs['D']+=(G@x)[0]
    p=dict(analysis=dict(mode='repair',index=scale(a,rec),eps=1.e-5,prediction=-(G@x)[j],
                            protected=True,prevent_drop=-(G@x)[ip],prevent_error=1.e-5),actual_radius=1.)
    assert mark(a,obs,p,rec)['accepted']
    obs['raw']['impact_peak']=a['raw']['impact_peak']
    assert not mark(a,obs,p,rec)['accepted']
    print('PASS simultaneous performance repair and prevention, including veto')
    print('PASS selection, synthetic cases only.')
if __name__=='__main__':test()
