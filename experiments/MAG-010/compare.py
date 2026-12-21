"""Phase matched comparisons. Frozen original windows are also reported on other shapes."""
from lab import *
from bearing import bearing
from fem import build
from boundary import refskin,skin
from implicit_reference import package
from contact_audit import transfer
import csv

def csvout(filename,rows):
    with (OUT/filename).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)

def describe(x):
    a=profile(x)
    steps=np.diff(x[160::40])
    changed=np.flatnonzero(np.sign(a)!=np.roll(np.sign(a),1))
    return dict(J=steps.mean(),steps=steps,contribution=sections(x),quarters=a.reshape(4,10).sum(1),
                extrema=changed,peak_up=a.argmax(),peak_down=a.argmin(),profile=a,
                forward=a.clip(0).sum(),retreat=a.clip(max=0).sum(),
                spread=np.ptp(steps),x_rel=x[160:]-x[160])

def hard_y(tag):
    name=tag.split('_')[0];g=SEEDS[name];q=params(tag)
    ref,_,f=refskin(name,.2)
    v=skin(g,ref[f==0],q['body'])
    v=v[package(v,g,q['pose'])[1]<0]
    d=track(tag)
    A=transfer(d['nodes'],v)
    y=v[:,1,None]+d['offset'][1]+.001*(A@d['displacement'][80:,:,1].astype(float).T)
    return y.min(0)

def support_info(total,left,moment,mg,heights):
    weight=.00981*mg
    ratio=total/weight
    fraction=left/np.maximum(total,1.e-9)
    # Compare dominant side, not individual force points on incompatible meshes.
    mode=np.where(ratio<.01,0,np.where(fraction>.5,-1,1))
    avg=total[:-1].reshape(4,F).mean(0)
    avgL=left[:-1].reshape(4,F).mean(0)
    modes=np.where(avg<.01*weight,0,np.where(avgL>.5*avg,-1,1))
    return dict(support=ratio,left_share=fraction,center_x=moment/np.maximum(total,1.e-9),
        mode=mode,mean_mode=modes,switches=np.flatnonzero(modes!=np.roll(modes,1)),
        no_support=np.mean(mode==0),support_mean=ratio[:-1].mean(),min_y=heights,
        penetration=max(0,-min(heights)))

def native(tag):
    x=xcm(tag)
    r=describe(x)
    b=bearing(tag);z=b['time']
    r.update(support_info(z[:,0],z[:,1],z[:,2],b['mass'],hard_y(tag)))
    return r

def balance(tag):
    name=tag.split('_')[0]
    m=Grid(name).design(params(tag))
    q=m.q
    ref,_,kind=refskin(name,.2)
    v=skin(m.g,ref[kind==0],q['body'])
    bottom=v[package(v,m.g,q['pose'])[1]<0,1].min()+m.offset[1]
    center=track(tag)['cm'][0]
    rel=m.x0-center
    case=m.R0[0]-center
    second=(rel.T*m.mass)@rel+m.mb*np.outer(case,case)
    I=np.eye(3)*np.trace(second)-second+m.Q@np.diag(m.Is)@m.Q.T
    signed=61.9e-6*np.array(m.info()['volume_mm3'][1:3])*[1,-1]
    _,_,_,_,info=build(tag)
    return dict(standard=dict(mg=m.total,cm_mm=center,inertia_mg_mm2=I,initial_ground_mm=bottom,
                moment_Am2=signed,bay_inertia_mg_mm2=m.Is,offset=m.offset),
                COMSOL=info,relative_inertia_diag=np.diag(info['full_inertia_mg_mm2'])/np.diag(I)-1)

def fem_result(label):
    rec=read(OUT/'fem'/f'{label}.json')
    x,el,ids,face,info=build(rec['tag'])
    with np.load(OUT/'fem'/f'{label}.npz') as d:
        r=describe(d['cm'][:,0])
        raw=d['raw'][160:]
        ix=np.unique(face)
        ht=(x[ix,1]+d['displacement'][160:,ix,1]*.001).min(1)
        r.update(support_info(1e3*raw[:,10],1e3*raw[:,11],1e6*raw[:,12],rec['mg'],ht))
        # Best rigid fit to all package nodes, using quantized output (micrometres).
        j=np.unique(el[ids==4])
        ref=x[j]-x[j].mean(0)
        moved=x[j]+.001*d['displacement'][:,j,:]
        moved-=moved.mean(axis=1,keepdims=True)
        u,_,vh=np.linalg.svd(ref.T@moved)
        rot=u@vh
        assert np.min(np.linalg.det(rot))>.99999
        residual=np.linalg.norm(moved-ref@rot,axis=2)
        r.update(bay_nodes=len(j),bay_peak_mm=residual.max(),
                 bay_rms_max_mm=np.sqrt(np.mean(residual**2,axis=1)).max())
    return r

def delta(a,b):
    return dict(direction=bool(a['J']*b['J']>0),signed_difference=b['J']-a['J'],
        abs_error=abs(b['J']-a['J']),same_phase_rmse=np.sqrt(np.mean((a['x_rel']-b['x_rel'])**2)),
        profile_correlation=np.corrcoef(a['profile'],b['profile'])[0,1],
        velocity_sign_match=np.mean(a['profile']*b['profile']>0),
        load_side_match=np.mean(a['mode']==b['mode']) if 'mode' in a and 'mode' in b else None)

def main():
    out=OUT/'fem'
    motions={};tests={};rows=[]
    for t in ('U0_0','U0_3'):
        motions[t]=native(t)
        motions[t+'_dense']=describe(xcm(t+'_dense'))
        tests[t+'_dense']=delta(motions[t],motions[t+'_dense'])
        for label in [t,t+'_half']:
            rec=out/(label+'.json')
            if rec.exists() and read(rec)['state']=='completed':
                q=motions['FEM_'+label]=fem_result(label)
                tests[label]=delta(motions[t],q)
                print(label, q['J'],q['steps'],q['contribution'],q['penetration'],tests[label])
    for tag,m in motions.items():
        rows.append(dict(tag=tag,J=m['J'],**{'cycle_'+str(i+5):s for i,s in enumerate(m['steps'])},
                         forward_phase=m['contribution'][0],return_phase=m['contribution'][1],peak_positive_bin=m['peak_up'],
                         peak_negative_bin=m['peak_down'],penetration_mm=m.get('penetration',''),
                         bearing_switches=' '.join(map(str,m.get('switches',[]))),mean_support=m.get('support_mean','')))
    csvout('solver.csv',rows)
    gains={}
    for k,start,end in [('standard','U0_0','U0_3'),('dense','U0_0_dense','U0_3_dense'),
                        ('COMSOL','FEM_U0_0','FEM_U0_3')]:
        if end in motions and start in motions:gains[k]=motions[end]['J']-motions[start]['J']
    for k in ['FEM_U0_0','FEM_U0_3']:
        if k+'_half' in motions:tests['dt_repeat']=delta(motions[k],motions[k+'_half'])
    put(OUT/'comparison.json',dict(motions=motions,checks=tests,gains=gains,
        input_balance={t:balance(t) for t in ('U0_0','U0_3')}))
    print('gains',gains)
if __name__=='__main__':main()
