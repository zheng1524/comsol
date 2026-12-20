"""Read-only native evidence check. Creates supplementary files, never starts COMSOL."""
import os, sys, re
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from native import HOME,OUT,LOC,read,entries,sha,digest,hashobj,put,Exclusive,ZipFile
from audit import table
from tables import csvfile

def steps_from_log(log):
    # COMSOL right-aligns step numbers in four columns. No leading space at 1000.
    rx=re.compile(rb'^\s*(\d+)\s+(\S+)\s+(\S+)\s+')
    sequence=[]
    data=[]
    with log.open('rb') as stream:
        for line in stream:
            if line.startswith(b'V4 DATA '):
                data.append(np.fromstring(line[8:],sep=' '))
            elif m:=rx.match(line):
                try: sequence.append([int(m[1]),float(m[2]),float(m[3])])
                except ValueError: pass
    return np.array(sequence),np.asarray(data)
def independent_width(x,z):
    u=np.minimum(x,24.-x)/24.
    a=u-.25
    p=np.where(u<.25,1.+u*u*(-24.+112./3*u),1/12+a*(-5+a*(4+16*a)))
    return 4.5+.4*z*(p-.125)/.875
def basis(x):
    return np.stack([x*(x-1)/2,1-x*x,x*(x+1)/2],axis=-1)
def q2_check(archive,row,field):
    # Integrate the tensor basis directly over the four exported corner coordinates.
    # All lengths here are mm, density is mg/mm³. No call to the original mesher.
    ids=archive['id']
    lookup=archive['ids9']
    X=archive['nodes']
    spec=row['spec'];d=spec['design']
    ga,w=np.polynomial.legendre.leggauss(6)
    powers=basis(ga)
    xy=X[lookup[:,[0,2,6,8]]]
    L=(xy[:,1]-xy[:,0])/2
    H=(xy[:,2]-xy[:,0])/2
    mix=(xy[:,3]-xy[:,1]-xy[:,2]+xy[:,0])/4
    W=np.zeros(len(X))
    groups=np.zeros((3+d['k'],3))
    for j,y in enumerate(ga):
        for i,x in enumerate(ga):
            at=xy[:,0]+(x+1)*L+(y+1)*H+(x+1)*(y+1)*mix
            dx=L+(y+1)*mix;dy=H+(x+1)*mix
            area=(dx[:,0]*dy[:,1]-dx[:,1]*dy[:,0])*w[i]*w[j]
            assert area.min()>0
            thick=independent_width(at[:,0],d['z'][2]) if not spec['strip'] else 3.
            piece=np.where(ids>1,3.,0.)
            mg=area*((thick-piece)*1.07+piece*np.array([0,1.07,2.35,1.8,2.5,2.5,2.5])[ids])
            np.add.at(W,lookup,mg[:,None]*np.outer(powers[j],powers[i]).ravel())
            moments=np.column_stack([area,area*at[:,0],area*at[:,1]])
            groups[0]+=(thick-piece)@moments
            np.add.at(groups,ids-1,piece[:,None]*moments)
    ref=np.array(row['readback']['volume'])
    assert np.max(abs(groups[:,0]-ref))<.0001
    mask=ref>0
    centers=groups[mask,1:]/groups[mask,:1]
    assert np.max(abs(centers-np.array(row['readback']['centroids'])[mask]))<1e-5
    a=np.radians(np.array(d['n'])*15)
    mo=61900e-9*groups[3:,:1]*np.c_[np.cos(a),np.sin(a)]
    assert np.max(abs(mo-row['readback']['mag']))<1e-13
    cm=(W@X+np.einsum('i,tij->tj',W,field[:,:,:2]))/W.sum()
    return cm,W
def quadrature_contact(fld,ar,r):
    # Additional integration over the Q2 ground trace, independent of the COMSOL
    # numerical feature's internal quadrature. Diagnostic only, not a changed score.
    nx=r['nx']; ix=np.arange(2*nx+1)
    ids=np.c_[ix[:-1:2],ix[1::2],ix[2::2]]
    p=ar['nodes'][ids]
    bottom=fld[:,ids]
    spec=r['spec'];mu=spec['mu'];z=spec['design']['z'][2]
    x,w=np.polynomial.legendre.leggauss(8)
    F=np.zeros((len(fld),3))
    for s,weight in zip(x,w):
        N=basis(s)
        point=N@p
        v=np.einsum('i,tnij->tnj',N,bottom)
        metric=np.linalg.norm(np.array([s-.5,-2*s,s+.5])@p,axis=1)
        strip=1e-6*metric*independent_width(point[:,0],z)*weight
        depth=np.maximum(0,-1e-3*(point[:,1]+v[:,:,1]))
        pressure=2e7*depth**2/(depth+1e-6)
        vx=v[:,:,2]*1e-3
        traction=-mu*pressure*np.tanh(vx/.0005)
        assert (pressure>=0).all() and (traction*vx<=1e-16).all()
        F+=np.c_[traction@strip,pressure@strip,(traction*vx)@strip]
    return F
def verify_case(row,d,results,corrected,cycles):
    spec=row['spec'];name=row['slot_id'];tag=row['attempt_id']
    assert digest(d/'job.dat')==row['input_sha']
    assert digest(d/'Core.java')==row['generated'] and digest(d/'Core.class')==row['class_sha']
    seq,raw=steps_from_log(d/'batch.log')
    count=round(spec['end']/spec['dt'])
    # All 11 half-step logs take one final internal step beyond the last stored frame.
    assert seq.shape==(count+int(name.endswith('-half')),3),(name,seq.shape,count)
    assert np.array_equal(seq[:,0],np.arange(1,len(seq)+1))
    assert abs(seq[count-1,1]-spec['end'])<1e-9 and raw[-1,0]<=spec['end']+1e-10
    assert np.allclose(seq[:,1],seq[:,0]*spec['dt'],atol=1e-10,rtol=0)
    assert np.allclose(seq[:,2],spec['dt'],atol=1e-12,rtol=0)
    assert all(int(re.search(r'\d+',s).group())==row['dof'] for s in row['dof_output']) and row['dof_output']
    path=OUT/'traces'/row['trace']
    assert digest(path)==row['trace_sha']
    with np.load(path) as ar:
        assert np.array_equal(ar['integrals'],raw)
        assert np.array_equal(seq[:len(ar['steps'])],ar['steps'])
        if len(ar['steps'])!=len(seq):
            assert name.endswith('-half') and len(ar['steps'])==999
            corrected[tag]=seq
        fld=ar['field']
        cm,W=q2_check(ar,row,fld)
        err_cm=np.linalg.norm(cm-ar['cm'],axis=1).max()
        assert err_cm<1e-5
        assert np.max(abs(W.sum()*1e-6-raw[:,1]))<1e-9
        assert np.allclose(raw[:,0],np.arange(len(raw))*spec['output'],rtol=0,atol=1e-10)
        report=dict(slot_id=name,attempt_id=tag,frames=len(cm),parsed_original=row['internal_steps'],
                    verified_steps=len(seq),through_output=count,last_solver_s=seq[-1,1],last_export_s=raw[-1,0],
                    dt_ms=min(seq[:,2])*1000,max_ms=max(seq[:,2])*1000,
                    reduction=int(np.sum(seq[:,2]<spec['dt']*.99999)),dof=row['dof'],
                    cells=len(ar['id']),nx=row['nx'],ny=row['ny'],cm_err_mm=err_cm,mass_mg=W.sum(),
                    vol_error=row['readback']['volume_rel'],centroid_error_mm=row['readback']['center_mm'],
                    moment_error=row['readback']['vector_rel'])
        if spec['strip']:
            assert np.isclose(raw[0,7],5.9424e-7,rtol=1e-5,atol=1e-15)
            assert abs(np.polyfit(raw[5:31,0],raw[5:31,6],1)[0]/5.9424e-7-1)<=.01
            results.append(report)
            return
        assert len(cm)==481 and len(fld)==481 and row['state']=='ok'
        diag=OUT/'traces'/row['diag']
        assert digest(diag)==row['diag_sha']
        xy=ar['points'].reshape(row['ny']+1,row['nx']+1,2)
        report.update(dx_bottom_max_mm=np.diff(xy[0,:,0]).max(),
                      hrow_mm=np.linalg.norm(np.diff(xy,axis=1),axis=2).max(),
                      hcol_mm=np.linalg.norm(np.diff(xy,axis=0),axis=2).max(),
                      bands='2/3/2/3/2' if spec['fine'] else '1/2/1/2/1')
        s=np.diff(cm[240::60,0]);diff=np.diff(cm[240:,0])
        assert np.max(abs(s-row['cycles']))<1e-6
        assert abs(s.mean()-row['S'])<1e-7
        assert np.max(abs(np.array([sum(diff[diff>0]),-sum(diff[diff<0])])/4-[row['P'],row['R']]))<1e-6
        assert abs(row['P']-row['R']-row['S'])<1e-12
        assert bool(min(s)>0 and s.mean()>.05 and np.ptp(s)<=max(.08,.35*abs(s.mean())))==row['stable']
        f=quadrature_contact(fld,ar,row)
        t=raw[:,0]; weight=raw[0,1]*9.81
        vel=np.einsum('i,tij->tj',W,fld[:,:,2:])*1e-9
        ref=np.c_[raw[:,-5],raw[:,-7]+raw[:,-6],raw[:,-4]]
        assert np.min(raw[:,[-7,-6]])>=-1e-15 and np.max(ref[:,2])<1e-10
        def balance(force,momentum):
            imp=np.trapezoid(force[240:,:2],t[240:],axis=0)
            return (imp-[0,weight*.48]+momentum[240]-momentum[-1])/(weight*.48)
        residual=balance(ref,raw[:,4:6])
        check=balance(f,vel)
        assert np.max(abs(residual-row['impulse_error']))<1e-9
        assert max(abs(residual))<=.05
        work=np.trapezoid(ref[240:,2],t[240:])
        assert work<=1e-12 and abs(work-row['work'])<1e-15
        assert row['penetration']<=.05 and row['Jmin']>.2 and row['stretch']<=1.8 and row['module_strain']<=.02
        assert row['crossing']==row['unsupported']==False
        report.update(S=row['S'],S_nodes=s.mean(),S_error=abs(row['S']-s.mean()),
            P=row['P'],R=row['R'],J_min=row['Jmin'],dev_J_max=row['Jdev_q50_q95_q99_max'][-1],
            stretch_max=row['stretch'],load_strain=row['module_strain'],penetration_mm=row['penetration'],
            Fx_res=residual[0],Fy_res=residual[1],Q8_Fx_res=check[0],Q8_Fy_res=check[1],work_J=work)
        with np.load(diag) as v:
            for j in range(4):
                sl=slice(240+60*j,301+60*j)
                F=raw[sl,-7:];ut=t[sl]
                Fn=F[:,0]+F[:,1]
                cycles.append(dict(slot_id=name,cycle=j+5,S=row['cycles'][j],S_nodes=s[j],
                    left_Ns=np.trapezoid(F[:,0],ut),right_Ns=np.trapezoid(F[:,1],ut),
                    mean_slip_mm_s=1e3*np.trapezoid(F[:,5],ut)/np.trapezoid(Fn,ut),
                    work_J=np.trapezoid(F[:,3],ut),arch_max_mm=v['arch'][sl].max(),
                    curvature_peak_per_mm=abs(v['curvature'][sl]).max(),
                    curvature_at_X_mm=v['peak_x'][sl][np.argmax(abs(v['curvature'][sl]).max(axis=1))]))
        if name=='CTRL-P2':
            assert max(abs(np.diff(cm[120::60,0])))<1e-4 and abs(np.trapezoid(ref[240:,1],t[240:])/(weight*.48)-1)<.02
        if name=='CTRL-P3':
            assert np.ptp(cm[:,0])<1e-5 and max(abs(ref[:,0]))==0
            assert np.allclose(np.array(row['readback']['mag'])[:,0]*1e-4,[2.9712e-7,-2.9712e-7],atol=1e-14)
        results.append(report)
def main():
    rows=entries();tab=table()
    assert [__import__('json').loads(s) for s in (OUT/'ledger.jsonl').read_text('utf-8').splitlines()]==rows
    for f,v in read(OUT/'review_lock.json').items():assert digest(OUT/f)==v
    for f,v in read(OUT/'protocol.json')['sources'].items():assert digest(HOME/f)==v
    assert all(r['state']!='started' for r in rows)
    assert len(rows)==104 and len(tab)==99 and sum(r['forward'] for r in rows)==100
    assert tab['CTRL-P4']['input_sha']==tab['B3-A']['input_sha']
    assert tab['CTRL-P4']['trace_sha']==tab['B3-A']['trace_sha']
    assert tab['CTRL-P4']['attempt_id']!=tab['B3-A']['attempt_id']
    assert sum(r.get('recovery',False) for r in rows)==1
    assert rows[2]['input_sha']==rows[4]['input_sha'] and rows[2]['frames']==0
    corrected={};results=[];cycles=[];models=[]
    for i,r in enumerate(rows):
        d=LOC/r['attempt_id']
        assert r['receipt_sha']==hashobj({k:v for k,v in r.items() if k!='receipt_sha'})
        for kind in ('compile','dry','run'):
            if kind in r:assert digest(HOME/r[kind]['log'])==r[kind]['log_sha']
        for name,props in r.get('models',{}).items():
            assert digest(d/name)==props['sha'] and (d/name).stat().st_size==props['size']
            models.append(dict(attempt_id=d.name,state=r['state'],file=(d/name).relative_to(HOME).as_posix(),**props))
        if r['slot_id']=='READ-MPH':
            for file in [HOME/r['original'],d/'read.mph']:
                with ZipFile(file) as archive:
                    blocks={key:sha(archive.read(key)) for key in archive.namelist() if key.startswith('solution') and key.endswith('.mphbin')}
                    assert blocks==r['blocks'] and len(blocks)>0
        if r['state']=='ok':verify_case(r,d,results,corrected,cycles)
        if i%10==9:print('checked',i+1,flush=True)
    assert len(corrected)==11 and len(results)==99 and len(cycles)==392
    csvfile('independent.csv',results);csvfile('cycles.csv',cycles);csvfile('models.csv',models)
    np.savez_compressed(OUT/'step_corrections.npz',**corrected)
    print('PASS',len(results),'solved',len(models),'local models',len(corrected),'step corrections')
    for key in ('S_error','cm_err_mm','Q8_Fx_res','Q8_Fy_res'):
        peak=max(results[1:],key=lambda r:abs(r[key]))
        print(key,peak[key],peak['slot_id'])
if __name__=='__main__':
    with Exclusive():main()
