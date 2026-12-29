"""Numerical checks of the spatial field, energy gradients and generated equation strings."""
import math, tempfile, sys
from sphere import *
from build import spec,equations,force_eq,build,geometry
from audit_run import metrics
from timing import *
def close(a,b,atol=1.e-11,rtol=1.e-9):
    np.testing.assert_allclose(a,b,rtol=rtol,atol=atol)
def run():
    m=b1();g,ref=geometry()
    close(m['vol_mm3'].sum(0)[:2],ref['volume'][1:3],1e-6)
    close(m['cm_mm'],[47.223121678035646,8.485131508414346,-.00024655366593])
    close(C,6.354166666666667e-6)
    b=field(np.array([QX,0,0])*.001,rotor(np.array([0,np.pi/2])))[0]
    close(b,np.array([[1,0,0],[0,2,0]])*(BR/3)*(25/95)**3)
    close(drive(np.array([0.,.3,.45,1.20])),np.tile([0,1,0],(4,1)))
    close(drive(.3375),[1,0,0]);close(drive(.375),[0,-1,0])
    assert (START,LATE,LAST,NFRAMES,NSTEPS)==(300,600,1200,1201,1200)
    for cfg in [dict(spec(),x=float(m['cm_mm'][0])),dict(spec(),h=90.),dict(spec(),phase=140),dict(spec(),profile='uniform')]:
        try:equations(cfg)
        except ValueError:pass
        else:raise AssertionError('fixture changed')
    F=np.array([[1.06,.15,.01],[.09,1.,-.2],[-.02,.05,.92]])
    M=np.array([82000.,33000.,0.]);axis=np.array([.12,.96,.18])
    chi=1000.
    def W(p,A,u):
        B,_=field(p,u)
        n=A@axis;n/=np.linalg.norm(n)
        return -B@(A@M)+.5*chi*(n@B)**2
    rng=np.random.default_rng(17)
    maxg=maxf=maxp=0.
    for k in range(36):
        x=rng.uniform([.005,.001,-.02],[.09,.016,.018])
        phase=rng.random()*6.28
        u=rotor(phase)
        B,G=field(x,u);close(G,G.T);close(np.trace(G),0)
        h=1e-7
        fd=np.stack([(field(x+e*h,u)[0]-field(x-e*h,u)[0])/(2*h) for e in np.eye(3)],1)
        maxg=max(maxg,np.max(abs(fd-G)));close(fd,G,2.e-9)
        n=F@axis;L=np.linalg.norm(n);n/=L
        f=G.T@(F@M-chi*(B@n)*n)
        approx=-np.array([(W(x+e*h,F,u)-W(x-e*h,F,u))/(2*h) for e in np.eye(3)])
        maxf=max(maxf,np.max(abs(f-approx)));close(f,approx,3e-5)
        P=-np.outer(B,M)+chi*(B@n)/L*np.outer(B-n*(B@n),axis)
        dF=rng.normal(size=(3,3));dF/=np.linalg.norm(dF)
        fdP=(W(x,F+h*dF,u)-W(x,F-h*dF,u))/(2*h)
        maxp=max(maxp,abs(fdP-(P*dF).sum()));close(fdP,(P*dF).sum(),2e-5)
        # Evaluate only internal, generated scalar expressions; no input strings.
        cfg=spec()
        t=k*.034
        data=dict(zip('xyz',x-.001))
        data.update(dict(u=.001,v=.001,w=.001,pi=np.pi,t=t,
                         max=max,sin=np.sin,cos=np.cos,sqrt=np.sqrt,mx18=M[0],my18=M[1]))
        def fill(eq):
            for k,v in eq.items():
                data[k]=eval(v.replace('^','**').replace('/1[m]','').replace('[s]',''),{'__builtins__':{}},data)
        fill(equations(cfg))
        B,G=field(x,drive(t),source())
        close(B,[data['field'+str(i)] for i in range(3)])
        close(G,[[data[f'gb18{i}{j}'] for j in range(3)] for i in range(3)])
        data.update(nb10=n@B,chi10=chi,len10=L)
        for i in range(3):
            data['ba15'+str(i)]=(F@axis)[i]
            for j in range(3):data[f'ff{i}{j}']=F[i,j]
        fill(force_eq());close(G.T@(F@M-chi*(B@n)*n),[data['body18'+str(j)] for j in range(3)],1e-8)
    s=static_b1()
    close(s['force_basis'],s['core_force_basis'].sum(1))
    close(evaluate(s,np.array([0,np.pi]))['F'].sum(0),np.zeros(3))
    from verify_points import sample
    for a in (.0,.3,.36,.41,.58,.9):
        mag,per=sample(g,np.zeros_like(g['x']),a,spec(),True)
        moment=drive(a)
        vals=evaluate(s,np.arctan2(moment[1],-moment[0]))
        close(mag[:3],vals['F']*np.linalg.norm(moment))
        close(per,vals['F_core']*np.linalg.norm(moment))
        close(mag[3:6],vals['F_bat']*np.linalg.norm(moment)**2)
        close(mag[6:].reshape(2,3),vals['B']*np.linalg.norm(moment)*m['vol_mm3'][:,:2].sum(0)[:,None]*1e-9)
    # Uniform-acceleration check: the upward magnetic force removes 30% of weight.
    t=np.zeros((NFRAMES,22));t[:,1]=.02;t[:,7]=.7*.02*9.81;t[:,16:18]=1.
    mag=np.zeros((NFRAMES,14));mag[:,2]=.3*.02*9.81
    close(metrics(t,mag)[0]['balance_error'],0)
    t[:,0]=SAMPLE_MS/1000*np.arange(NFRAMES)
    t[:,2]=.02*(.001*np.arange(NFRAMES)+.0001*np.arange(NFRAMES)**2)
    score=metrics(t,mag)[0]
    close(score['S6_mm'],(t[-1,2]-t[START,2])*1000/.02)
    close(sum(score['cycles_mm']),score['S6_mm'])
    t[:,15]=.02*9.81*.6*.1*(np.arange(NFRAMES)>=LAST)
    close(metrics(t,mag)[0]['predicted_support_over_weight'],.8)
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)/'parked';build(out,spec())
        j=(out/'Robot17.java').read_text('ascii')
        assert '// INPUT' not in j and j.count('{')==j.count('}') and 'String[] vel=' in j
        assert 'mag18' in j and j.index('weak[i]+="-body18')<j.index('for(String name:u)weak[i]')
        assert 't/0.150[s]' in j and 'range(0,0.001,' in j and '0.001 1.200 ' in j
        assert 't/0.060[s]' in j and 'env10' not in j
        from build import validate_lattice
        shifted={**g,'x':g['x']+[.1,0,0]}
        try:validate_lattice(shifted)
        except (AssertionError,ValueError):pass
        else:raise AssertionError('mesh was recentered')
    print('PASS: field, G, source polarity, loading, combined virtual work, force balance, Java text generation.')
    print('Max abs errors: G %.3g T/m, f %.3g N/m3, directional P %.3g Pa'%(maxg,maxf,maxp))
    print('No COMSOL solve in this test.')
if __name__=='__main__':run()
