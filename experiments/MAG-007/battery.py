"""Retrospective field and torque scales, not additional time integrations."""
import numpy as np
from geometry import C, OUT, read, save, decode
from graphics import record, mapped, F
from evaluate import CELL, ALPHA

def analysis(tag):
    r,d,_ = record(tag)
    g = decode(r["z"])
    sl = slice(4*F,None)
    x = d["xy"][sl]
    theta = d["motion"][sl,2]
    e = np.stack([np.cos(theta),np.sin(theta)],1)
    n = e[:,::-1]*[-1,1]
    # Horizontal 10 x 2.5 mm cell, assumed centered in X and Z, 1.2 mm
    # above package center. This point affects ONLY the stray-field estimate.
    center = x[:,-4:].mean(1)+1.2*n
    phi = 2*np.pi*np.arange(len(x))/F
    B = np.array(C["B_mT"])*1.e-3*np.stack([np.cos(phi),np.sin(phi)],1)
    def dot(u,v):
        return np.sum(u*v,axis=1)
    def outer(a,b):
        return a[:,:,None]*b[:,None,:]
    Tnom = ALPHA*dot(e,B)*dot(n,B)
    tri = d["tri"]
    ref = d["x0"][tri]
    grad = np.linalg.inv(ref[:,1:]-ref[:,:1])[:,0,:]
    grad = np.c_[-grad.sum(1),grad]
    ii,weights = mapped(g["cmag"]-[0,g["floor"]],d["x0"],np.vstack([tri[::4],tri[1::4]]))
    G = np.zeros((len(x),2,2))
    stray = np.zeros_like(B)
    distance = []
    for k in range(2):
        # m = integral(F M0) dV, centroid location from the triangulated deformation.
        w = np.bincount(tri.ravel(),(grad*d["mag"][k,:,None]).ravel(),minlength=x.shape[1])
        m = (1-2*k)*1e-9*C["M_A_m"]*np.einsum("n,tni->ti",w,x)
        src = np.einsum("k,tki->ti",weights[k],x[:,ii[k]])
        v = (center-src)*1e-3
        radius = np.linalg.norm(v,axis=1)
        distance.append(radius.min()*1e3)
        u = v/radius[:,None]
        s = dot(m,u)
        stray += 1.e-7*(3*s[:,None]*u-m)/radius[:,None]**3
        G += 3.e-7*(outer(m,u)+outer(u,m)+s[:,None,None]*(np.eye(2)-5*outer(u,u)))/radius[:,None,None]**4
    total = B+stray
    field = np.linalg.norm(total,axis=1)
    grad = np.linalg.svd(G,compute_uv=False)[:,0]
    weight = d["mass"].sum()*1.e-6*C["gravity"]
    vol = np.pi*(CELL["diameter_mm"]/2)**2*CELL["height_mm"]*1e-9
    # Stress tests for unknown effective susceptibility anisotropy and arbitrary remanence.
    # No division by net core torque, which can pass through zero.
    scale = sum(g["volumes"])*1e-9*C["M_A_m"]*max(C["B_mT"])*.001
    sweep = []
    for chi in CELL["sweep_delta_chi"]:
        k = chi*vol/(4e-7*np.pi)
        moment = k*dot(total,e)[:,None]*e
        force = np.linalg.norm(np.einsum("tij,ti->tj",G,moment),axis=1)
        torque = abs(k*dot(total,e)*dot(total,n))
        for mr in CELL["sweep_mr_Am2"]:
            tau = max(torque+mr*field)
            fg = max(force+mr*grad)
            sweep.append(dict(delta_chi=chi,mr_Am2=mr,torque_uNm=tau*1e6,
                              torque_pct=100*tau/scale,internal_mN=fg*1e3,weight_pct=100*fg/weight))
    return dict(tag=tag,nominal_uNm=1e6*max(abs(Tnom)),scale_uNm=scale*1e6,
                min_distance_mm=distance,stray_mT=max(np.linalg.norm(stray,axis=1))*1e3,
                gradient_T_m=max(grad),sensitivity=sweep)

def estimates():
    locks = read(OUT/"locked.json")
    tags = ["U0_H","U0_L"]+[locks[d]["tag"] if d==e else d+"best_"+e for d in "HL" for e in "HL"]
    rows = [analysis(t) for t in tags if not read(OUT/"runs"/(t+".json"))["status"]]
    save(OUT/"battery.json",rows)
    return rows

if __name__=="__main__":
    estimates()
