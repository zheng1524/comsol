"""Offline static response, common fixture, same world coordinates, no locomotion prediction."""
from pathlib import Path
import argparse,csv
import numpy as np
from build import geometry,build,require_fixed,spec
from timing import rig_id, QX,QY,QZ
from sphere import field,rotor,source
from verify_points import basis
def compare(g,ref):
    N,_,h=basis()
    positions=np.einsum('eia,qi->eqa',g['x'][g['e']],N).reshape(-1,3)*.001
    dv=g['gauss'].reshape(-1,10)[:,1:3]*h.prod()/8*1.e-9
    cm=g['mass']@g['x']/g['mass'].sum()
    M=np.pad(g['M'],((0,0),(0,1)))
    B,G=field(positions[None,:,:],rotor(np.array([0,np.pi/2]))[:,None,:],source())
    mag=dv@M
    f=np.einsum('tnij,ni->tnj',G,mag)
    direct=np.cross(mag,B)[:,:,2].sum(1)*1e3
    gradient=np.cross(positions-cm*.001,f)[:,:,2].sum(1)*1e3
    meanB=np.einsum('tni,nk->tki',B,dv)/dv.sum(0)[None,:,None]
    b=np.linalg.norm(meanB,axis=(0,2))*1e3/np.sqrt(2)
    f_pct=100*f.sum(1)/(g['mass'].sum()*1.e-6*9.81)
    td,tg=map(np.linalg.norm,(direct,gradient))
    return dict(design=ref.get('id','B1'),fixture_id=rig_id(),sphere_x_mm=QX,sphere_y_mm=QY,
         sphere_z_mm=QZ,cm_x_mm=cm[0],cm_z_mm=cm[2],theta1_deg=ref['angles_deg'][0],theta2_deg=ref['angles_deg'][1],
         B1_rms_mT=b[0],B2_rms_mT=b[1],Fx0_pct_mg=f_pct[1,0],Fy0_pct_mg=f_pct[1,1],
         direct_amp_mNm=td,grad_amp_mNm=tg,ratio=td/tg if tg>1e-12 else None,
         Fy_amp_pct_mg=np.linalg.norm(f_pct[:,1]))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pair',nargs=2,action='append',metavar=('MESH','RECORD'),help='additional original mapped file pair')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    rows=[compare(*geometry())]
    for pair in a.pair or []:rows.append(compare(*geometry(*pair)))
    with a.out.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print('Static only:',len(rows),'cases on fixture',rig_id())
