from common import *
def save_track(path,m,y,**extra):
    # Float64 CM and poses, float32 nodal support. Positions relative to rest in micrometres.
    disp=np.rint(1000*(y['x']-m.x0))
    pack(path,cm=y['cm'],R=y['R'],mass=m.mass,mb=m.mb,x0=m.x0,n=m.n,ids=m.ids,
         u=disp.astype('i2' if abs(disp).max()<32760 else 'i4'),pressure=y['pressure'].astype('f'),
         stats=y['stats'],**extra)
def trajectory(tag):
    q=load(OUT/'tracks'/(tag+'.npz'))
    q['x']=q['x0']+q['u']*.001
    return q
