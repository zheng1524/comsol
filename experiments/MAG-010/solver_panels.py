"""i = 0..160 always corresponds to 4T..8T at 40 samples/T."""
from panels import *
from animate import section
from drawing import PALETTE

def limits(seq,unit):
    high=np.max([np.max(a) for a in seq])
    low=np.min([np.min(a) for a in seq])
    hi=max(1,int(np.ceil(high/unit)))
    lo=min(-1,int(np.floor(low/unit)))
    return sorted(set([round(a*unit,4) for a in [lo,0,hi]]))

def frame(p,x,y,d,index):
    xy=(d['pos'][index]-[22.5,6.5])*[9.2,-9.2]+[x,y]
    for q,k in zip(d['quads'],d['kind']):p.poly(xy[q],PALETTE[k])
    p.line([(x-258,y+6.5*9.2),(x+255,y+6.5*9.2)],INK,1.5)
    cm=(d['cm'][index]-[22.5,6.5])*[9.2,-9.2]+[x,y]
    p.dot(*cm,5.2,INK);p.dot(*cm,3.8,YELLOW)

def board():
    result=read(OUT/'comparison.json')
    a=result['motions']
    p=labeled(1320,1444,'03    /    独立三维对照','同相位的运动、承载与地面穿透','相同外场   ·   4T 至 8T   ·   固定世界坐标')
    legend(p,26,122,[(TEAL,'自研标准'),(NEG,'自研加密'),(POS,'COMSOL'),(CASE,'COMSOL 半时间步')])
    p.text(1291,122,'剖面为 8T 的投影，图中位移 × 1',15,MUTE,False,'rm')
    p.line([(658,160),(658,1389)])
    for i,t in enumerate(('U0_0','U0_3')):
        x=25+i*648
        p.box(x,156,610,54,BG)
        p.text(x+14,183,t+'   /   '+('初形' if i==0 else '第三步'),20,INK,True)
        p.text(x+596,183,'步长绝对差  %.4f mm/周期'%result['checks'][t]['abs_error'],16,INK,True,'rm')
        for j,f in enumerate((False,True)):
            q=section(t,f)
            cy=322+194*j
            p.text(x+26,cy-92,['自研标准','COMSOL'][j],16,[TEAL,POS][j],True)
            p.text(x+573,cy-92,'J   %+.4f mm/周期'%q['J'],16,INK,True,'rm')
            frame(p,x+305,cy,q,-1)
        tags=[(t,TEAL),(t+'_dense',NEG),('FEM_'+t,POS),('FEM_'+t+'_half',CASE)]
        def get(k,scale=1,cycle=False):
            data=[]
            for u,col in tags:
                if u not in a or k not in a[u]:continue
                v=np.array(a[u][k])*scale
                if cycle:v=np.r_[v,v[0]]
                data.append((v,col))
            return data
        p.text(x+22,625,'从 4T 起累计的质心位移',18,INK,True)
        data=get('x_rel')
        series(p,(x+73,671,505,139),data,limits([r[0] for r in data],.2),unit='mm',times=['4T','5T','6T','7T','8T'],bands=False)
        p.text(x+22,873,'相位平均的帧间位移',18,INK,True)
        data=get('profile',1000,True)
        series(p,(x+73,915,505,142),data,limits([r[0] for r in data],10),unit='μm / 帧')
        p.text(x+22,1118,'左侧承载占比与底面穿透',18,INK,True)
        mode=[]
        for t0,col in tags:
            if t0 in a and 'mean_mode' in a[t0]:
                r=a[t0]
                s=np.array(r['support'][:-1]).reshape(4,40)
                l=np.array(r['left_share'][:-1]).reshape(4,40)
                v=(s*l).sum(0)/np.maximum(1e-9,s.sum(0))
                mode.append((np.r_[v,v[0]],col))
        series(p,(x+73,1167,505,111),mode,[0,.5,1],unit='左右分界 X = 23 mm',ref=.5)
        r=result['checks'][t]
        p.text(x+29,1333,'标准 / COMSOL 穿透   %.3f / %.3f mm'%(a[t]['penetration'],a['FEM_'+t]['penetration']),16,INK,True)
        p.text(x+29,1365,'帧间位移相关  %.3f      主承载侧一致  %.1f%%'%(r['profile_correlation'],100*r['load_side_match']),16,MUTE)
    p.box(0,1394,1320,50,BG)
    p.text(25,1419,'相位图背景沿用 U0 初形窗口。穿透取评分期实体底面采样极值，地面和黏结的离散方式存在差别。',16,MUTE)
    p.final().save(OUT/'solvers.png')
if __name__=='__main__':board()
