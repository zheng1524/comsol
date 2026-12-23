"""Report longitudinal extent, mean/quantile ranges and actual insert centroid projections."""
from survey import *

def main():
    sel=read(OUT/'selection.json')
    p=Page(1500,1090,'厚度、宽度、舱位与各芯中心','117 件几何可行样本    ·    横坐标为设计域 X，单位 mm','03    纵向结构')
    p.legend(114,[(TEAL,'中位数'),('#B7DBD7','四分位区间'),(BAY,'舱心'),*[(col,'芯 '+str(i+1)) for i,col in enumerate(CORES)]])
    p.text(1470,114,'芯标记面积正比于实体体积。每行对应同一件，按样本编号排列。',14,MUTE,False,'rm')
    rows=[]
    for col,(k,s) in enumerate(sel.items()):
        x=42+col*495
        tags=s['tags'];r=[read(OUT/'seeds'/(t+'.json')) for t in tags]
        p.text(x,159,k+' 芯   /   '+str(len(r))+' 件',19,INK,True)
        for j,key in enumerate(['thickness_curve','width_curve']):
            y=223+j*193
            top=18 if j==0 else 24
            xx=X[(X>=0)&(X<=100)]
            a=np.array([u['check'][key] for u in r])[:,(X>=0)&(X<=100)]
            v=np.quantile(a,[.25,.5,.75],axis=0)
            p.text(x,y-25,'厚度，mm' if not j else '宽度，mm',15,MUTE)
            p.rect(x,y,423,119,BG)
            p.text(x-7,y,top,12,MUTE,False,'rm')
            p.text(x-7,y+119,0,12,MUTE,False,'rm')
            def point(u,w):return (x+u*4.23,y+119*(1-w/top))
            for i,u in enumerate(xx):
                p.line([point(u,v[0,i]),point(u,v[2,i])],'#B7DBD7',2.2)
            p.line([point(u,w) for u,w in zip(xx,v[1])],TEAL,2)
            for a in (0,25,50,75,100):p.text(x+4.23*a,y+136,a,12,MUTE,False,'mm')
        p.rect(x,596,423,388,BG)
        for a in (0,25,50,75,100):
            p.line([(x+4.23*a,596),(x+4.23*a,984)])
            p.text(x+4.23*a,1001,a,12,MUTE,False,'mm')
        for i,u in enumerate(r):
            cen=u['check']['centroids'][1:];vol=u['check']['cores']
            cx=u['spec']['bay'][0]
            y=596+(i+.5)*388/len(r)
            p.rect(x+cx*4.23-2.6,y-2.6,5.2,5.2,BAY)
            for j,(center,v) in enumerate(zip(cen,vol)):
                p.dot(x+4.23*center[0],y,3.7*np.sqrt(v/2800),CORES[j])
            rows.append(dict(tag=tags[i],K=k,nearest_body=s['stats'][0]['nearest'][i],nearest_core=s['stats'][1]['nearest'][i],
                             bay=u['spec']['bay'],centroids=cen,cores=vol,body_spans=u['check']['spans']))
    p.text(24,1051,'沿 X 每 0.5 mm 取填窗包络的最大纵厚与横宽，域内无材料处记 0。底部为真实位置投影，没有做质心对齐。',16,MUTE)
    p.save(ART/'profiles.png')
    table(OUT/'nearest.csv',rows)

if __name__=='__main__':main()
