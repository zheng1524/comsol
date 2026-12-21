"""Matched-cost comparisons and candidate geometry at the accepted incumbents."""
from panels import *
from search10 import prior
from drawing import shape,scene,section,PIXELS
from boundary import magnets

def plot():
    pick=read(OUT/'selected.json')
    p=labeled(1450,1530,'04    /    相同更新预算','两种更新规则，均按完整净步长验收','A    整周期梯度      /      B    分时段平均速度梯度')
    for i,name in enumerate(('U0','H12p')):
        x=24+712*i
        p.text(x+6,132,name+'   /   每组四个名额',21,INK,True)
        allruns=[];traces=[]
        for arm in ['A','B']:
            rows=[read(prior(name,arm,k)) for k in range(1,5)]
            trials=[score(name+'_0')]+[r['J'] if r['J'] is not None else np.nan for r in rows]
            best=[score(name+'_0')]
            for r in rows:best.append(r['J'] if r['accept'] else best[-1])
            allruns.append(trials)
            traces.append((np.array(best),TEAL if arm=='A' else NEG))
        cap=np.ceil(max(.05,max(np.nanmax(u) for u in allruns))/.05)*.05
        bot=np.floor(min(-.05,min(np.nanmin(u) for u in allruns))/.05)*.05
        def yy(v):return 190+213*(cap-v)/(cap-bot)
        series(p,(x+70,190,566,213),traces,[round(bot,2),0,round(cap,2)],span=[bot,cap],
               unit='最佳 J   /   mm/周期',times=[0,1,2,3,4],bands=False)
        for arm,(best,col),trial in zip(('A','B'),traces,allruns):
            for k,(val,r) in enumerate(zip(best,trial)):
                xx=x+70+566*k/4
                p.dot(xx,yy(val),4,col)
                if r<val-1.e-10:
                    y=yy(r)
                    p.line([(xx-5,y-5),(xx+5,y+5)],POS,2.5)
                    p.line([(xx-5,y+5),(xx+5,y-5)],POS,2.5)
        labels=[(TEAL,'A'),(NEG,'B')]
        if any(np.any(np.array(u)<v-1e-10) for u,(v,_) in zip(allruns,traces)):
            labels.append((POS,'× 拒绝候选'))
        else:
            p.text(x+219,458,'两组各接受 4 次',15,MUTE)
        legend(p,x+72,458,labels)
        p.text(x+631,458,'横轴为标准更新次数',15,MUTE,False,'rm')
        for j,arm in enumerate(('A','B')):
            t=pick['best'][name+arm]
            q=params(t);idx=0 if t.endswith('_0') else int(t[-1])
            J=score(t)
            cy=504+j*400
            p.box(x+5,cy,681,48,BG)
            p.text(x+20,cy+24,arm+'  /  '+('初形' if idx==0 else f'第 {idx} 步'),18,TEAL if not j else NEG,True)
            p.text(x+656,cy+24,f'J   {J:+.4f}  mm/周期',18,INK,True,'rm')
            scene(p,name,shape(name,q),x+336,cy+157,'ghost')
            section(p,name,q,x+336,cy+325,'z',0.,True)
            vol=magnets(SEEDS[name],q)
            p.text(x+602,cy+133,'正芯  /  mm³',13,MUTE,False,'mm')
            p.text(x+602,cy+158,'%.2f'%vol[0],17,POS,True,'mm')
            p.text(x+602,cy+191,'负芯  /  mm³',13,MUTE,False,'mm')
            p.text(x+602,cy+216,'%.2f'%vol[1],17,NEG,True,'mm')
        p.text(x+12,1330,'净差 B − A    %+.4f mm/周期'%(traces[1][0][-1]-traces[0][0][-1]),19,INK,True)
        p.text(x+12,1369,'末态分段贡献 F / R   ·   mm/周期',15,MUTE)
        for j,arm in enumerate('AB'):
            p.text(x+18+j*322,1406,arm+'     %+.4f   /   %+.4f'%tuple(sections(xcm(pick['best'][name+arm]))),18,[TEAL,NEG][j],True)
    p.line([(724,112),(724,1431)],LINE)
    p.box(0,1450,1450,80,BG)
    legend(p,25,1490,[(BODY,'PVA'),(NEG,'负芯'),(POS,'正芯'),(CASE,'电子舱')])
    p.text(545,1490,'Z = 0 原比例叠图     深色为初形，橙色为最佳可行形状。',16,MUTE)
    p.line([(1230,1490),(1230+PIXELS*10,1490)],INK,3)
    p.text(1390,1490,'10 mm',15,INK,True,'rm')
    p.final().save(OUT/'budget.png')
if __name__=='__main__':plot()
