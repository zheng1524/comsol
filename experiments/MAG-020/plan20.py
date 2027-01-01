"""Single-machine study design. Only the starting shape is drawn, no simulated results."""
from shape20 import a, np, plt, Line2D, Rectangle, label, save, INK, GRID, NOTE, TEAL, BLUE, PUR, COL, seed
from matplotlib.patches import FancyArrowPatch
orange='#b9552c';light='#f0f6f8'
def plan():
    f=plt.figure(figsize=(15.4,9))
    def word(x,y,s,size=12,c=INK,b=0,ha='left'):
        label(f,x,y,s,size,c,b,ha)
    def line(x1,y1,x2,y2,c=GRID,w=1):
        f.add_artist(Line2D([x1,x2],[y1,y2],transform=f.transFigure,lw=w,color=c,solid_capstyle='round'))
    def block(x,y,w,h,c):
        f.add_artist(Rectangle((x,y),w,h,fc=c,ec='none',transform=f.transFigure,zorder=-1))
    def arrow(x1,y1,x2,y2):
        f.add_artist(FancyArrowPatch((x1,y1),(x2,y2),transform=f.transFigure,
            arrowstyle='-|>',mutation_scale=13,color='#6d8b9b',linewidth=1.2))
    word(.044,.938,'同一机身，能否选择性增强一种运动、压低另一种？',22,INK,1)
    word(.955,.939,'K1    /    单机实验计划',13,TEAL,1,'right')
    word(.045,.881,'只改变外壳与双芯几何。三支共用磁源、充磁方向、材料用量、PCB 与电池布局，采用相同形变预算。',12,NOTE)
    line(.044,.843,.955,.843)
    word(.045,.794,'01',16,TEAL,1)
    word(.083,.794,'从同一初形出发，比较三条联合更新路线',15,INK,1)
    a.CENTER=np.array([50.,6.5,0.]);a.BODY=COL[:3]
    ax=f.add_axes([.035,.555,.266,.178])
    p,d=seed('K1')
    a.robot(ax,d,p);ax.set(xlim=(-42,42),ylim=(-15.8,15.8))
    word(.168,.515,'K1   ·   78 mm   ·   17.68 g',12,INK,1,'center')
    word(.168,.470,'初形筛选属于实验准备',10.6,NOTE,0,'center')
    line(.29,.627,.318,.627,'#6d8b9b',1.2)
    line(.318,.519,.318,.727,'#6d8b9b',1.2)
    for j,(tit,detail,clr) in enumerate([('A   前进','增加 +X 净位移，限制左右漂移',BLUE),
                        ('B   侧移','增加机体左移，压低纵移与偏航',orange),
                        ('C   稳板','保住前进，减小 PCB 短时晃动',TEAL)]):
        y=.727-.104*j
        arrow(.318,y,.35,y)
        word(.367,y,tit,13.2,clr,1)
        word(.464,y,detail,11.4)
        if j<2:line(.364,y-.052,.688,y-.052)
    line(.721,.454,.721,.761)
    word(.749,.724,'每支怎样验证',13.2,INK,1)
    for j,t in enumerate(['先做 3 次有效更新','对照仅用主梯度的方案','粗网格逐次正算','原网格复核六圈运动']):
        word(.749,.664-j*.057,t,11.2,NOTE)
    line(.044,.417,.955,.417)
    word(.045,.368,'02',16,TEAL,1)
    word(.081,.368,'哪一处改形带来了收益？',14,INK,1)
    word(.045,.315,'只在代表终点拆开组合，优化过程中始终联合改形。',10.9,NOTE)
    for j,(s,clr) in enumerate([('原形',NOTE),('仅换外壳',BLUE),('仅换双芯',orange),('两者都换',TEAL)]):
        x=.045+.109*j
        block(x,.214,.099,.06,light)
        word(x+.0495,.245,s,10.9,clr,1,'center')
    word(.045,.166,'逐段对齐支撑力、机身弯曲、回退和 PCB 姿态。',11.1,INK)
    word(.045,.121,'量化外壳、双芯以及二者的交互作用。',11.1,INK)
    line(.506,.114,.506,.374)
    word(.532,.368,'03',16,TEAL,1)
    word(.57,.368,'速度相近时，稳板有什么用？',14,INK,1)
    word(.533,.315,'对照初形、仅推进、只调充磁角和联合改形。',10.9,NOTE)
    for x,txt,w in [(.533,'保留推进',.105),(.676,'测板面晃动',.109),(.823,'核对有效读数',.128)]:
        block(x,.214,w,.06,light)
        word(x+.5*w,.245,txt,10.9,TEAL,1,'center')
    arrow(.642,.245,.673,.245);arrow(.79,.245,.819,.245)
    word(.533,.166,'先用外部相机跟踪板面。若进一步做真实读码，',11.1,INK)
    word(.533,.121,'比较每秒首次读对的标记数、漏读与误读。',11.1,INK)
    line(.044,.081,.955,.081)
    word(.045,.04,'试点要求    C 分支后段推进至少保留初形的 90%。B 分支需分开评价横行、斜行和转向。',10.1,NOTE)
    word(.955,.04,'已批准    /    三分支联合更新',10.3,TEAL,1,'right')
    save(f,'05_plan')
if __name__=='__main__':plan()
