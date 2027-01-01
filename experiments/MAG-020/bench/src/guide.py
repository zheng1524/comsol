"""Four A4 sheets. Requires reportlab, Pillow, numpy and Microsoft YaHei.
Regenerate after build.py, render.py and preview.py. Figures use the STL
and the t=0 material section without the numerical launch clearance.
"""
from pathlib import Path
import os, math, json, csv
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from PIL import Image
import numpy as np
root=Path(__file__).resolve().parents[1]
dest=root/'output'/'pdf'
dest.mkdir(exist_ok=True,parents=True)
fontpath=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
for name,f in [('cn','msyh.ttc'),('bd','msyhbd.ttc')]:
    pdfmetrics.registerFont(TTFont(name,str(fontpath/f),subfontIndex=0))
W,H=A4
pdf=canvas.Canvas(str(dest/'K1-bench.pdf'),pagesize=A4,invariant=0)
pdf.setTitle('K1 试制手册 | 模具、装配、标定与采购')
pdf.setAuthor('MAG-020 / K1')
ink='#153548';note='#435d6d';faint='#c7d9de';sea='#08796f';ochre='#99510f';light='#edf5f6';paper='#ffffff'
mar=36; end=W-mar; span=W-2*mar
def fill(c):pdf.setFillColor(HexColor(c))
def text(x,t,s,n=10,c=ink,b=0,align='l',mx=None):
    face='bd' if b else 'cn'
    length=pdfmetrics.stringWidth(s,face,n)
    if mx is not None and length>mx:
        if n*mx/length<8.1:print('WIDTH',round(n*mx/length,1),s,flush=True)
        n*=mx/length
    fill(c);pdf.setFont(face,n)
    {'l':pdf.drawString,'r':pdf.drawRightString,'c':pdf.drawCentredString}[align](x,H-t,s)
def line(x,t,u,v,c=faint,w=.65,d=None):
    pdf.setStrokeColor(HexColor(c));pdf.setLineWidth(w);pdf.setDash(d or [])
    pdf.line(x,H-t,u,H-v);pdf.setDash([])
def rect(x,t,w,h,c):
    fill(c);pdf.rect(x,H-t-h,w,h,stroke=0,fill=1)
def pic(key,x,t,w,h):
    p=root/'art'/(key+'.png')
    with Image.open(p) as im:l,r=im.size
    sc=min(w/l,h/r)
    pdf.drawImage(str(p),x+(w-sc*l)/2,H-t-h+(h-sc*r)/2,l*sc,r*sc)
def head(p,category,headline,subtitle):
    text(mar,35,'MAG-020    /    K1      ·      实物试制     /     '+category,10,sea,1)
    text(end,35,'试制版  01     /     单位 mm',9,note,0,'r')
    line(mar,46,end,46,sea,1.1)
    text(mar,79,headline,22,ink,1,mx=span)
    text(mar,101,subtitle,10.2,note,mx=span)
    line(mar,800,end,800,faint)
    text(mar,817,'依据 K1 原安装与 HC 工况  /  工装经过数字检查，尚未实打、浇注或台架验证',8.8,note)
    text(end,817,'0%d    /    04'%p,9,sea,1,'r')
def sub(t,s):
    text(mar,t,s,13.1,sea,1)
def lines(t,seq,n=10,dy=16,c=ink,x=mar,width=span):
    for i,s in enumerate(seq):text(x,t+dy*i,s,n,c,mx=width)
def tab(top,widths,headers,rows,dy=23,n=9.5):
    assert abs(sum(widths)-span)<.5
    for i,row in enumerate([headers]+rows):
        y=top+dy*i
        if i==0:rect(mar,y,span,dy,light)
        else:line(mar,y+dy,end,y+dy)
        x=mar
        for j,(w,a) in enumerate(zip(widths,row)):
            text(x+5,y+.5*dy+3.4,a,n,ink if i else sea,i==0 or j==0,mx=w-9)
            x+=w
def link(x,t,label,url,w):
    text(x,t,label,8.75,sea,mx=w)
    pdf.linkURL(url,(x,H-t-3,x+w,H-t+10),relative=0,thickness=0)
def arr(x,y,u,v,color=ink,w=1.1):
    line(x,y,u,v,color,w)
    a=math.atan2(v-y,u-x)
    for sign in [-1,1]:line(u,v,u-5*math.cos(a+.55*sign),v-5*math.sin(a+.55*sign),color,w)
snapshot=np.load(root/'section.npz')
def section(x,y,scale,labels=True):
    # Centerline cross-section translated to soles at 0.
    def X(v):return x+(v-11)*scale
    def Z(v):return y-(v-1.85)*scale
    for key,color in [('body','#c4dfe4'),('rear','#118074'),('pcb','#305e9c'),('battery','#9263aa'),('front','#d78223')]:
        z=snapshot[key][0]
        p=pdf.beginPath();p.moveTo(X(z[0,0]),H-Z(z[0,1]))
        for u,v in z[1:]:p.lineTo(X(u),H-Z(v))
        p.close();fill(color);pdf.drawPath(p,fill=1,stroke=0)
    line(x-4,y,x+78*scale+4,y,ink,.7)
    for cx,k,a in [(21,6.1,44.197956),(75,6.15,-152.414991)]:
        dx,dy=scale*3.2*math.cos(math.radians(a)),scale*3.2*math.sin(math.radians(a))
        arr(X(cx)-dx,y-k*scale+dy,X(cx)+dx,y-k*scale-dy,paper,1.5)
    if labels:
        line(x-5,y-5.35*scale,x+78*scale+5,y-5.35*scale,ink,.6,[3,3])
        for cx,s in [(21,'后芯  +44.2°'),(40,'板封装'),(56,'电池'),(75,'前芯  -152.4°')]:
            text(X(cx),y-11.34*scale-9,s,9.7,ink,1,'c')
        for cx in [21,40,56,75]:
            line(X(cx),y+1,X(cx),y+6,note,.75)
            text(X(cx),y+17,'X '+str(cx),8.8,note,0,'c')
        text(x-5,y+17,'11',8.8,note,0,'c')
        text(x+78*scale+5,y+17,'89',8.8,note,0,'c')

head(1,'装配图','底面一次成形，换上盖完成包胶','K1 原安装，电池在板的前方。首件用无源等重件，保留软腰和两端接地面。')
section(48,209,6.39)
text(mar,245,'中线纵剖面    +X 向右，+Z 向上。白箭头为参考磁矩，虚线为分型面，离足底 5.35。',9.6,note)
tab(258,[87,149,105,span-341],['嵌件','长 × 宽 × 高','中心 X / 高度','装配要求'],[
['后芯','14.50 × 13.90 × 7.23','21 / 6.10','单芯均匀磁化，斜向前上'],
['板侧总成','18.00 × 13.00 × 4.00','40 / 4.35','0.802 g，含封装和线材预算'],
['电池替身','直径 10.00 × 厚 2.50','56 / 5.15','0.500 g，水平放置'],
['前芯','16.00 × 13.90 × 6.56','75 / 6.15','单芯均匀磁化，斜向后下']],21.3)
lines(382,['各中心 Y = 0。高度以未加载足底为零。原模具 Z 需减去 0.65 才能使用此表，X 从模具后缘量起。'],9.45,15,note)
sub(410,'两次合模共用一个下模')
for j,(k,label,cap) in enumerate([
    ('C1','1    C1  足底下模','两端接地面在同一件下模内，先注入底胶。'),
    ('C2','2    C2  临时压板','凸台朝下压出四个定位窝，定形后取走。'),
    ('inserts','3    C1  内置四件','图中隐去底胶。实际先铺胶，再坐入定位窝。'),
    ('C3','4    C3  背部上模','凹面朝下，中央加胶，两端高点排气。')]):
    x=mar+(j%2)*269;y=420+int(j/2)*157
    pic(k,x,y,253,105)
    text(x,y+122,label,10.6,ink,1)
    text(x,y+138,cap,9.3,note,mx=253)
rect(mar,742,span,46,light)
lines(759,['上图均展示工作面。C2 和 C3 轮流与 C1 合模，不能三件一起锁紧。两个错位销孔用于防反。','外形 78.00 × 18.98 × 11.34。板下胶厚最小 1.54，较目标 1.50 仅多 0.04，首件须切片检查。'],9.7,17,ink,mar+9,span-18)
pdf.showPage()

head(2,'试模与材料','先用试片验证树脂，再做一台无源样机','MAG-020 文本写水凝胶，历史配方指定 Ecoflex 00-30。以下工艺仅用于硅胶路线。')
for j,(k,s) in enumerate([('A0','A0   试片与通孔校验'),('B1','B1   双腔芯模下半'),('B2','B2   芯模上半，已翻面')]):
    x=mar+j*177
    pic(k,x,115,166,83)
    text(x+83,216,s,9.5,ink,1,'c')
sub(246,'01    树脂和铂金硅胶先做相容性试验')
lines(268,[
'先只印 A0。按树脂厂要求清洗、完全干燥和后固化，深槽也要照到。避免在型腔、销孔或合模面放支撑。',
'缺角朝左下，槽深依次 1.5、2、3。通孔由左至右为 3.10、3.20、3.30、1.50、1.80、4.00。测孔和翘曲。',
'同批硅胶在洁净聚丙烯杯、裸树脂和试用的隔离层上对照。查贴模面发黏、渗液、气泡和撕裂。逐层加胶，',
'另做剥离试条。隔离层与脱模剂作用不同，勿让脱模剂污染粘合面或接地面。欠固化时先换工艺再放大。'],9.7,15.7)
sub(348,'02    先做两块独立磁芯，确认磁向和磁矩')
lines(370,[
'首次试装可用两块无磁软胶占位，只看成形。正式磁芯优先委托有粉体防护和脉冲充磁能力的平台制作。',
'要求同基胶与硬磁 NdFeB 等质量，粉占复合材料总质量的一半。按实际批次 SDS 管理，避免开放扬尘。',
'B1 + B2 每腔独立加料。脱模后标出前向和上面，分件定向充磁，再测方向和磁矩。不得连电池和板充磁。',
'以 +X 向 +Z 为正角，侧视后芯 +44.20°、前芯 -152.41°。每芯 1.40 mL，105 kA/m 对应约 0.147 A·m²。',
'磁矩为仿真目标，受粉末、沉降和充磁条件影响。取同批试条实测刚度和密度，记录与模型的差别。'],9.7,15.7)
sub(466,'03    备料按净用量核对，另计残杯、流道和试片损耗')
tab(478,[123,84,105,span-312],['相别','模型体积','模型质量','称量依据'],[
['纯胶外体','10.40 mL','11.128 g','A、B 各 5.564 g，分两次现配'],
['两个复合芯合计','2.80 mL','5.253 g','粉 2.626 g，A、B 各 1.313 g'],
['两件刚性替身','1.132 mL','1.302 g','整机目标 17.683 g，逐件称量']],21)
lines(579,['纯胶按厂家说明 A、B 等质量，室温适用期约 45 分钟、固化约 4 小时。填粉后须另做固化试验。'],9.35,15,note)
sub(608,'04    C1 下模留在原位，逐次换盖')
lines(630,[
'先干装。销孔 3.20 配 3 mm 非磁销，3.60 通孔配 M3 尼龙紧固件。以 A0 实测补偿，禁止强拧树脂。',
'浇入 C1 后缓慢压合 C2，溢料孔需畅通。取下 C2 时定位窝应能保持形状。首浇净腔量约 4.66 mL。',
'清洁并润湿窝面，放入四件，复查方向、底部气泡和浮起。定位窝每侧放宽 0.12，竖向无额外余量。',
'换 C3，从 4 mm 加胶孔缓慢补胶至各 1.5 mm 排气孔连续出胶。二浇净腔约 5.74 mL。定形后沿 +Z 开盖。',
'完全固化后托住腰部脱模。验收底面、层间剥离和嵌件偏移。牺牲一件横切，量板底左右两侧及中部胶厚。'],9.7,15.7)
rect(mar,712,span,44,light)
lines(730,['如果采用水凝胶，先在目标含水状态测溶胀、脱模、双芯界面和 ABS 上的摩擦，重新定腔体尺寸。','有水环境的电子件还需独立密封并验证绝缘。此处硅胶配比、粘接窗口与养护时间均不适用。'],9.45,16,ink,mar+8,span-16)
link(mar,778,'Smooth-On   ·   材料数据','https://www.smooth-on.com/products/ecoflex-00-30/',122)
link(166,778,'Formlabs   ·   树脂模具','https://formlabs.com/global/white-papers/silicone-part-production-with-3d-printed-tools/',120)
link(294,778,'Smooth-On   ·   层间粘接','https://support.smooth-on.com/knowledgebase.php?article=48',123)
link(430,778,'RoboSoft   ·   复合芯表征','https://eprints.whiterose.ac.uk/176469/1/RoboSoft_2021_Final_Tomas.pdf',125)
pdf.showPage()


head(3,'定位与测量','用跑道作共同基准，分开记录摆放和起转','先用空台和静止磁源核对位置，再同步记录转子相位、预加载和机器人轨迹。')
pic('D1',mar,113,245,104)
text(mar,232,'D1   放置框，长槽对准球心投影 X = 50',9.8,ink,1)
lines(249,['带圆孔一端朝 +X。四条短槽依次是后芯、板、','电池和前芯的中心线。静态预加载前提走框。'],9.35,15,note,mar,248)
# Geometric section of the ideal sphere, scaled consistently with the robot.
cx=417;z=139;rr=29.25;yy=z+79*rr/25
section(cx-39*rr/25,z,rr/25,False)
rect(309,z,195,3,'#90acb7')
line(cx,z+3,cx,yy+rr+5,note,.65,[2,2])
line(cx,yy,511,yy,note,.65,[2,2])
fill('#daf0ed');pdf.setStrokeColor(HexColor(sea));pdf.setLineWidth(1.2);pdf.circle(cx,H-yy,rr,stroke=1,fill=1)
arr(cx,yy+17,cx,yy-18,sea,1.6)
arr(509,z,509,yy,ink,.8);arr(509,yy,509,z,ink,.8)
text(515,(z+yy)/2+4,'79',10,ink,1)
text(310,131,'干 ABS',8.8,note)
text(315,yy-6,'直径 50',10,ink,1)
text(315,yy+10,'初始磁矩 +Z',9.2,note)
text(462,yy+29,'Z 向上',8.7,note)
sub(298,'01    定球心、轴向和相位')
lines(319,[
'标定相机畸变，在刚性台架上固定标记板。用量规或等径非磁替身标定工具中心到球心的偏置，另量高度。',
'以 ABS 上表面为 Z = 0，X 向前，Y 向左。球心 (50, 0, -79)，球顶离跑道 54。磁场旋转轴沿 Y，球心固定。',
'机械臂只设位置，静止时也要防漂移。磁体由带编码器的专用转轴驱动。模型 1.22 T 是球剩磁，非跑道场。',
'先查机械限位、强制保持、动平衡、转速额定值、全封闭防护及急停。强磁防夹，要隔离铁件和植入器械。',
'不要用脆性光固化树脂作高速转子的唯一约束。未经安全评审，不带磁高速试转。'],9.55,15.5)
sub(409,'02    空台场图用于找中心，也用于发现反装')
lines(429,['无机器人，探头敏感点离跑道 5.00。扣除背景场，按四个静止磁矩方向测量。下表是理想球模型值。'],9.5)
tab(441,[131,96,96,96,span-419],['投影中心的读数','磁矩 +Z','磁矩 -X','磁矩 -Z','磁矩 +X'],[
['Bx  /  mT','0','+10.72','0','-10.72'],['Bz  /  mT','+21.44','0','-21.44','0']],20.5)
lines(521,[
'By 名义为零。另测前后芯投影和左右两点。对照 field-5mm.csv，检验方向、幅值与梯度。感应点高度须一致。',
'若偏差大，先排查极性、探头轴系、钢件和探头高度。若臂坐标不准，直接用实测场图选重复性好的工位。'],9.45,15.5,note)
sub(567,'03    让镜头看到整个启动过程')
lines(589,[
'拍下无场摆放、静场稳定、起转零相位三时刻。固定源不跟随。模型先静置 +Z 240 ms，再向 -X 起转，',
'周期 120 ms，约 500 rpm。实物记录磁体接近路径、转速爬升和编码器零脉冲，切勿强行瞬时起转。',
'原仿真先离地 1.85，预加载质心前移 12.67。自然落地试验要单独标记，不直接补偿这一仿真位移。',
'建议先用同一样件独立重放 5 次，再按实测散布选偏置。初筛可取 X、Y 各 ±3，高度 ±2，偏航 ±5°，',
'一次只变一项，每项 3 次。按同相位算净步、侧移、偏航和翻倒次数。初筛范围不代表已经验证的容差。',
'俯拍建议 120 至 240 fps，可量平面运动。板面另用刚性标记和同步斜视或双目，先验证透胶成像。',
'要检查 6 ms 窗内峰值，建议约 1000 fps、短曝光和硬同步。壳体表面点只能代表壳体运动。'],9.65,16.2)
rect(mar,707,span,46,light)
lines(725,['空台标定后移走测头，避开机身和磁芯对场图的干扰。记录跑道批次、清洁、静置时间和环境。','未测相对位姿或磁场时，只报告该工位的重复分布。对照样机按随机顺序重放，避免把摆位误差算成形状增益。'],9.25,16,ink,mar+7,span-14)
link(mar,779,'OpenCV   ·   标记板姿态','https://docs.opencv.org/4.13.0/db/da9/tutorial_aruco_board_detection.html',120)
link(166,779,'TI   ·   三轴测场评估套件','https://www.ti.com/tool/TMAG5170UEVM',127)
link(298,779,'OSHA   ·   转动件防护','https://www.osha.gov/laws-regs/regulations/standardnumber/1910/1910.212',113)
link(420,779,'NdFeB   ·   粉体 SDS 示例','https://angstromsciences.com/wp-content/uploads/files/SDS/Neodymium%20Iron%20Boride.pdf',135)
pdf.showPage()

head(4,'采购与功能','先买验证几何和驱动所需的东西','数量按 3 台无源样机和少量台架试件估算。优先借用仪器和委托充磁。板、电池仅供可选的触摸试验。')
sub(135,'优先检查实验室是否具备')
tab(149,[95,167,span-262],['阶段','建议备料或借用','到货或开机前核对'],[
['树脂试模','相容树脂 1 瓶、硅胶 1 小套','基体路线、后固化设备、试片和剥离结果'],
['合模','3 mm 非磁销 4 根、M3 尼龙件 12 套','主体合模厚 22，芯模厚 16，备 25 / 30 mm 螺栓'],
['称量和脱泡','0.001 g 天平、脱泡设备、卡尺','另备宽口针筒、洁净杯、量规和检视放大镜'],
['硬磁复合芯','两种定向柔性磁芯各 4 件','含 1 对试样。确认粉末、批次、磁矩、方向和模量'],
['非磁等重件','板和电池替身各 4 件','外形、重量、重心和固定方式。检查整机重量'],
['外部磁源','先借专用转台、编码器、封闭防护','核额定载荷与允许转速，再定磁体，暂缓裸球采购'],
['标定','三轴霍尔探头、非磁支架、量规','例如 TMAG5170UEVM，接 PC 图形界面另配 TI-SCB'],
['记录','平整干 ABS、相机、光源、同步触发','固定曝光、标记板、帧率、取景范围和时间戳']],23.3,9.25)
sub(389,'机载触摸功能先在台架上验证')
lines(410,[
'可先买 3 至 5 块无排针 TTP223-BA6 小板，索取尺寸图和原理图。历史预算约 15 × 11 × 2.5、0.4 g，',
'带壳、焊点和线材按 18 × 13 × 4、0.802 g 核对。感应面向下，保留底胶。先在同厚试片上用限流电源测试。',
'器件工作范围 2.0 至 5.5 V。芯片在 3 V 低功耗模式下响应最长 220 ms。不能据此验证逐周期 120 ms 的事件，',
'也不能完成 6 ms 读码。测试实际目标、空气间隙、环境和误触发。记录 LED 或数字输出，不只看上电灯。',
'触摸测试合格后，可询价 2 至 3 枚力电 LIR1025，向原厂询问焊片定制，核对尺寸、绝缘、引线和磁性。',
'标称 3.6 V、6 mAh，建议放电上限约 6 mA。先测整板含灯、上电与触发的电流峰值，超限则改板或换电源。',
'厂家标准充电为约 3 mA 恒流转 4.20 V 恒压，低于 0.06 mA 终止。须由匹配该电芯的微电流充电系统执行。',
'不要直接焊电芯、在模内充电或永久封死试验电池。实装需可检修结构、绝缘、短路和欠压保护，重核尺寸。',
'若改为真实采集或无线传输，先确定接口、峰值电流和续航，再选电源与板。当前工装仅验证无源装配。'],9.6,16)
sub(573,'用一张记录单跟踪每次试验')
tab(589,[108,span-108],['阶段','现场记录'],[
['制样','编号 ______    树脂批次 ______    硅胶批次 ______    充磁批次 ______    样机质量 ______ g'],
['装配','最薄胶层 ______    两芯朝向 ______ / ______    层间结合 ______    足底状态 ______'],
['台架','实测球心 ______ / ______ / ______    起转 X / Y / 偏航 ______ / ______ / ______'],
['运行','转速 ______    起转相位 ______    频闪或时码 ______    文件编号 ______    失败原因 ______']],22.8,9.6)
lines(725,['记录保留初始位置、起转位置和每圈端点。独立重放才计新重复。真实机载器件和等重替身分组报告。','计算基准来自 MAG-020 K1、HC 和 MAG-017B 配置。旧采购估值见 MAG-012 电子组件记录。'],9.45,16,note)
link(mar,775,'力电   ·   LIR1025','https://www.lideacell.com/product_details/15.html',101)
link(159,775,'Tontek   ·   芯片手册','https://www.tontek.com.tw/uploads/product/243/TTP223-BA6_V2.1_EN.pdf',114)
link(287,775,'Panasonic   ·   焊接注意事项','https://energy.panasonic.com/eu/business/inquiry/faq/008',134)
link(433,775,'Smooth-On   ·   抑制固化','https://www.smooth-on.com/learning-articles/curing-issues/',124)
pdf.showPage()
pdf.save()
