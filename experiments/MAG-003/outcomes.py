"""Cross-solver and intervention evidence. Cartesian plots show data points only."""
from plots import *
from motion import tracks
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

designs = [START,read(DATA/"selected.json"),read(DATA/"reserve.json")]
ids = [idof(r) for r in designs]
cols = [muted,blue,teal]
labs = ["起点","A  固定核","B  可变核"]
results = {idof(r):{"screen":{s["env"]:s for s in r["runs"]}} for r in designs}

for source in ("mesh","full","audit","reserve","mpm","reserve_mpm"):
    for r in lines(REVIEW/(source+".jsonl")):
        if r["digest"] not in results: continue
        t = r.get("test","mpm")
        results[r["digest"]].setdefault(t,{})[r["env"]] = r

def model():
    f = figure("同一个实体，换网格和求解器之后",
        "每个点表示 4 个周期的有符号平均步长。网格缩小时保留 1 mm 材料轮廓，MPM 为沿用 002 的独立复算。")
    axes = f.subplots(1,2)
    f.subplots_adjust(left=.078,right=.96,top=.74,bottom=.20,wspace=.27)
    for j,(ax,env) in enumerate(zip(axes,VIEWS)):
        ax.set_title(["A   参考地面  ·  μ = 0.55","B   低摩擦地面  ·  μ = 0.18"][j])
        for key,c,lab,m in zip(ids,cols,labs,["o","s","^"]):
            y = [results[key][t][env]["mean_mm"] for t in ("screen","mesh","fine","finer","mpm")]
            ax.plot(range(4),y[:4],marker=m,color=c,lw=2,label=lab,ms=7)
            ax.scatter(4,y[-1],marker=m,color=c,s=50)
            # Numeric labels for the independent MPM check only.
            offset = {(0,"A"):.015,(0,"B"):-.02,(1,"起"):-.023,(1,"A"):.023}.get((j,lab[0]),0)
            ax.text(4.13,y[-1]+offset,f"{y[-1]:.3f}",va="center",color=c,weight="bold",fontsize=9)
        ax.axvline(3.55,color="#BCD0DF",ls="--")
        ax.set_xlim(-.2,4.86); ax.set_ylim(0,.86)
        ax.grid(axis="y",alpha=.18)
        ax.set_xticks(range(5),["1 mm","0.5 mm","1/3 mm","0.25 mm","MPM\n1/3 mm"])
        ax.set_ylabel("质心净步长  /  mm / 周期")
    axes[0].legend(loc="upper left",ncol=3,fontsize=9)
    f.text(.074,.049,"低摩擦时，A 在两种求解器间差异较大。B 的步长数值也会变化，跨模型仍保留明显的正向运动。",color=muted)
    save(f,"05_models.png")

def stress():
    tests = lines(REVIEW/"stress.jsonl")
    f = figure("改变摩擦、场强和局部核，结果还成立吗？",
         "统一用 0.5 mm 网格。折线只连接实际测试点。空心叉号表示步长波动超限，不能计为有效速度。")
    left,mid,right = f.subplots(1,3,gridspec_kw={"width_ratios":[1.1,.95,1.]})
    f.subplots_adjust(left=.077,right=.965,bottom=.22,top=.735,wspace=.29)
    for k,c,lab,m in zip(ids[1:],cols[1:],labs[1:],["s","^"]):
        data = results[k]
        extra = [r for r in tests if r["case"]==k]
        vals = [*data["mesh"].values(),data["middle"]["ref"]]+[r for r in extra if r["test"]=="sweep"]
        vals.sort(key=lambda r:r["mu"])
        left.plot([r["mu"] for r in vals],[r["mean_mm"] for r in vals],color=c,marker=m,label=lab,lw=1.8)
        for e,ls in zip(VIEWS,["-","--"]):
            points = [data["mesh"][e]]+[r for r in extra if r["test"]=="field" and r["env"]==e]
            points.sort(key=lambda r:r["amp_T"])
            mid.plot([r["amp_T"]*1e3 for r in points],
                [r["mean_mm"] if r["status"]=="ok" else np.nan for r in points],color=c,ls=ls,marker=m)
            for r in points:
                if r["status"]!="ok": mid.scatter(r["amp_T"]*1e3,r["mean_mm"],color=red,marker="x",s=55)
    left.set_title("A   九个地面条件")
    left.set_xlabel("摩擦系数 μ")
    left.set_ylabel("平均步长  /  mm / 周期")
    left.set_xticks([.18,.27,.365,.46,.55])
    left.legend(fontsize=9,loc="lower center")
    mid.set_title("B   场强变化 ±10%")
    mid.set_xlabel("竖直分量幅值  /  mT")
    mid.set_xticks([4.05,4.5,4.95])
    mid.legend(handles=[Line2D([],[],color=muted,ls=ls,label=lab) for ls,lab in
               [("-","参考"),("--","低摩擦")]],loc="lower right",fontsize=9)
    allrows = lines(REVIEW/"interventions.jsonl")
    names = ["原设计","去掉核","载荷\n复位"]
    for i,e in enumerate(VIEWS):
        vals = [results[ids[2]]["mesh"][e]["mean_mm"]]
        for key in ["B_no_basis","B_reset_layout"]:
            vals.append(next(r["mean_mm"] for r in allrows if r["case"]==key and r["env"]==e))
        bars = right.bar(np.arange(3)+.18*(2*i-1),vals,width=.33,color=[teal,"#89C8BB"][i],label=["参考","低摩擦"][i])
        right.bar_label(bars,fmt="%.2f",fontsize=8,padding=3)
    right.set_xticks(range(3),names)
    right.set_title("C   只改 B 的一个条件")
    right.legend(loc="upper right",fontsize=8)
    for ax in (left,mid,right):
        ax.set_ylim(0,.85); ax.grid(axis="y",alpha=.18); ax.set_axisbelow(True)
    f.text(.073,.06,"变更载荷位置会联动包覆与定额排序。删除核也可能同时改变轮廓和磁材位置。两项干预均未重新优化。",color=muted)
    save(f,"06_sensitivity.png")

def gait():
    z = tracks()
    f = figure("带载质心怎样前进，力在哪里交替？",
               "上排为全质量质心累计位移，竖线是周期边界。下排为 B 的地面法向冲量，越深表示该参考位置附近承担越多支撑。",(12.8,8.))
    panels = f.subplots(2,2,gridspec_kw={"height_ratios":[1,.9]})
    f.subplots_adjust(top=.765,bottom=.145,hspace=.38,wspace=.22,left=.08,right=.965)
    cmap = LinearSegmentedColormap.from_list("support",["#F1F5F7","#88CFC5",teal,ink])
    for j,e in enumerate(VIEWS):
        ax,bx = panels[:,j]
        for t,c,lab in zip(z[e],cols,labs):
            first = int(t["t0"])
            y = t["com_mm"][first:,0]
            ax.plot(np.arange(len(y))/24,y-y[0],color=c,label=lab,lw=1.8)
            ax.scatter(range(5),y[::24]-y[0],color=c,s=13)
        ax.set_title(["参考地面   μ = 0.55","低摩擦地面   μ = 0.18"][j])
        ax.set_xlim(0,4); ax.set_ylim(-.38,3.1)
        ax.set_xticks(range(5)); ax.grid(alpha=.23)
        ax.set_ylabel("累计位移  /  mm")
        if j==0: ax.legend(loc="upper left",ncol=3,fontsize=9)
        t = z[e][-1]
        forces = t["impulse_Ns"][int(t["t0"])+1:,:,1]
        frac = forces/forces.sum(1,keepdims=True)
        bins = np.floor(t["xy_mm"][0,:,0]*2).astype(int).clip(0,47)
        hist = np.stack([np.bincount(bins,x,minlength=48) for x in frac])
        bx.imshow(hist.T,origin="lower",aspect="auto",extent=(0,4,0,24),cmap=cmap,vmin=0,vmax=.5,interpolation="nearest")
        bx.set_xticks(range(5)); bx.set_yticks(range(0,25,6))
        bx.set_ylabel("B 的参考位置 X  /  mm")
        bx.set_xlabel("连续计分周期")
    f.text(.073,.041,"法向冲量按 0.5 mm 区间分箱，每个时间窗 5 ms。白色近零，深蓝为该窗总冲量的 50% 及以上。两地均未规定固定足端或轨迹。",color=muted)
    save(f,"07_contact.png")

def parts():
    f = figure("同样的材料预算，两种装配方案",
        "24 × 6 × 3 mm    /    磁性复合材 96 mm³    /    非磁软材 174 mm³    /    两个贯穿安装孔    /    箭头为参考磁化方向",(12.8,7.6))
    ax = f.subplots(2,2,gridspec_kw={"width_ratios":[1.,1.3]})
    f.subplots_adjust(top=.80,bottom=.135,left=.06,right=.955,wspace=.11,hspace=.29)
    for row,(r,n,sub) in enumerate(zip(designs[1:],["A","B"],["固定核  ·  6 个材料分件","可变核  ·  3 个材料分件"])):
        l,b = ax[row]
        a = phase(np.array(r["labels"]))
        material(l,r,f"{n}     {sub}")
        for tag,d in [(2,1),(5,-1)]:
            from scipy.ndimage import label
            labels,count = label(a==tag)
            for k in range(1,count+1):
                y,x = np.where(labels==k)
                q = np.argmax(np.bincount(y))
                x = x[y==q]
                center = np.median(x)+.5
                half = min(.38*len(x),1.4)
                l.annotate("",(center+half*d,q+.5),(center-half*d,q+.5),arrowprops=dict(arrowstyle="->",color=ink,lw=1.6))
        b.set_aspect("equal"); b.axis("off")
        # Parallel projection. Each printed cell is a 1 x 1 x 3 cuboid, inserts lifted along +Z.
        def project(x,y,z):
            return x-.64*y,.22*x+.62*y+z
        def tone(t,amount):
            return np.clip(np.array(mpl.colors.to_rgb(cs[t]))*amount,0,1)
        faces = []
        for layer in (0,1):
            for y in range(7,-1,-1):
                for x in range(23,-1,-1):
                    t = a[y,x]
                    if t==0 or int(t in [3,4])!=layer: continue
                    z = 5.0*layer
                    ring = [(x,y),(x+1,y),(x+1,y+1),(x,y+1)]
                    bottom = [project(u,v,z) for u,v in ring]
                    top = [project(u,v,z+3) for u,v in ring]
                    for i,j,amt in [(0,1,.77),(3,0,.62)]:
                        neighbor = a[y-1,x] if i==0 and y>0 else a[y,x-1] if i==3 and x>0 else 0
                        if neighbor and int(neighbor in [3,4])==layer:
                            continue
                        faces.append(([bottom[i],bottom[j],top[j],top[i]],tone(t,amt)))
                    faces.append((top,tone(t,1)))
        polys,colours = zip(*faces)
        b.add_collection(PolyCollection(polys,facecolor=colours,edgecolor=colours,lw=.45))
        for (x,y),(w,h) in zip(r["module_origins"],C["module_wh_cells"]):
            u,v = project(x+w/2,y+h/2,3)
            b.plot([u,u],[v,v+2.0],ls=":",lw=1,color=ink)
        b.set_xlim(-4.8,25); b.set_ylim(-.5,15.0)
    legend(f,.055,.04)
    f.text(.625,.062,"右图沿 Z 提起两枚等效块，便于查看孔位。",fontsize=10,color=muted)
    save(f,"08_parts.png")
def explain():
    r = designs[-1]
    changed = read(REVIEW/"changes.json")
    raw = lines(REVIEW/"confirm.jsonl")
    f = figure("B 的局部函数究竟改变了哪里？",
       "保留同一组全局参数、负载和材料用量，分别删除局部项。黑框标记相对原设计改变标签的格子。",(12.8,7.5))
    grid = f.add_gridspec(3,2,left=.06,right=.957,bottom=.145,top=.78,width_ratios=[.95,1.2],hspace=.52,wspace=.27)
    ax = f.add_subplot(grid[:,1])
    values = []
    for i,(record,tit,key) in enumerate([(r,"原设计  ·  1 个局部核",""),
           (changed["B_no_basis"],"删除整个局部核  ·  改变 5 格","B_no_basis"),
           (changed["B_no_magnetic_residual"],"只删除磁材权重  ·  改变 2 格","B_no_magnetic_residual")]):
        g = f.add_subplot(grid[i,0])
        material(g,record,tit)
        for y,x in np.argwhere(np.array(record["labels"])!=np.array(r["labels"])):
            g.add_patch(Rectangle((x,y),1,1,edgecolor=ink,lw=1.3,facecolor="none"))
        values.append([results[ids[-1]]["fine"][e]["mean_mm"] if not key else
              next(t["mean_mm"] for t in raw if t["case"]==key and t["env"]==e) for e in VIEWS])
    for i,e in enumerate(VIEWS):
        bars = ax.barh(np.array([2,1,0])+.16*(1-2*i),np.array(values)[:,i],height=.3,
               color=[teal,blue][i],label=["参考地面","低摩擦"][i])
        ax.bar_label(bars,fmt="%.3f",fontsize=10,padding=5)
    ax.set_yticks([2,1,0],["原设计","去核","去磁材权重"])
    ax.set_xlim(0,.78);ax.set_axisbelow(True);ax.grid(axis="x",alpha=.2)
    ax.set_title("两种地面的净步长  ·  1/3 mm 网格")
    ax.set_xlabel("mm / 周期"); ax.legend(ncol=2,loc="upper center",bbox_to_anchor=(.5,-.11))
    legend(f,.045,.025)
    save(f,"09_ablation.png")

if __name__=="__main__":
    model(); stress(); gait(); parts(); explain()
