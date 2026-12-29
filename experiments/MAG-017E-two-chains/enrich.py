"""Derived kinematics and load evidence. Never read scores from failed runs. No solver calls."""
from paths_e import E, L, S, SCREEN, JOBS, get_run, D, check_core
from pathlib import Path
import numpy as np
import csv, json, sys, hashlib, shutil, time
from screen_batch import LOCAL, ROOT, CODES, locked, bind, read, check_inputs, ROSTER, file_sha
from timing import rig_id
from stability import policy_id, contact
from forward_window_017d import inspect_steps
from motion_screen import _rigid,_markers
from summarize import report,case
from phase_views import extract
from plot_screen import plot
from build import validate_lattice

DEST=SCREEN
RUN=LOCAL/'runs'

def emit(path,data):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(data,indent=1,ensure_ascii=False,allow_nan=False,
        default=lambda n:n.tolist())+'\n',encoding='utf8')
def save_csv(path,rows,keys=None):
    path.parent.mkdir(exist_ok=True,parents=True)
    if not rows and not keys:return
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys or list(rows[0]));w.writeheader();w.writerows(rows)
def rows(path):
    with path.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def native_records(lines,label):
    tag=b'M17 '+label.encode()+b' '
    return np.stack([np.fromstring(x[len(tag):],sep=' ') for x in lines if x.startswith(tag)])
def integral(data):
    return ((data[1:]+data[:-1])/2).sum(axis=0)
def close(u,v,tol=2e-8):
    np.testing.assert_allclose(u,v,atol=tol,rtol=0)
def trajectory(c):
    global DEST
    w=get_run(c)
    plan,ip=check_core()
    if c in CODES:
        DEST=SCREEN;meta=bind(w,plan,ip[c]);seed=ROSTER[c]
    else:
        from endpoint_e import validate_input
        DEST=S/'children'/c;DEST.mkdir(parents=True,exist_ok=True)
        meta,seed=validate_input(w)
    st=read(w/'status.json')
    assert st['state']=='AUDITED'
    row,cycles,works=case(w,c,seed,st)
    assert file_sha(w/'batch.log')==st['log_sha']==read(w/'process.json')['log_sha']
    assert read(w/'reserved.json')['sha_java']==meta['sha_java'] and read(w/'process.json')['rc']==0
    obs=read(LOCAL/'monitor'/c/'progress.json' if c in CODES else w/'observed.json')
    assert obs['cores']==[8] and (obs['exit_code']==0 or (c=='B0' and (w/'window_recovery.json').exists() and st['log_sha']==read(w/'window_recovery.json')['log_sha'])) and obs['version_61'] and obs['done_marker']
    assert (w/'compile.log').exists() and (w/'Robot17.class').is_file()
    buf=(w/'batch.log').read_bytes()
    lines=buf.splitlines()
    assert [l.split()[1] for l in lines if l.startswith((b'M17 START ',b'M17 SOLVED ',b'M17 DONE '))]==[b'START',b'SOLVED',b'DONE']
    step=inspect_steps(buf.decode('gb18030',errors='replace').splitlines())
    assert step['ok'] and step['evidence']['records'] in (1200,1201)
    assert step==read(w/'steps.json')
    assert read(w/'steps.json')['ok']
    a=read(w/'motion.json')
    assert a['stability']['policy_id']==policy_id()==read(LOCAL/'policy.json')['id']
    t,mag,raw=[native_records(lines,k) for k in ('DATA','MAG','NODE')]
    assert t.shape==(1201,22) and mag.shape==(1201,14) and len(raw)==1201
    close(t[:,0]*1000,np.arange(1201),1.e-5);close(mag[:,0],t[:,0]);close(raw[:,0],np.arange(1201))
    with np.load(w/'audit_mesh.npz',allow_pickle=False) as z:g=dict(z)
    validate_lattice(g)
    u=raw[:,1:].reshape(len(t),3,-1).transpose(0,2,1)*1e-6
    assert abs(u[0]).max()==0
    cm=t[:,2:5]*1.e3/t[:,1,None]
    derived=(u+g['x']).transpose(0,2,1)@(g['mass']/g['mass'].sum())
    close(cm,derived,1.e-6)
    close(np.diff(cm[300::150,0]),[r['dx_mm'] for r in cycles])
    close(cm[-1,0]-cm[300,0],row['S6_mm'])
    close(derived[-1,0]-derived[300,0],row['S6_mm'],2e-6)
    W=9.81*t[:,1]
    r=t[:,7]/W
    vy=t[:,15]/t[:,1]*1000
    cop=np.divide(t[:,9]*1e3,t[:,7],out=np.full(len(t),np.nan),where=r>.01)
    low=np.divide(t[:,8],t[:,7],out=np.full(len(t),np.nan),where=r>.01)
    support=integral(r[600:])/600
    expected=1+(vy[1200]-vy[600])/5886.-integral((mag[600:,2]+mag[600:,5])/W[600:])/600
    close([support,expected],[row['steady_support_mg'],row['momentum_support_mg']])
    # Independently scan every cross-boundary driven window at its later endpoint.
    metric=a['stability']['metrics']
    rise=np.zeros(len(t));move=rise.copy();dvy=rise.copy();flags=[]
    for i in range(300,1201):
        q=slice(i-6,i)
        rise[i]=max(0.,r[i]-min(r[q]))
        dvy[i]=max(abs(vy[i]-vy[q]))
        use=(r[q]>=.10)&(r[i]>=.10)&((r[q]>=2.)|(r[i]>=2.))
        if np.any(use):move[i]=np.max(abs(cop[i]-cop[q][use]))
        if r[i]>3 or rise[i]>2 or move[i]>40 or r[i]<=1e-8:flags.append(i)
    close([max(r[300:]),max(rise),max(move),max(dvy),integral(np.maximum(0,r[300:]-2.))],
          [metric[k] for k in ['peak_bw','rise_bw','loaded_shift_mm','max_abs_dvy_mm_s','excess_2bw_ms']])
    for i in flags:assert any(e['first_ms']<=i<=e['last_ms'] for e in a['stability']['events'])
    frame=read(w/'field_diagnostics.json')
    close(frame['cycles_mm'],np.diff(cm[300::150,0]))
    assert row['eligible']==(not a['pending'] and not a['failed'])
    if not (DEST/(c+'_ends.csv')).exists():extract(w,DEST)
    ends=np.loadtxt(DEST/(c+'_ends.csv'),skiprows=1,delimiter=',')
    close(ends[:,0],np.arange(1201))
    vertices=g['shell_markers_mm']
    floor=np.full(len(t),np.inf)
    track=_markers(g,vertices,u)
    for k in range(0,len(t),12):
        stop=min(len(t),k+12)
        floor[k:stop]=track(k,stop)[:,:,1].min(1)
    close(min(floor),a['minimum_shell_y_mm'])
    pcb=_rigid(g,g['pcb_markers_mm'],u)[0]
    roll=np.degrees(np.unwrap(np.arctan2(pcb[:,2,1],pcb[:,1,1])))
    pitch=np.degrees(np.unwrap(np.arctan2(pcb[:,1,0],pcb[:,0,0])))
    close(abs(roll).max(),a['peak_roll_deg'])
    tq=np.loadtxt(w/'torque.csv',delimiter=',',skiprows=1)
    core=np.loadtxt(w/'core_forces.csv',delimiter=',',skiprows=1)
    close(core[:,1:4]+core[:,4:7],mag[:,1:4],6e-7)
    close(tq[:,5],tq[:,1]+tq[:,2]);close(tq[:,6],tq[:,3]+tq[:,4])
    for field in ['rotate_net_uJ','stretch_net_uJ','gradient_net_uJ','gradient_trapezoid_net_uJ','source_net_uJ','delta_mB_net_uJ']:
        for part in ['1','2','both']:
            ws={v['window']:v[field] for v in works if v['core']==part}
            close(ws['all6'],sum(ws[str(i)] for i in range(1,7)),1.e-6)
    # A small, full-time trace. No raw model and no time interpolation.
    signals=np.column_stack([np.arange(len(t)),cm,ends[:,1:],r,cop,low,vy,roll,pitch,floor,t[:,10],mag[:,1]+mag[:,4],mag[:,2]+mag[:,5],mag[:,4:7],core[:,1:],tq[:,1:],rise,move,dvy])
    names='ms X_mm Y_mm Z_mm lowX_mm lowY_mm lowZ_mm highX_mm highY_mm highZ_mm r_bw cop_mm lowShare vy_mm_s roll_deg pitch_deg floor_mm frX_N magX_N magY_N batX_N batY_N batZ_N F1x_N F1y_N F1z_N F2x_N F2y_N F2z_N direct1_mNm direct2_mNm grad1_mNm grad2_mNm direct_mNm grad_mNm rise_bw transfer_mm dvy_mm_s'.split()
    assert len(names)==signals.shape[1]
    out=DEST/'signals';out.mkdir(exist_ok=True)
    with (out/(c+'.csv')).open('w',encoding='utf8',newline='') as f:
        writer=csv.writer(f);writer.writerow(names)
        writer.writerows([('' if np.isnan(v) else format(v,'.10g')) for v in x] for x in signals)
    (L/'traces').mkdir(parents=True,exist_ok=True)
    np.savez_compressed(L/'traces'/(c+'.npz'),data=t,mag=mag,roll=roll,pitch=pitch,floor=floor)
    def section(i,j,cy,kind):
        q=slice(i,j+1);dx=cm[j,0]-cm[i,0]
        lo,hi=ends[j,[1,4]]-ends[i,[1,4]]
        loaded=integral(t[q,7])
        share=integral(t[q,8])/loaded if loaded>1.e-12 else None
        return dict(code=c,cycle=cy,segment=kind,start_ms=i,end_ms=j,dx_mm=dx,
              backtrack_mm=np.maximum(-np.diff(cm[q,0]),0).sum(),low_dx_mm=lo,high_dx_mm=hi,
              low_dy_mm=ends[j,2]-ends[i,2],high_dy_mm=ends[j,5]-ends[i,5],low_support=share,
              normal_mNs=loaded,friction_mNs=integral(t[q,10]),magnetic_mNs=integral(mag[q,1]+mag[q,4]),
              battery_x_mNs=integral(mag[q,4]),battery_y_mNs=integral(mag[q,5]),
              cop_start=None if np.isnan(cop[i]) else cop[i],cop_end=None if np.isnan(cop[j]) else cop[j],
              peak_bw=max(r[q]),pitch_change=pitch[j]-pitch[i])
    parts=[section(0,300,0,'preload'),section(270,300,0,'tail'),section(300,1200,0,'all6')]
    for j in range(6):
        i=300+150*j
        parts.append(section(i,i+150,j+1,'cycle'))
        for a0,b0 in zip([0,37,75,112],[37,75,112,150]):parts.append(section(i+a0,i+b0,j+1,'quarter'))
        v=cm[i:i+151,0];dd=np.maximum.accumulate(v)-v
        z=int(np.argmax(dd));h=int(v[:z+1].argmax())
        if h<z:parts.append(section(i+h,i+z,j+1,'largest_retreat'))
    save_csv(out/(c+'_segments.csv'),parts)
    check=dict(code=c,settings=meta,sha_log=st['log_sha'],status=st['state'],motion=a['route'],steps=read(w/'steps.json'),
          actual_cores=obs['cores'],duration_s=obs['elapsed_s'],batch_s=st['seconds'],solver_s=obs['solve_s'],
          peak_mib=obs['peak_mib'],tree_peak_mib=obs['peak_tree_mib'],frames=dict(DATA=len(t),MAG=len(mag),NODE=len(raw)),
          jacobian=a['jacobian'],tests=a['checks'],rigid_rms=a['rigid_rms_mm'],rigid_peak=a['rigid_peak_mm'],
          rigid_volume_error=a['device_volume_error'],min_shell_y_mm=min(floor),shell_min_ms=int(floor.argmin()),
          cm_error=a['cm_error_mm'],max_abs_roll_ms=int(abs(roll).argmax()),
          pre_0_269_peak=max(r[:270]),pre_0_269_at=int(np.argmax(r[:270])),pre_270_299_peak=max(r[270:300]),
          sampled_absence_ms=np.flatnonzero(r[300:]<=1.e-8)+300,summary=metric)
    emit(out/(c+'_audit.json'),check)
    return row,a,parts,signals,track

def event_pages(c,a,s,track):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import FontProperties
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
                         'axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    ink='#173246';green='#08786e';red='#bf4a24';blue='#3364a0';grey='#577281'
    folder=DEST/'events';folder.mkdir(exist_ok=True)
    events=list(a['stability']['events'])
    if not a['checks']['preload_settled']:events.append(dict(first_ms=270,last_ms=299,reason='preload_tail'))
    index=[]
    for no,e in enumerate(events,1):
        i,j=e['first_ms'],e['last_ms'];start=max(0,i-12);end=min(1200,j+12)
        q=slice(start,end+1);t=s[q,0]
        k=e.get('peak_ms',i);when=sorted(set([start,i,k,j,end,(i+j)//2]))
        if len(when)>5:when=sorted(set([start,i,k,j,end]))
        if len(when)<5:when=sorted(set(when+np.linspace(start,end,5,dtype=int).tolist()))
        if len(when)>5:when=sorted(set([start,(start+i)//2,k,(j+end)//2,end]))
        name=f'{c}_{no:02d}'
        fig=plt.figure(figsize=(11.6,6.1),facecolor='white')
        grid=fig.add_gridspec(3,3,left=.068,right=.977,bottom=.238,top=.834,hspace=.58,wspace=.33)
        fig.text(.035,.93,f'{c}  /  事件 {no:02d}       {i}–{j} ms',weight='bold',fontsize=17,color=ink)
        fig.text(.035,.89,e['reason'].replace(',','   ·   '),fontsize=10,color=grey)
        fig.text(.97,.93,'1 ms 仿真采样   |   橙色带为合并后的越限窗口',fontsize=10,ha='right',color=grey)
        def chart(z,title,traces):
            ax=fig.add_subplot(grid[z//3,z%3])
            ax.set_title(title,loc='left',fontsize=10,color=ink)
            ax.axvspan(i-.35,j+.35,alpha=.13,color=red);ax.grid(axis='y',lw=.35,color='#a9beca')
            for x,clr,lab in traces:ax.plot(t,x,color=clr,label=lab,marker='.' if len(t)<50 else '',lw=1.3,ms=3)
            if len(traces)>1:ax.legend(loc='best',fontsize=7,ncol=len(traces),framealpha=.8)
            ax.set_xlim(start,end);ax.tick_params(labelsize=7,colors=grey,pad=1,length=2)
            return ax
        ax=chart(0,'法向力 / 自重',[(s[q,10],green,'')]);ax.axhline(3,color=red,ls='--',lw=.7)
        ax=chart(1,'承重中心参考 X（mm）',[(s[q,11],blue,'')]);ax.set_ylim(-3,103)
        chart(2,'相对窗口首帧的 X 位移（mm）',[(s[q,h]-s[start,h],col,l) for h,col,l in [(1,ink,'质心'),(4,green,'低 X'),(7,red,'高 X')]])
        chart(3,'质心竖直速度（mm/s）',[(s[q,13],blue,'')])
        chart(4,'两端平均高度（mm）',[(s[q,5],green,'低 X'),(s[q,8],red,'高 X')])
        chart(5,'PCB 姿态（°）',[(s[q,14],blue,'侧倾'),(s[q,15],green,'俯仰')])
        chart(6,'X 向力（mN）',[(s[q,17]*1000,green,'摩擦'),(s[q,18]*1000,red,'磁力')])
        chart(7,'外壳最低 Y（mm）',[(s[q,16],green,'')]).axhline(0,color=ink,lw=.6)
        chart(8,'绕 Z 力矩（mN·m）',[(s[q,33],green,'直接'),(s[q,34],red,'梯度')])
        xyz=[track(h,h+1)[0] for h in when]
        low=min(0.,min(p[:,0].min() for p in xyz));high=max(100.,max(p[:,0].max() for p in xyz))
        for col,(h,p) in enumerate(zip(when,xyz)):
            ax=fig.add_axes([.035+col*.944/len(when),.047,.90/len(when),.143])
            ax.scatter(p[:,0],p[:,1],s=.13,lw=0,alpha=.20,color=ink)
            ax.scatter(s[h,[4,7]],s[h,[5,8]],color=[green,red],s=8,lw=0)
            ax.axhline(0,color=ink,lw=.55)
            ax.set(xlim=(low,high),ylim=(-1,max(21.,s[q,5].max()+11,s[q,8].max()+11)),aspect='equal')
            ax.axis('off');ax.set_title(f'{h} ms',fontsize=8,color=ink,pad=1)
        fig.text(.04,.021,'时轴为绝对毫秒。下排为同尺度外壳侧投影，圆点为两端标记区中心。承重中心在极低载荷时留空。',color=grey,fontsize=8)
        fig.savefig(folder/(name+'.png'),dpi=122);plt.close(fig)
        index.append(dict(code=c,event=no,begin_ms=start,end_ms=end,first_flag=i,last_flag=j,reason=e['reason'],frames=','.join(map(str,when)),image='events/'+name+'.png'))
    if index:save_csv(folder/(c+'_index.csv'),index)
def enrich(c):
    assert read(get_run(c)/'status.json')['state']=='AUDITED'
    if c in CODES:
        SCREEN.mkdir(exist_ok=True,parents=True)
        table=report(RUN,SCREEN)
        assert all(r['state']!='REPORT_REJECTED' for r in table.values())
    r,a,p,s,track=trajectory(c)
    event_pages(c,a,s,track)
    if c in CODES:plot(DEST,RUN)
    print(c,r['route'],r['failed'],'S6',r['S6_mm'],'support',r['steady_support_mg'],r['momentum_support_mg'])
    print('peak & time',r['peak_bw'],r['peak_ms'],'rise',r['rise_bw'],'move',r['loaded_shift_mm'],'events',r['event_count'])
    print('cycles',[(round(x['dx_mm'],4),round(x['backtrack_mm'],3),round(x['peak_N_mg'],3)) for x in a['cycles']])
if __name__=='__main__':enrich(sys.argv[1])
