"""Register one scope hypothesis from the source before requesting target derivatives."""
from trial import *
from restart import NEXT,verify_export,restored
SOURCE,TARGET_ID=BASE
def tests(parent):
    return [r for p in sorted((OUT/'tests').glob('*.json')) if (r:=read(p))['base']==parent]
def best(parent):
    choices=[r['id'] for r in tests(parent) if r['eligible']]
    return max([parent]+choices,key=lambda t:result(t)['outputs'][0])
def rule():
    path1=NEXT/'hypothesis.json'
    if path1.exists():return read(path1)
    assert not gradfile(TARGET_ID,'D').exists()
    assert not any(r['kind']=='R' and r['label'].startswith(TARGET_ID) for r in ledger()['items'])
    source=best(SOURCE)
    keys=['local','core1','core2']
    rows=[]
    for test in tests(SOURCE):
        p=read(PLAN/(test['id']+'.json'))
        d={k:v[0] for k,v in p['parts'].items()}
        share=sum(abs(d.get(k,0)) for k in keys)/sum(abs(v) for v in d.values())
        rows.append(dict(trial=test['id'],accepted=test['eligible'],signed_D=d,share=share,gain=test['actual'][0],
                         q3_change=test['phase']['quarters'][2]-test['base_phase']['quarters'][2]))
    ok=any(r['accepted'] and r['share']>=.7 and r['signed_D']['local']>0 and sum(r['signed_D'][k] for k in keys[1:])>0 for r in rows)
    h=dict(registered=now(),mode='update_scope',source=SOURCE,source_winner=source,target=TARGET_ID,
        status='registered' if ok else 'no_source_support',evidence=rows,variables=keys,
        hypothesis='若稳定受载底面和两芯界面共同占有较大推进方向贡献，则限定这三块仍可能保留首步收益。两芯与底面没有分开消融。',
        selection='019 单个合格增益件中三块占绝对贡献至少七成，且底面与磁芯合计各为正。只迁移变量范围。',
        method='在目标自身末两周期均超过 0.5% 的承载片附近启用底面，避开窗口。两芯只在各自界面邻域变化。各方向由同一目标 D 梯度给出。胶和磁材分别补偿，允许两芯互换用量。',
        fixed=['Q','angles','window','mu','core count'],rms_mm=.022,noise_D=.003,
        predict='限定范围件通过独立验收，D 相对原件增益超过 0.003 mm/周期，第三四分之一周期质心位移增加。未预言首步超过全变量件。',
        failure='无稳定接触片、无法配对修复或目标 D 差分未核准则未检验。若失去资格或净增益不超噪声则未支持。只有超过本地更新 0.003 才记首步优势。',
        applicability='仅限同谱系双芯、同一驱动与 ABS。非轮廓照搬，不外推到其他地面、材料或收敛成本。',extra_forward=1,extra_reverse=0)
    put(path1,h);log('frozen source hypothesis',h['status'],source)
    return read(path1)

def decision():
    p=NEXT/'hypothesis.json';h=read(p)
    trials=tests(TARGET_ID);m={x['id'].split('_')[-1]:x for x in trials}
    state='untested'
    if 'scope' in m and 'local' in m:
        a,b=m['scope'],m['local']
        diff=a['actual'][0]-b['actual'][0]
        q=a['phase']['quarters'][2]-a['base_phase']['quarters'][2]
        state=('benefit_and_first_step_advantage' if b['eligible'] and diff>.003 else 'benefit_only') if a['eligible'] else 'unsupported'
        more=dict(scope_minus_local=diff,scope_gain=a['actual'][0],eligible=a['eligible'],q3_change=q,mechanism_supported=q>0)
    else:more={}
    put(NEXT/'rule.json',dict(h,validation=state,comparison=more,frozen_hash=digest(h)))
    return state

def compare():
    h=rule()
    p=OUT/'queue.json'
    if not p.exists():
        left=14-ledger()['F'];extra=h['source_winner']
        # One relinearisation, only if it tests actual continuation and still protects target controls.
        continue_once=extra!=SOURCE and left>=7 and 12-ledger()['R']>=2
        todo=[TARGET_ID]+([extra] if continue_once else [])
        put(p,dict(registered=now(),targets=todo,hypothesis_hash=digest(h),physics=physics,
              exercise='D only for target and one continuation. Verify each full-space direction centrally. No adaptive reruns.'))
    todo=read(p)['targets']
    assert read(p)['hypothesis_hash']==digest(h)
    for t in todo:
        if t!=TARGET_ID:
            verify_export(t)
            # Require the separately read physical array to equal the trial that actually ran.
            assert hashes(restored(t)[1])==hashes(fields(t)[1])
    pool2(lambda t:reverse(t,['D']),todo)
    for tag in todo:
        kind='local' if tag==TARGET_ID else 'next'
        gs=grads(tag,['D'])
        s=Space(tag,gs)
        A=s.plan(kind)
        check=verify_pair(tag,A)
        if 'D' not in check['verified']:continue
        jobs=[A]
        if tag==TARGET_ID and h['status']=='registered':
            restricted=Space(tag,gs,h['variables'])
            if 'local' in restricted.keys:
                proposal=restricted.plan('scope',target=A['rms'])
                if .9<proposal['rms']/A['rms']<1.1:jobs.append(proposal)
        pool2(judge,jobs)
    return decision()

def recommendation():
    a=best(SOURCE);source=best(a) if a!=SOURCE else SOURCE
    return [source,best(TARGET_ID)]
def deliver():
    for t in BASE+[r['id'] for p in sorted((OUT/'tests').glob('*.json')) if (r:=read(p))['eligible']]:
        if not (NEXT/t/'proof.json').exists():verify_export(t)
    put(NEXT/'selection.json',dict(recommended=recommendation(),recompute=NAMES,
        evidence='restarted only if hashes pass. Continued performance requires a new independent positive accepted trial.',
        continuation=[r['id'] for r in tests(best(SOURCE)) if r['eligible'] and best(SOURCE)!=SOURCE]))
