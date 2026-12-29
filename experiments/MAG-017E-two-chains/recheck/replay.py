"""Re-evaluate the step and time-index evidence only. No motion values are fabricated."""
from pathlib import Path
import argparse, csv, sys, json, hashlib, math

PIN={'B0_steps.csv':'827c31d30e2399020e45342f3a155060f0019f4c4b28ea29b945d9897e2f23ab',
     'B0_output_index.csv':'e077a4ee6d88684d4808d042bd4073fdc35c72de3ee021f05562176c2f87ead5',
     'B0_endpoint.json':'7ea52d09873e1d0f0ffe253cc9982306a24f1dd52ff0a6d18ec8a13bef0e1b32'}
def replay(root):
    if not __debug__:raise RuntimeError('use Python without -O')
    sys.path.append(str(root/'repro'))
    import forward_window_017d as fw
    def path(name):return root/'evidence'/name
    for name,pin in PIN.items():
        assert hashlib.sha256(path(name).read_bytes()).hexdigest()==pin,name
    def read(name):
        with path(name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
    s=read('B0_steps.csv');o=read('B0_output_index.csv')
    ev=json.loads(path('B0_endpoint.json').read_text(encoding='utf-8-sig'))
    assert len(s)==len(o)==1201 and ev['start_count']==ev['done_count']==ev['solved_count']==1
    assert ev['manifest']['fixture']['score_frames']==[300,1200] and ev['manifest']['end_s']==1.2
    assert ev['explicit_saved_properties']['tlist']==['range(0,0.001,1.200)']*2
    assert ev['frames']==dict(DATA=1201,MAG=1201,NODE=1201)
    columns='res jac sol order tfail nlfail'.split()
    lines=['Step Time Stepsize Res Jac Sol Order Tfail NLfail']
    for j,item in enumerate(s,1):
        assert int(item['step'])==j and float(item['dt_ms'])==1.
        assert abs(float(item['t_ms'])-j)<1e-6 and int(item['tfail'])==int(item['nlfail'])==0
        lines.append(' '.join([str(j),str(float(item['t_ms'])/1000),'.001']+[item[k] for k in columns]))
    for k,v in enumerate(o):
        assert int(v['frame'])==int(v['node_index'])==k
        assert float(v['data_s'])==float(v['mag_s']) and abs(float(v['listed_s'])-k/1000)<1e-15
        if k:
            assert v['step_line']==s[k-1]['line']
            assert int(v['step_line'])<=int(v['out_line'])<int(s[k]['line'])
    # Reconstruct ONLY the parser-facing metadata fields. No positions, forces or nodes.
    archive=fw.strict_steps(lines,expected=1200)
    assert not archive['ok'] and archive['first_issue']['kind']=='incomplete_or_extra_step_count'
    lines=['M17 START 0.001 1.200']+lines+['M17 SOLVED time_only']
    for v in o:
        for tag,key in [('DATA','data_s'),('MAG','mag_s'),('NODE','node_index')]:
            lines.append('M17 '+tag+' '+v[key]+' index_only')
    lines.append('M17 DONE time_only')
    w=fw.inspect_steps(lines)
    assert w['ok'] and w['notice']==fw.NOTE
    assert float(o[1200]['data_s'])==1.2
    assert sum(i['out_kind']=='separate' for i in o)==171
    return dict(source='zheng1524/comsol@594f972ab70ba9add8d24db02f9e68dd8d5e8a52',
        case='B0',scope='published time and index evidence only',solver_launches_by_this_tool=0,
        previous_verdict=archive['first_issue']['kind'],new_time_verdict=w['reason'],notice=w['notice'],
        internal_steps=len(s),internal_end_ms=float(s[-1]['t_ms']),tfail=0,nlfail=0,
        max_displayed_step_time_error_ms=max(abs(float(x['t_ms'])-k) for k,x in enumerate(s,1)),
        separate_out_count=sum(i['out_kind']=='separate' for i in o),
        first_score_s=float(o[300]['data_s']), **w['evidence']['output_window'],
        motion_audited_here=False,S6_mm=None,peak_bw=None,policy_route=None)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('release',type=Path,nargs='?',
                default=Path(__file__).resolve().parent.parent/'MAG-017D-stability')
    print(json.dumps(replay(p.parse_args().release),indent=2,allow_nan=False))
