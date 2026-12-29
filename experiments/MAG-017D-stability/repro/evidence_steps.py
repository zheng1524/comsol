"""Re-read pinned logs and export only numeric step records. No solver calls."""
from pathlib import Path
from step_audit import _header, _record, inspect_steps
import argparse, json, re, csv, unicodedata, hashlib
from history import review
ROOT=Path(__file__).resolve().parent
LOCAL=ROOT/'local'
def parse(buf,n):
    try:lines=buf.decode('utf-8-sig').splitlines()
    except UnicodeError:lines=buf.decode('gb18030',errors='replace').splitlines()
    diag=inspect_steps(lines,expected=n)
    rows=[];cols=None;seen=False
    for i,line in enumerate(lines,1):
        if line.lstrip().startswith('M17 START '):seen=True
        if line.lstrip().startswith('M17 SOLVED '):break
        if not seen or len(line)>2048:continue
        line=unicodedata.normalize('NFKC',line).replace('\ufeff','').strip(' \t\r\n|').replace('|',' ')
        check=_header(line)
        if check is not None:
            assert check
            cols=check
            continue
        parts=line.split()
        if not cols or len(parts)<9 or not parts[0].isdigit() or int(parts[0])==0:continue
        try:row=_record(parts,cols,i)
        except (ValueError,IndexError):continue
        assert row['step']==len(rows)+1
        rows.append(row)
    assert len(rows)==diag['evidence']['records'] and rows[-1]==diag['evidence']['last']
    return diag,rows
def write(file,data):
    file.parent.mkdir(parents=True,exist_ok=True)
    with file.open('w',encoding='utf-8-sig',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def legacy(prior):
    old=review(prior)
    assert old==read(LOCAL/'plan.json')['history']
    data=[]
    for name,item in old['runs'].items():
        if not item['verified']:continue
        buf=(prior/'local'/'batch'/name/'batch.log').read_bytes()
        assert hashlib.sha256(buf).hexdigest()==item['expected_sha256']
        diag,rows=parse(buf,960)
        assert diag['evidence']==item['evidence'] and not diag['first_tfail']
        assert rows[550]==diag['first_retiming'] and rows[550]['nlfail']==1
        data.extend(dict(code=name,**r) for r in rows if 540-1e-6<=r['t_ms']<=561+1e-6)
    if data:write(LOCAL/'old_steps.csv',data)
    print('Pinned records, 540-561 ms',len(data))
def current(code):
    d=LOCAL/'runs'/code
    status=read(d/'status.json')
    assert status['state'] in ('AUDITED','STOPPED')
    buf=(d/'batch.log').read_bytes()
    assert hashlib.sha256(buf).hexdigest()==read(d/'process.json')['log_sha']
    diag,rows=parse(buf,1200)
    if status['state']=='AUDITED':
        assert diag['ok'] and len(rows)==1200
    write(LOCAL/'report'/'signals'/(code+'_steps.csv'),rows)
    print(code,len(rows),diag['reason'],rows[-1])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prior',type=Path)
    p.add_argument('--code',choices=['B0','C0','D0','N0','G0','R0','H0'])
    args=p.parse_args()
    if args.prior:legacy(args.prior)
    if args.code:current(args.code)
