"""Read-only, header-aware COMSOL 6.1 forward step audit. No solver calls.

Decoding and checking completion, exports and inputs belong to the caller.
The 1 ms internal steps must be verified independently of output samples.
Counters are evidence from the log. They do not identify a physical cause.
"""
import math
import re
import unicodedata

_COLUMNS = {
    'step': ('步','步数','步号','步序号','步编号','时间步编号','步次','步序'),
    'time': ('时间','时刻'),
    'stepsize': ('步长','时间步长','时步大小','时间步大小'),
    'res': ('残差','残差数','残差次数'),
    'jac': ('雅可比','雅可比数','雅可比矩阵','雅可比次数'),
    'sol': ('解','解数','求解','求解数','解次数'),
    'order': ('阶','阶数','精度阶数'),
    'tfail': ('时间失败','时间步失败','时间步进失败','时间步失败数','时步失败','时间失败数','时间步失败次数','t失败'),
    'nlfail': ('非线性失败','非线性失败数','非线性迭代失败','非线性失败次数','非线性迭代失败次数','nl失败')
}
_NAMES = {s:key for key,aliases in _COLUMNS.items() for s in (key,)+aliases}
_INT = re.compile(r'[0-9]{1,12}')
_NUM = re.compile(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?')
_OUT = re.compile(r'(?<=[0-9-])(?:out|输出)$', re.I)
_MARK = {'out', '输出', '-out', '-输出'}


def _header(s):
    """Only accept a self-identifying time-step table. Do not guess counter columns."""
    if not re.match(r'^(?:step\b|步|时间步)', s, re.I):
        return None
    s = re.sub(r'\bstep\s+size\b','stepsize',s.lower())
    s = re.sub(r'(?<=\S)\s*[\[(]s[\])]', '', s)
    cols=[_NAMES.get(x.strip('#:'),x) for x in s.split()]
    if cols[:1]!=['step'] or not any(x in cols for x in ('time','stepsize','nlfail','tfail')):
        return None
    # An unknown/translated header cannot borrow a previous column layout.
    if cols[:3]!=['step','time','stepsize'] or any(cols.count(x)!=1 for x in _COLUMNS):
        return False
    return {k:cols.index(k) for k in _COLUMNS}


def _number(x):
    if not _NUM.fullmatch(x):
        raise ValueError('not numeric')
    z=float(x.lower().replace('d','e'))*1000
    if not math.isfinite(z):
        raise ValueError('nonfinite time')
    return z


def _record(parts,cols,line):
    # out may follow the time, the step length, or appear as an independent marker.
    f=[_OUT.sub('',x) for x in parts if x.lower() not in _MARK]
    row={'line':line}
    for key,j in cols.items():
        if key in ('time','stepsize'):
            row['t_ms' if key=='time' else 'dt_ms']=_number(f[j])
        else:
            if not _INT.fullmatch(f[j]):
                raise ValueError('invalid integer field')
            row[key]=int(f[j])
    return row


def inspect_steps(lines,expected=1200):
    """Inspect one forward log, with the number of 1 ms steps supplied by the caller.

    Pass a sequence of decoded lines or one multiline string. Unrecognised headers,
    duplicate runs, missing steps and malformed records fail closed. No position-only
    interpretation of Tfail or NLfail is allowed.
    """
    if type(expected) is not int or expected<1:
        raise ValueError('expected must be the positive count of 1 ms steps')
    lines=lines.splitlines() if isinstance(lines,str) else list(lines)
    ev=dict(expected=expected,expected_dt_ms=1,headers=0,records=0,first_header=None,
            last=None,missing_or_ambiguous=None)
    r=dict(ok=False,reason='needs_offline_review',first_issue=None,first_tfail=None,
           first_nlfail=None,first_retiming=None,needs_offline_review=True,evidence=ev)
    def flag(kind,line=None,**more):
        if ev['missing_or_ambiguous'] is None:
            ev['missing_or_ambiguous']=dict(kind=kind,line=line,**more)
    starts=[i for i,x in enumerate(lines) if x.lstrip().startswith('M17 START ')]
    if len(starts)>1:
        flag('multiple_solves',starts[1]+1)
    begin=starts[0]+1 if starts else 0
    cols=None
    seen_zero=False
    last=None
    before_header=False
    detail=False
    for lineno,raw in enumerate(lines[begin:],begin+1):
        if raw.lstrip().startswith('M17 SOLVED '):
            break
        if len(raw)>2048 or raw.lstrip().startswith('M17 '):
            continue
        line=unicodedata.normalize('NFKC',raw).replace('\ufeff','').strip(' \t\r\n|')
        if not line:
            continue
        line=line.replace('|',' ')
        header=_header(line)
        if header is not None:
            detail=False
            if not header:
                flag('unknown_header',lineno)
                cols=None
                continue
            cols=header
            ev['headers']+=1
            if ev['first_header'] is None:
                ev['first_header']=dict(line=lineno,columns=cols)
            continue
        if re.match(r'^(Iter\b|迭代(?:次数|数)?\s)',line,re.I):
            detail=True
            continue
        fields=line.split()
        if len(fields)<3 or not _INT.fullmatch(fields[0]):
            continue
        # Step zero has an empty Order and possibly missing Tfail. It is not step one.
        if int(fields[0])==0 and len(fields)>=5 and fields[2].lower() in ('-','-out','-输出'):
            if seen_zero or last:
                flag('extra_initial_record',lineno)
            seen_zero=True
            continue
        if not cols:
            if len(fields)>=9 and _NUM.fullmatch(fields[1]):
                before_header=True
            continue
        try:
            rec=_record(fields,cols,lineno)
        except (ValueError,IndexError):
            # Detailed Newton rows are not accepted-step rows. A missed step is
            # still caught by the 1..expected continuity check below.
            if not detail:
                flag('unreadable_step_row',lineno)
            continue
        detail=False
        if rec['step']==0:
            if seen_zero or last or abs(rec['t_ms'])>1e-5:
                flag('unexpected_step_zero',lineno)
            seen_zero=True
            continue
        ev['records']+=1
        if rec['step']!=ev['records']:
            flag('missing_duplicate_or_unordered',lineno,step=rec['step'],expected_step=ev['records'])
        for name in ('tfail','nlfail'):
            old=last[name] if last else 0
            if rec[name]<old:
                flag('counter_reset',lineno,step=rec['step'])
            if rec[name]>old and r['first_'+name] is None:
                r['first_'+name]=dict(rec,previous_count=old)
        if abs(rec['dt_ms']-1.)>=1e-7 or abs(rec['t_ms']-rec['step'])>=1e-5:
            if r['first_retiming'] is None:
                r['first_retiming']=rec
        last=ev['last']=rec
    if not ev['headers']:
        flag('missing_or_unknown_header')
    elif before_header:
        flag('numeric_rows_before_header')
    if ev['missing_or_ambiguous'] is not None:
        r['first_issue']=ev['missing_or_ambiguous']
        # Do not assign solver failure counters if the column evidence is unclear.
        r.update(first_tfail=None,first_nlfail=None,first_retiming=None)
        return r
    found=[(v['line'],idx,why,v) for idx,(why,v) in enumerate((
        ('retiming',r['first_retiming']),('nonlinear_failure',r['first_nlfail']),
        ('time_failure',r['first_tfail']))) if v is not None]
    if found:
        _,_,r['reason'],r['first_issue']=min(found)
        r['needs_offline_review']=False
    elif ev['records']!=expected or last is None or abs(last['t_ms']-expected)>=1e-5:
        flag('incomplete_or_extra_step_count',observed=ev['records'],expected=expected)
        r['first_issue']=ev['missing_or_ambiguous']
    else:
        r.update(ok=True,reason='ok',needs_offline_review=False)
    return r
