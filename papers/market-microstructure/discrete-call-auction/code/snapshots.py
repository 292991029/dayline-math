"""Offline diagnostic for matched opening snapshots. No broker API or network.
Input is a documented normalised CSV, not the exchange wire format.
"""
import csv
from datetime import datetime
from fractions import Fraction
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from support import Snapshot, compatible, support, moment_bounds

FIELDS = ('case symbol quote_time x3_time x4_time low_cent high_cent prev_cent p_cent '
          'matched sell_minus_buy buy_qty sell_qty buy_avg sell_avg buy_error sell_error '
          'limit_cent order_qty').split()


def initial_range(q, r, k, high, size):
    """No X3/X4 totals. Only when previous == virtual, both price models pooled."""
    if k==0:
        x=min(size,max(r,0))
        return x,x
    if r>0:
        return min(size,r),size
    if not r or (r%100==0 and k<high):
        return 0,size
    return min(size,q%100 or 100),size


def compute(row):
    if None in row or any(row.get(k) in (None,"") for k in FIELDS):
        raise ValueError("缺列或缺值")
    raw=[row[k] for k in ['quote_time','x3_time','x4_time']]
    times=[datetime.fromisoformat(v) for v in raw]
    if len(set(raw))!=1 or any(t.tzinfo is not None for t in times):
        raise ValueError("时间错位或时区格式有误")
    t=times[0]
    if not 9*60+15 <= t.hour*60+t.minute < 9*60+25:
        raise ValueError("不在所选开盘时段")
    lo,hi,prev,p,Q,R,Tb,Ta,limit,size=(int(row[k]) for k in
        'low_cent high_cent prev_cent p_cent matched sell_minus_buy buy_qty sell_qty limit_cent order_qty'.split())
    if not (0<lo<=prev<=hi and lo<=p<=limit<=hi and Q>0 and size>0 and size%100==0):
        raise ValueError("价带、前收、正匹配量或试单单位有误")
    if min(Tb,Ta)<=0 or Tb%100 or (Q+max(-R,0))%100:
        raise ValueError("总量或可成交买量与百股申报假设冲突")
    n=Tb//100
    U=moment_bounds(n,row['buy_avg'],row['buy_error'],Fraction(p,100))
    V=moment_bounds(Ta,row['sell_avg'],row['sell_error'],Fraction(p,100))
    j,h,k=p-lo,hi-p,limit-p
    out={}
    for label,u,v in [('totals',(-j*n,h*n),(-j*Ta,h*Ta)), ('four',U,V)]:
        s=Snapshot(j,h,100,Q,R,Tb,Ta,u,v,prev-p)
        modes=sorted(compatible(s))
        info={'models':modes}
        if modes:
            ans=support(s,k,size)
            if ans.bounds is None:
                raise ArithmeticError('相容旧簿却无追加结果')
            info.update(fill=ans.bounds,gross_cent=ans.gross_ticks(p))
        out[label]=info
    if not set(out['four']['models']) <= set(out['totals']['models']):
        raise ArithmeticError('增加均价后出现新模型')
    if prev==p:
        out['virtual_fill']=initial_range(Q,R,k,h,size)
    if out['four']['models']:
        a,b=out['four']['fill']
        c,d=out['totals']['fill']
        if not c<=a<=b<=d:
            raise ArithmeticError('增加价矩后数量范围扩大')
        out['saved_by_avg']=d-c-b+a
        if prev==p:
            e,f=out['virtual_fill']
            if not e<=c<=d<=f:
                raise ArithmeticError('增加总量后数量范围扩大')
            out['saved_by_four']=f-e-b+a
    return out


def run(rows):
    seen=set()
    for row in rows:
        key=tuple(row.get(k) for k in ('symbol','quote_time','limit_cent','order_qty'))
        label={'case':row.get('case'),'symbol':row.get('symbol'),'ts':row.get('quote_time')}
        try:
            if key in seen:
                raise ValueError('重复快照与试单')
            result=compute(row)
            seen.add(key)
            state='compatible' if result['four']['models'] else 'incompatible'
            yield dict(label,status=state,**result)
        except (ValueError,ZeroDivisionError) as exc:
            yield dict(label,status='invalid',reason=str(exc))


def demo():
    stamp='2025-12-18T09:20:00.000'
    values=['demo','SYNTH',stamp,stamp,stamp,'900','1100','1000','1000','2000','99',
            '2000','2099','10.0010','10.0000','0.00005','0.00005','1002','2000']
    rows=[dict(zip(FIELDS,values,strict=True))]
    for name,changes in [('zero',{'limit_cent':'1000'}),('badtime',{'x4_time':stamp[:-1]+'1'}),
                         ('missing',{'buy_avg':''}),('inconsistent',{'buy_avg':'8.99'}),
                         ('prev',{'prev_cent':'999'}),('duplicate',{})]:
        rows.append(dict(rows[0],case=name,symbol=name if name!='duplicate' else 'SYNTH',**changes))
    return rows


def main():
    if len(sys.argv)==1:
        if not __debug__:raise SystemExit('Use Python without -O')
        cases=list(run(demo()))
        d=cases[0]
        assert d['four']['fill']==(1999,2000)
        assert d['four']['gross_cent']==(2002000,2002998)
        assert d['virtual_fill']==(99,2000) and d['saved_by_four']==1900
        assert cases[1]['four']['fill']==(99,99)
        assert [v['status'] for v in cases]==['compatible','compatible','invalid',
            'invalid','incompatible','compatible','invalid']
        assert 'virtual_fill' not in cases[5]
        print(json.dumps(d,ensure_ascii=False))
        print("Seven synthetic cases passed. No historical feed was loaded.")
    elif sys.argv[1:]==['--template']:
        writer=csv.DictWriter(sys.stdout,fieldnames=FIELDS,lineterminator='\n')
        writer.writeheader()
        writer.writerow(demo()[0])
    elif len(sys.argv)==2:
        with Path(sys.argv[1]).open(encoding='utf-8-sig',newline='') as src:
            reader=csv.DictReader(src)
            if reader.fieldnames!=FIELDS:raise SystemExit("Header mismatch. Use --template.")
            for obj in run(reader):
                print(json.dumps(obj,ensure_ascii=False))
    else:
        raise SystemExit("snapshots.py [--template | input.csv]")


if __name__=='__main__':
    main()
