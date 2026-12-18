"""Fresh Python-only spot checks of the original-integral evaluator."""
from pathlib import Path
import sys,json,time
from fractions import Fraction
import mpmath as mp
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
N=ROOT/'numerics';sys.path.insert(0,str(N))
import direct as H
rows=[json.loads(x) for x in (N/'results.jsonl').read_text().splitlines()]
requests=[('T','W+','3/10','3/2',(0,-1,1,2)),('T','W-','-1/5','-3',(-1,-1,0,3)),('T','W1','3/5','1/3',(0,-1,1,1)),('B','W1','3/5','1/3',(1,1))]
mp.mp.dps=50
conv=lambda s:mp.mpf(Fraction(s).numerator)/Fraction(s).denominator
out=[]
for kind,W,e,d,t in requests:
 old=next(r for r in rows if r['kind']==kind and r['W']==W and r['eps']==e and r['dl']==d and tuple(r['t'])==t and (kind=='B' or r['P']=='P1'))
 start=time.time()
 if kind=='T':x,_=H.T(*t,mp.mpf(12),mp.mpf(4),conv(e),conv(e)*conv(d))
 else:x=H.bubble(*t,conv(e),conv(d))
 oldval=mp.mpc(*map(mp.mpf,old['val']))
 err=abs(x/oldval-1)
 out.append({'kind':kind,'window':W,'eps':e,'delta':d,'indices':t,'relative_difference':mp.nstr(err,15),'seconds':round(time.time()-start,2)})
 print(kind,W,mp.nstr(err,6),flush=True)
 assert err<mp.mpf('1e-40')
(ROOT/'checks/numcheck_fresh_direct_spotchecks.json').write_text(json.dumps({'python_dps':50,'checks':out,'all_pass':True,'full_scan_rerun':False},indent=2)+'\n')
