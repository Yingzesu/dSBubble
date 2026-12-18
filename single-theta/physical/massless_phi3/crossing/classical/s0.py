import re,sympy as sp
s=open('massless_phi3_eps0_result.m').read()
t=s[s.find('"S" ->'):s.find('"Components"')]
# split orders
parts={}
for n in ['-3','-2','-1','0']:
    pass
body=re.sub(r'\s*\n\s*',' ',t[t.find('<|')+2:])
# find keys at top level
depth=0; keys=[]; 
i=0
segs=re.split(r'(?:^|, )\s*(-?\d) ->',body)
gmap={}
def rep(m):
    k=m.group(0)
    if k not in gmap: gmap[k]=sp.Symbol('G%d'%len(gmap))
    return str(gmap[k])
res={}
for idx in range(1,len(segs),2):
    n=int(segs[idx]); e=segs[idx+1]
    e=e.strip().rstrip(',').strip()
    if e.endswith('|>'): e=e[:-2]
    e=re.sub(r'\|>\s*,\s*$','',e)
    e=re.sub(r'GPL\[\{[^\}]*\}, [uv]\]',rep,e)
    e=e.replace('^','**').replace('Pi','pi').replace('Zeta[3]','zeta(3)').replace('Log[2]','log(2)').replace('[','(').replace(']',')')
    res[n]=sp.sympify(e,locals={**{str(v):v for v in gmap.values()},'I':sp.I})
import pickle
pickle.dump((res,{str(v):k for k,v in gmap.items()}),open('S.pkl','wb'))
d,u,v=sp.symbols('delta u v')
for n in res: print(n, len(sp.Add.make_args(sp.expand(res[n]))))
