import sqlite3, json, sympy as sp, pickle, sys
ep,dl,k1,k2=sp.symbols('ep dl k1 k2'); loc={'ep':ep,'dl':dl,'k1':k1,'k2':k2}
def readZ(d):
    meta=json.load(open(d+'/meta.json')); Z=meta['Z']
    c=sqlite3.connect(d+'/results/kira.db')
    row={int(a):cs for (a,cs) in c.execute('select ARRAYID,COEFFICIENT from EQUATION where ID=?',(str(Z),))}
    assert row[Z]=='1'
    return {a:sp.factor(sp.sympify(cs.replace('^','**'),locals=loc)) for a,cs in row.items() if a!=Z}
res={'pp':readZ('pp2'),'pm':readZ('pm2')}
pickle.dump(res,open('Zcoeffs.pkl','wb'))
for k,v in res.items():
    for a,c in v.items(): print(k,'F%d'%a,':',c)
