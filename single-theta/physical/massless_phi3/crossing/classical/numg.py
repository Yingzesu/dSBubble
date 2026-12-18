import sys,pickle,subprocess; sys.path.insert(0,'.')
from sym import *
mons,Fs,gens,Gsym=pickle.load(open('step2.pkl','rb'))
PTS=[(sp.Rational(a),sp.Rational(b)) for a,b in [('7/2','3/2'),('5','2'),('11/3','5/4'),('9','7/3'),('13/2','11/10'),('3','5/2'),('17/4','3'),('20','4'),('8/3','6/5'),('15','17/2'),('6','9/5'),('41/10','13/4'),('33','2'),('5/2','21/20')]]
lines=[];keys=[]
for P in PTS:
    s={u:P[1]/P[0],v:1/P[1]}
    for g,(w,z) in Gsym.items():
        ww=[sp.nsimplify(a.subs(s)) for a in w]; zz=z.subs(s)
        lines.append(' '.join([str(len(ww))]+[str(a) for a in ww]+[str(zz)])); keys.append((P,g))
out=subprocess.run(['../ginac/geval'],input='\n'.join(lines)+'\n',capture_output=True,text=True,check=True).stdout.split('\n')
import mpmath as mp; mp.mp.dps=40
vals={}
for k,o in zip(keys,out):
    re_,im_=o.split(); vals[k]=mp.mpf(re_); assert abs(mp.mpf(im_))<1e-30,(k,o)
pickle.dump((PTS,vals),open('gvals.pkl','wb')); print(len(vals),'values')
