from pathlib import Path as P
from os import getenv
from json import load,dumps

def q(v,k):return sorted(v)[len(v)//k]

def detect(timestamps,values):
 f=.25*q(values,-3)
 t,v=zip(*[(t,v) for t,v in zip(timestamps,values) if v>=f])
 n=len(v)
 s='insufficient_data',None
 if n<15 or t[-1]-t[0]<14:return s
 b=1.2*q(v[:n//3],2)
 w=[q(v[i:i+7],3) for i in range(n)]
 e=w[-7]
 p=max(w[:-6])
 for i in range(6,n-1):
  if w[i]<=b:continue
  u=(t[i-1]+t[i])/2
  if i>=n-5 and t[-1]-u<7 and w[i]>max(w[:-11]):return s
  if i<n-6 and t[i-1]-t[0]>=10 and t[-1]-t[i]>=14:
   return ('spike_recovery' if e<.65*p else 'sustained_rise' if e>1.1*w[-max(13,n//5)] else 'step_stable'),u
 return 'no_change',None

def path(k):return P(getenv('MAKEFUN_'+k.upper()+'_DIR','/'+k))

d=path('output')
d.mkdir(exist_ok=True,parents=True)
for p in path('input').glob('*.in'):
 l,t=detect(**load(p.open()))
 (d/(p.stem+'.out')).write_text(dumps(dict(label=l,onset_time=t))+'\n')
