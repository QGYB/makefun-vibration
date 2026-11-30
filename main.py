from json import*
from os import getenv
from glob import*
def f(timestamps,values):
 b=sorted(values)[-len(values)//3]/4
 t,v=zip(*(p for p in zip(timestamps,values) if p[1]>b))
 n=len(v)
 if n<15 or t[-1]-t[0]<14:return'insufficient_data',None
 b=1.14*sorted(v[:n//3])[n//6] if max(v[:6])>min(v[:6]) else v[0]
 v=[min(v[i:i+3]) for i in range(n)]
 for i in range(6,n-1):
  if v[i]>b:
   u=t[i]
   if i>n-6 and t[-1]-u<7:return'insufficient_data',None
   if i<n-6 and t[i-1]-t[0]>=10 and t[-1]-u>=14:
    return'spike_recovery' if v[-2]<.63*max(v) else 'sustained_rise' if v[-2]>1.04*v[sum(x+x<u+t[-1] for x in t[:-2])] else 'step_stable',u
 return'no_change',None
for p in glob(getenv('MAKEFUN_INPUT_DIR','/input')+'/*.in'):
 print(dumps(dict(zip(('label','onset_time'),f(**load(open(p)))))),file=open(getenv('MAKEFUN_OUTPUT_DIR','/output')+'/'+p[:-2].split('/')[-1]+'out','w'))
