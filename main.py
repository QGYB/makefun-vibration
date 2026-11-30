from os import environ
from json import*
from glob import*
def g(timestamps,values):
 b=sorted(values)[-len(values)//3]/4
 t,v=zip(*(p for p in zip(timestamps,values) if p[1]>b))
 n=len(v)
 if n<15 or t[-1]-t[0]<14:return'insufficient_data',None
 b=sorted(v[:n//3])[n//6]*1.14 if v[1:6]!=v[:5] else v[0]
 v=[min(v[i:3+i]) for i in range(n)]
 for i in range(6,n-1):
  if v[i]>b>=v[i-1]:
   a=t[i]
   if n-i<6 and t[-1]+t[-1]-t[i-1]-a<14:return'insufficient_data',None
   if n-i>6 and t[-1]-a>=14 and t[i-1]-t[0]>=10:
    return'spike_recovery' if v[-2]<.63*max(v) else 'sustained_rise' if v[-2]>1.04*v[sum(p+p<t[-1]+a for p in t)] else 'step_stable',a
 return'no_change',None
for i in glob(environ.get('MAKEFUN_INPUT_DIR','/input')+'/*.in'):
 print(dumps(dict(zip(('label','onset_time'),g(**load(open(i)))))),file=open(environ.get('MAKEFUN_OUTPUT_DIR','/output')+'/'+i[:-2].split('/')[-1]+'out','w'))
