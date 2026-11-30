from pathlib import*
from os import*
from json import*
def f(timestamps,values):
 b=sorted(values)[-len(values)//3]/4
 t,v=zip(*(p for p in zip(timestamps,values) if p[1]>b))
 n=len(v)
 s='insufficient_data',None
 if n<15 or t[-1]-t[0]<14:return s
 w=[min(v[i:i+3]) for i in range(n-1)]
 a=sorted(v[:n//3])
 b=a[n//6]*(1.14 if a[-1]>1.04*a[0] else 1.008)
 for i in range(6,n-1):
  if w[i]>b:
   u=(t[i]+t[i-1])/2
   if i>n-6 and t[-1]-u<7:return s
   if i<n-6 and t[i-1]-t[0]>=10<=t[-1]-t[i]-4:
    return 'spike_recovery' if w[-1]<.63*max(w) else 'sustained_rise' if w[-1]>1.04*w[-n//5] else 'step_stable',u
 return 'no_change',None
for p in Path(getenv('MAKEFUN_INPUT_DIR','/input')).glob('*.in'):
 (Path(getenv('MAKEFUN_OUTPUT_DIR','/output'))/(p.stem+'.out')).write_text(dumps(dict(zip(('label','onset_time'),f(**load(p.open())))))+'\n')
