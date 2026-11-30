from pathlib import Path as P
from os import getenv
from json import loads,dumps
from statistics import median as m
from math import sumprod as D

I='insufficient_data',None
N='no_change',None
def solve(t,v):
 a=sorted(v);n=len(a)
 r,k=max((a[i]/a[i-1],i)for i in range(1,max(2,n-4)))
 t,v=zip(*((x,y)for x,y in zip(t,v)if y>=a[k]*(r>2 or r>1.5 and a[n//2]>3*a[0])))
 n=len(t);T=t[-1]
 if n<15 or T-t[0]<14:return I
 def g(i):return 6<=i<=n-7 and t[i-1]-t[0]>=10 and T-t[i]>=14
 s=[m(v[max(0,i):i+5])for i in range(-2,n-2)]
 h=sorted(s[:max(6,n//3)])
 l=h[len(h)*2//3];e=m(s[-max(3,n//5):])
 p=max(s[6:]);z=l*1.2
 k=s.index(p,6)
 while k>6 and s[k-1]>z:k-=1
 if g(k)and p>1.3*l and e-l<.45*(p-l)and min(s[k:k+3])>z and t[k]-t[k-2]<7:return 'spike_recovery',t[k]
 k=n
 while k and v[k-1]>1.18*l:k-=1
 if 2<=n-k<=5 and 2*T-t[k]-t[k-1]<14 and m(v[k:])>1.15*max(s[:k-2]):return I
 if e<=1.12*l:return N
 w=(n-1)//500+1;x=t[::w]
 y=[m(s[max(0,i):i+w])/p for i in range(-(w//2),n-w//2,w)]
 a=sum(y)/len(y);y=[f-a for f in y]
 B=.19*D(y,y);A=N
 for i in range(1,len(x)):
  j=i*w
  if not g(j):continue
  a=(t[j]+t[j-1])/2;h=T-a
  for d,r in ((0,1),(7,1),(h,1),(h,1.17)):
   u=[0]*i+[min(1,(f-a)/d)**r if d else 1 for f in x[i:]]
   c=D(u,y);b=D(u,u)-sum(u)**2/len(y)
   if c>.12*l/p*b and c*c>B*b:
    B=c*c/b;A=('sustained_rise' if d==h else 'step_stable'),a
 return A

if __name__=='__main__':
 def path(d):return P(getenv('MAKEFUN_'+d.upper()+'_DIR','/'+d))
 o=path('output');o.mkdir(parents=True,exist_ok=True)
 for f in path('input').glob('*.in'):
  with f.open('rb')as g:a=loads(g.readline())
  l,t=solve(a['timestamps'],a['values'])
  (o/(f.stem+'.out')).write_text(dumps(dict(label=l,onset_time=t))+'\n')
