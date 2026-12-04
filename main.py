import json,math,os
M=lambda a:sorted(a)[len(a)//2]
L=lambda a,c:sum(abs(x-c)for x in a)
P=lambda T,x:next(((T[j-1]+T[j])/2 for j in range(1,len(T))if T[j]>=x),(T[0]+T[1])/2)
def A(t,v):
 y=[math.log10(z)for z in v];n=len(t);C=M(sorted(y)[n//2:]);a=[i for i in range(n)if y[i]>C-1];T=[t[i]for i in a];Y=[y[i]for i in a]
 if len(T)<15 or T[-1]-T[0]<14:return'insufficient_data',None
 W=7;s=max(1,(len(T)-W+1)//150);I=range(0,len(T)-W+1,s);Q=[(T[i]+T[i+W-1])/2 for i in I];R=[sorted(Y[i:i+W])[5]for i in I]
 m=len(Q);b=M(R);s0=L(R,b)
 bs=min(((L(R[:k],M(R[:k]))+L(R[k:],M(R[k:])),k)for k in range(6,m-6)if Q[k-1]-Q[0]>=10 and Q[-1]-Q[k]>=14),default=None)
 mx=max(R);im=R.index(mx)
 if mx>b+.15 and M(R[2*m//3:])<b+.15 and M(R[:max(4,m//4)])<b+.15:
  return'spike_recovery',next((Q[i]for i in range(im+1)if R[i]>b+.15),None)
 if not bs or bs[0]>.72*s0:
  nn=len(T);cut=int(nn*.7);base=M(Y[:cut]);hist=max(R[:cut]);c=0
  for i in range(nn-1,-1,-1):
   if Y[i]>base+.2:c+=1
   else:break
  if 2<=c<=5 and M(Y[nn-c:])>=hist+.15 and nn-c>0 and T[-1]-(T[nn-c-1]+T[nn-c])/2<7:return'insufficient_data',None
  return'no_change',None
 rk=bs[1];pr=R[:rk];po=R[rk:];pm=M(pr);qm=M(po);np=len(po);p1=M(po[:max(1,np//3)]);p2=M(po[np//3:2*np//3]);p3=M(po[2*np//3:])
 a25=pm+.25*(p3-pm);a75=pm+.75*(p3-pm)
 t25=next((Q[i]for i in range(m)if R[i]>a25),None);t75=next((Q[i]for i in range(m)if R[i]>a75),None)
 tr=None if t25 is None or t75 is None else t75-t25
 rise_ok=False;rise_on=None
 if(tr is not None and tr>10 and p3>pm+.2)or(p3>p2+.08 and p3>pm+.2):
  rise_ok=True;S=[M(R[max(0,i-2):i+3])for i in range(m)];thr=pm+.1*(p3-pm);i=next((i for i in range(m)if S[i]>thr),0);rise_on=P(T,Q[i])
 step_ok=qm>pm+.05 and abs(p3-p1)<.12
 step_on=P(T,Q[rk])if step_ok else None
 if rise_ok and step_ok:return('sustained_rise',rise_on)if p3>p1+.1 else('step_stable',step_on)
 if rise_ok:return'sustained_rise',rise_on
 if step_ok:return'step_stable',step_on
 return'no_change',None
def main():
 i=os.getenv('MAKEFUN_INPUT_DIR','/input');o=os.getenv('MAKEFUN_OUTPUT_DIR','/output');f=[x for x in os.listdir(i)if x[-3:]=='.in']
 if not f:return
 n=f[0];d=json.load(open(os.path.join(i,n)));l,on=A(d['timestamps'],d['values']);os.makedirs(o,exist_ok=True);s=n[:-3]if n.endswith('.in')else n;json.dump({'label':l,'onset_time':on},open(os.path.join(o,s+'.out'),'w'))
if __name__=='__main__':main()
