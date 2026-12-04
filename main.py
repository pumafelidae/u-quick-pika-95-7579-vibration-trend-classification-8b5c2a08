import json,math,os,sys
def M(a):
 a=sorted(a);n=len(a);return a[n//2]if n%2 else(a[n//2-1]+a[n//2])/2
def L(a,c):return sum(abs(x-c)for x in a)
def F(x,y):
 n=len(x);mx=sum(x)/n;my=sum(y)/n;d=sum((v-mx)**2 for v in x)
 s=sum((x[i]-mx)*(y[i]-my)for i in range(n))/d if d else 0
 return s,my-s*mx
def A(t,v):
 y=[math.log10(z)for z in v];n=len(t)
 C=M(sorted(y)[n//2:])
 a=[i for i in range(n)if y[i]>C-1]
 T=[t[i]for i in a];Y=[y[i]for i in a]
 if len(T)<15 or T[-1]-T[0]<14:return'insufficient_data',None
 W=7;st=max(1,(len(T)-W+1)//150);Q=[];R=[]
 for i in range(0,len(T)-W+1,st):
  w=sorted(Y[i:i+W]);Q.append((T[i]+T[i+W-1])/2);R.append(w[5])
 m=len(Q);b=M(R);s0=L(R,b)
 bs=br=None
 for k in range(6,m-6):
  if Q[k-1]-Q[0]<10 or Q[-1]-Q[k]<14:continue
  p,q=R[:k],R[k:];mp=M(p);mq=M(q)
  ls=L(p,mp)+L(q,mq)
  if bs is None or ls<bs[0]:bs=(ls,k)
  s,bb=F(Q[k:],q);lr=L(p,mp)+sum(abs(q[i]-(s*Q[k+i]+bb))for i in range(len(q)))
  if br is None or lr<br[0]:br=(lr,k,s,bb)

 # spike via trace max + return to baseline
 mx=max(R);im=R.index(mx)
 if mx>b+.15 and M(R[2*m//3:])<b+.15 and M(R[:max(4,m//4)])<b+.15:
  on=None
  for i in range(im+1):
   if R[i]>b+.15:
    on=Q[i];break
  return'spike_recovery',on
 # label
 ls_ = bs[0] if bs else 1e18; lr_=br[0] if br else 1e18
 if min(ls_,lr_)>.72*s0:
  # rule C
  nn=len(T);cut=int(nn*.7);base=M(Y[:cut]);hist=max(R[:cut])
  tl=[]
  for i in range(nn-1,-1,-1):
   if Y[i]>base+.2:tl.append(i)
   else:break
  tl=tl[::-1]
  if 2<=len(tl)<=5 and M([Y[i]for i in tl])>=hist+.15 and tl[0]>0 and T[-1]-(T[tl[0]-1]+T[tl[0]])/2<7:return'insufficient_data',None
  return'no_change',None
 # rise?
 rk=br[1];Tstar=Q[rk];pr=R[:rk];po=R[rk:]
 pm=M(pr);np=len(po);p1=M(po[:max(1,np//3)]);p2=M(po[np//3:2*np//3]);p3=M(po[2*np//3:]);end=p3
 t25=t75=None
 if end>pm+.1:
  for i in range(m):
   if t25 is None and R[i]>pm+.25*(end-pm):t25=Q[i]
   if t75 is None and R[i]>pm+.75*(end-pm):t75=Q[i]
 tr=None if t25 is None or t75 is None else t75-t25
 sp2=br[2] if br else None
 grad=tr is not None and tr>10 and end>pm+.2
 rend=p3>p2+.08 and p3>pm+.2 and (sp2 is None or sp2>.003)
 rise_ok=False;rise_on=None
 if grad or rend:
  rise_ok=True;on=None
  # 2-line raw intersection
  ss=max(1,len(T)//200);rx=T[::ss];ry=Y[::ss];RN=len(rx);b22=None
  for k in range(6,RN-6):
   if rx[k-1]-rx[0]<10 or rx[-1]-rx[k]<14:continue
   s1,c1=F(rx[:k],ry[:k]);s2,c2=F(rx[k:],ry[k:])
   if abs(s1)>.01 or s2-s1<.004:continue
   l2=sum(abs(ry[i]-(s1*rx[i]+c1))for i in range(k))+sum(abs(ry[i]-(s2*rx[i]+c2))for i in range(k,RN))
   if b22 is None or l2<b22[0]:b22=(l2,k,s1,c1,s2,c2)
  if b22:
   s1,c1,s2,c2=b22[2],b22[3],b22[4],b22[5];cr=(c1-c2)/(s2-s1)
   if T[0]<=cr<=T[-1] and abs(cr-Tstar)<30:
    for j in range(1,len(T)):
     if T[j]>=cr:on=(T[j-1]+T[j])/2;break
  if on is None:
   thr=pm+.1*(end-pm)
   for i in range(m):
    if R[i]>thr:
     for j in range(1,len(T)):
      if T[j]>=Q[i]:on=(T[j-1]+T[j])/2;break
     break
  if on is None:on=(T[0]+T[1])/2
  rise_on=on
 # step?
 step_ok=False;step_on=None
 if bs:
  ks=bs[1];ps_=R[:ks];qs_=R[ks:];pm2=M(ps_);qm=M(qs_);nps=len(qs_)
  p1s=M(qs_[:max(1,nps//3)]);p3s=M(qs_[2*nps//3:])
  if qm>pm2+.05 and abs(p3s-p1s)<.12:
   step_ok=True
   for j in range(1,len(T)):
    if T[j]>=Q[ks]:step_on=(T[j-1]+T[j])/2;break
 if rise_ok and step_ok:
  return('sustained_rise',rise_on)if lr_<=ls_ else('step_stable',step_on)
 if rise_ok:return'sustained_rise',rise_on
 if step_ok:return'step_stable',step_on
 return'no_change',None
def main():
 i=os.environ.get('MAKEFUN_INPUT_DIR','/input');o=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 f=[x for x in os.listdir(i)if x.endswith('.in')or x.endswith('.json')]
 if not f:return
 n=f[0];d=json.load(open(os.path.join(i,n)));l,on=A(d['timestamps'],d['values'])
 os.makedirs(o,exist_ok=True);s=n[:-3]if n.endswith('.in')else n
 json.dump({'label':l,'onset_time':on},open(os.path.join(o,s+'.out'),'w'))
if __name__=='__main__':main()
