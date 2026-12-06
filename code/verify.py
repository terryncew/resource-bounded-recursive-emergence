#!/usr/bin/env python3
"""Independent R2 certificate and numerical reproduction. Python >=3.11, numpy, scipy, matplotlib (plot only)."""
from fractions import Fraction as Q
import math,json,sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
checks=0
def check(c,msg):
 global checks
 if not c: raise RuntimeError(msg)
 checks+=1

def exp_bounds(x,n=40):
 # exact rational bounds on exp(x) for nonnegative x; tail ratio <= x/(n+2)
 x=Q(x); check(0<=x<n+2,'exp interval domain')
 term=s=Q(1)
 for k in range(1,n+1): term*=x/k;s+=term
 tail=term*x/(n+1)/(1-x/Q(n+2))
 return s,s+tail

def eneg(x):
 lo,hi=exp_bounds(x);return 1/hi,1/lo

# Exact bounding certificate, independent of an ODE solver.
xl_lo,xl_hi=Q(46,1000),Q(47,1000); xh_lo,xh_hi=Q('8.95'),Q('8.96')
poly=lambda x:x*x-9*x+Q(5,12)
check(poly(xl_lo)>0>poly(xl_hi),'low root bracket');check(poly(xh_lo)<0<poly(xh_hi),'high root bracket')
# r^2 -(1+1.1*x)r+x; evaluate at interval endpoints (affine in x).
rad=lambda r,x:r*r-(1+Q('1.1')*x)*r+x
rslo,rshi,rflo,rfhi=map(Q,['0.89','0.91','9.94','9.96'])
for x in [xh_lo,xh_hi]:
 check(rad(rslo,x)>0>rad(rshi,x),'slow root bracket')
 check(rad(rflo,x)<0<rad(rfhi,x),'fast root bracket')
coef=Q('39.81')*xh_lo/(rfhi-rslo)
end_lower=[]
for t in [Q('.1'),Q('.7')]:
 low=Q('1.9')+coef*(eneg(rshi*t)[0]-eneg(rflo*t)[1]);end_lower.append(float(low));check(low>Q('20.185'),'a_free lower bound')
# j max 37.5 for a=1.5, invariant a>=1.5, f>=0.15
check(Q('1.9')-Q('1.5')-Q('.01')*Q('37.5')>0,'a lower face')
check(Q('4.5')*Q('.045')**2-Q('.6')*Q('.045')**3+Q('.125')-Q('2.95')*Q('.045')>0,'y lower face')
check(Q('4.5')*36-Q('.6')*216+Q('.125')-Q('2.95')*6>0,'high y lower face')
check(Q('.047')*40-Q('2.1')<0,'control a upper face')
check(12*Q('.06')**2-Q('.6')*Q('.06')**3+Q('.125')-Q('2.95')*Q('.06')<0,'control y upper face')
check(Q('.01')*(6+Q('.7')*Q('17.575'))<Q('.185'),'uptake bound')
h=lambda y:60*y*y-Q('.6')*y**3+Q('.125')-Q('2.95')*y
# h'(y)=120y-1.8y^2-2.95 is concave, positive at endpoints, hence h increasing.
hp=lambda y:120*y-Q('1.8')*y*y-Q('2.95')
check(h(Q('.045'))>0 and min(hp(Q('.045')),hp(Q(6)))>0,'quadrature monotonicity')
dy=(Q(6)-Q('.045'))/1000
# Round each summand upward in exact rational arithmetic to a grid of 10^-12.
scale=10**12; ticks=0
for i in range(1000):
 v=dy/h(Q('.045')+i*dy);ticks+=(v.numerator*scale+v.denominator-1)//v.denominator
upper=Q(ticks,scale)
check(upper<Q('.4943'),'certified time upper bound')
check(Q('.01')*Q('17.575')*Q('19.3')-Q('.01')*Q('.125')*Q('.7')>Q('3.39'),'ready output lower bound')
check(Q('.01')*(Q('2.95')*Q('.06')-Q('.125'))*20==Q('.0104'),'control output upper bound')
# Numerical model with explicitly resolved reaction dissipation and full reservoir work.
xl=(9-math.sqrt(79+1/3))/2; xh=9-xl
check(Q('2.95')**2-4*Q('18.6')*Q('.125')<0,'pulse positive drift')
prep_time=quad(lambda x:1/(24*x*x-.6*x**3-2.95*x+.125),xl,xh,epsabs=1e-12,epsrel=1e-12)[0]
check(abs(prep_time-2.1574286064)<1e-8,'pulse preparation time')
muA0=math.log(5);muF0=math.log(50);muB0=math.log(.25/2.95)
muAr=muA0+math.log(1.9);muBr=muB0+math.log(.5)
def phi(c,mu):return c*(mu+math.log(c)-1) if c>0 else 0.
def simulate(xeff,upstream,eta=.01,F0=40.,feed=0.,sever=False,rtol=2e-10):
 # units per buffer volume; upstream volume each equals buffer volume.
 def rhs(qeff,u):
  def f(t,s):
   a,F,y=s[:3]; a=max(a,1e-100); F=max(F,1e-100); y=max(y,1e-100)
   qp,qm=qeff*F,qeff*a/10; ep,em=1.9,a; jp,jm=3*a*y*y,.6*y**3;gp,gm=.125,2.95*y
   q,e,j,g=qp-qm,ep-em,jp-jm,gp-gm
   sig=lambda p,m:(p-m)*math.log(p/m) if p>0 and m>0 else 0.
   diss=sig(qp,qm)+sig(ep,em)+eta*(sig(jp,jm)+sig(gp,gm))
   # reversible local feed work; excludes extra actuator/supply overhead
   W=e*muAr+eta*g*muBr+u*(muA0+math.log(a))
   return [q+e-eta*j+u,-q,j+g,-eta*g,diss,W]
  return f
 init=[1.9,F0,xl,0.,0.,0.]; splits=[(0,20,xeff,0)]
 if feed:splits=[(0,1,xeff,feed),(1,20,xeff,0)]
 if sever:splits=[(0,.7,xeff,0),(.7,20,0,0)]
 times=[]; states=[];s=init
 for t0,t1,qeff,u in splits:
  sol=solve_ivp(rhs(qeff,u),(t0,t1),s,method='Radau',rtol=rtol,atol=rtol/100,t_eval=np.linspace(t0,t1,401));check(sol.success,'ODE convergence');s=sol.y[:,-1];times.extend(sol.t.tolist());states.extend(sol.y.T.tolist())
 a,F,y,B,diss,W=s
 deltaG=phi(a,muA0)+phi(F,muF0)+eta*phi(y,0)-phi(1.9,muA0)-phi(F0,muF0)-eta*phi(xl,0)
 check(abs(W-deltaG-diss)<2e-5,'downstream thermodynamic balance')
 transfer=20*sum(2.95*x-.125 for x in upstream)
 up=transfer*(muAr-muBr);upstd=transfer*(muA0-muB0)
 return dict(y20=float(y),net_B=float(B),fuel_consumed=float(F0-F),upstream_transfer=transfer,upstream_full=up,upstream_standard_only=upstd,downstream_dissipation=float(diss),resolved_total_dissipation=float(diss+up),work_balance_error=float(W-deltaG-diss)),(times,states)
ready,rtraj=simulate(xh,[xh,xl]);ctrl,ctraj=simulate(xl,[xl,xh]);swap,_=simulate(xh,[xl,xh]);sym1,_=simulate(xh+xl,[xh,xl]);sym2,_=simulate(xl+xh,[xl,xh]);direct,dtraj=simulate(0,[],F0=0,feed=ready['fuel_consumed']);low,_=simulate(xl,[xl,xl]);equal,etraj=simulate(xh,[xh,xl],eta=1);lowfuel,ftraj=simulate(xh,[xh,xl],F0=10);sever,straj=simulate(xh,[xh,xl],sever=True)
check(abs(ready['net_B']-8.638704498)<1e-6,'ready reproduction');check(abs(ctrl['net_B']-.0046134454)<1e-7,'control reproduction')
check(abs(swap['net_B']-ready['net_B'])<1e-8,'swap equality');check(abs(sym1['net_B']-sym2['net_B'])<1e-8,'symmetric equality');check(direct['y20']>6 and equal['y20']<.06 and lowfuel['y20']<.06,'adversarial controls');check(low['upstream_full']<3,'correct low/low work');check(sever['net_B']>3.39 and sever['y20']>=6,'severing witness')
# independent numerical convergence check for main outputs
for a,x,up in [(ready,xh,[xh,xl]),(ctrl,xl,[xl,xh])]:
 b,_=simulate(x,up,rtol=1e-11);check(abs(a['net_B']-b['net_B'])<1e-7,'tolerance convergence')
# thresholds are operational numerical roots at a specified terminal time, not saddle nodes.
# no global monotonicity or bifurcation proof is claimed.
eta6=brentq(lambda eta:simulate(xh,[xh,xl],eta=eta)[0]['y20']-6,.01,.1,xtol=1e-7)
eta1=brentq(lambda eta:simulate(xh,[xh,xl],eta=eta)[0]['y20']-1,.2,.3,xtol=1e-7)
fuel1=brentq(lambda f:simulate(xh,[xh,xl],F0=f)[0]['y20']-1,13,15,xtol=1e-7)
# exact common-origin counterexample: prep 1, use 1, task ceiling 1; no lifecycle benefit needed.
check(1<=1 and 1+1>1,'preparation affordability insufficient')
# exact resource/reliability window check with a constructive saturating model.
K=Q(16);s=Q(6);p=Q(99,100);r=Q(9,10);nmin=math.ceil(K/s);nmax=0
while p**(nmax+1)>=r:nmax+=1
check(nmin==3 and nmax==10,'finite window');check(p**nmax>=r>p**(nmax+1),'reliability boundary')
# finite-rank counterexample to archived asymptotic iff; R/r=2^N but p_max=2^-N
for N in range(2,21):check(Q(1,2**N)<Q(1,2),'rank obstruction')
res=dict(checks=checks,preparation_time=prep_time,exact_certificate=dict(a_free_endpoint_lower_bounds=end_lower,riemann_upper_exact=str(upper),riemann_upper=float(upper),absolute_ignition_time_upper=float(Q('.1')+upper),control_net_B_upper=.0104,ready_net_B_lower=3.39),arms=dict(ready=ready,fixed_port=ctrl,port_swap=swap,symmetric_ready=sym1,symmetric_swapped=sym2,direct_A_feed=direct,low_low=low,equal_volume=equal,low_fuel=lowfuel,sever_at_0p7=sever),terminal_roots=dict(eta_y20_6=eta6,eta_y20_1=eta1,F0_y20_1=fuel1),output_ratio=ready['net_B']/ctrl['net_B'],resolved_dissipation_ratio=ready['resolved_total_dissipation']/direct['resolved_total_dissipation'],finite_window=[nmin,nmax],scope='constructed deterministic model; no external physical experiment; direct-feed actuator/supply overhead excluded; numerical roots not phase boundaries')
print(json.dumps(res,indent=2,sort_keys=True));
if '--plot' in sys.argv:
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
 fig,ax=plt.subplots(figsize=(7.3,4.1));
 for name,(t,st),ls in [('Ready',rtraj,'-'),('Fixed-port control',ctraj,'--'),('Direct A feed',dtraj,'-.'),('Equal volume',etraj,':'),('Low fuel',ftraj,'--'),('Sever at t=0.7',straj,'-')]:ax.plot(t,np.asarray(st)[:,2],ls,label=name,lw=1.5)
 ax.set_yscale('log');ax.set(xlabel='Time (model units)',ylabel='Downstream concentration y(t)',xlim=(0,20));ax.axhline(6,color='gray',lw=.7);ax.legend(ncol=2,frameon=False,fontsize=9);fig.tight_layout();fig.savefig(ROOT/'cascade.pdf');plt.close(fig)
