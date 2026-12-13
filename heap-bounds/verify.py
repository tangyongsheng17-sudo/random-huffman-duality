"""Finite inequality certificate for a candidate heap-comparison lower bound.
Python >=3.9, standard library only. No inputs or downloaded data needed.
Use: python -B verify.py all
Separate checks: marks, charges, leaves, signed, tilt, combine.
This program proves numerical inequalities; the companion note explains
their mathematical role. This is not a formally verified proof.
"""
from fractions import Fraction as F
from math import factorial, exp, log, cosh
import sys

def check(b,what):
    if not b: raise ArithmeticError(what)
# Rational parameters of the piecewise-linear winner score g.
KNOT=[F(x,1000) for x in [0,25,50,75,100,125,150,175,200,225,250,275,300,350,400,475,550,650,750,875,1000,1150,1300,1500,1700,2000,2300,2600,3000]]
G=[F(x,100000) for x in [0,-105,1296,-3896,-4549,-4548,1165,6432,8252,8256,8260,6383,2877,-2882,-8504,-14299,-15495,-15503,-12099,-4786,4251,16737,29443,50928,57627,67543,80504,85906,112044]]
A=F(5,8)
check(len(KNOT)==len(G) and G[0]==0 and all(y<=A*t for t,y in zip(KNOT,G)), 'g<=At')
J=list(zip(KNOT,KNOT[1:],G,G[1:]))
BITS=88
Q=1<<BITS
OFF=Q-1
R=1<<256
def low_exp256(x):
    # floor-by-squaring a lower bound for exp(x) on a 256-bit grid
    y=1+F(x)/(1<<70)
    v=y.numerator*R//y.denominator
    check(v>0,'base')
    for _ in range(70):v=v*v>>256
    return v
def down(x):return low_exp256(x)*Q//R
def up(x):return -((-R*Q)//low_exp256(-x))
def high(q):return -((-Q*q.numerator)//q.denominator)
def lo(q):return Q*q.numerator//q.denominator

def weights(D,shift,scale=1,include_unmarked=False):
    # exp(scale*g(t) - shift*t) upper values in each logarithmic cell.
    check(shift>=0 and D%40==0,'mesh')
    w=[]
    for l,r,g,k in J:
        p=scale*g-l*shift
        delta=(scale*(k-g)/(r-l)-shift)/D
        step=up(delta);y=up(p)
        for _ in range(int((r-l)*D)):
            z=(y*step+OFF)>>BITS
            w.append(max(y,z));y=z
    w.append(up(scale*G[-1]-shift*KNOT[-1]))
    if include_unmarked:
        y=Q;q=up(-shift/D)
        for i,v in enumerate(w):
            w[i]=max(y,v);y=(y*q+OFF)>>BITS
    check(len(w)==3*D+1,'cells')
    return w

def block(s,d,D,row,w):
    """Enclose s/(s-d) times the Exp(s-d) convolution of row^2*w."""
    rate=F(s)-d
    check(rate>0,'positive rate')
    fac=high(s/rate);l=down(-rate/D);u=up(-rate/D)
    check(0<=l<=u<=Q,'geometric weight')
    off=(1<<(BITS*3))-1;shift=BITS*3
    if w is None:vals=[(q*q*Q*fac+off)>>shift for q in row]
    else:
        check(len(row)==len(w),'matching grids')
        vals=[(q*q*x*fac+off)>>shift for q,x in zip(row,w)]
    last=vals[-1]
    for i in range(len(vals)-2,-1,-1):
        base=vals[i];delta=last-base
        first=base+((delta*(u if delta>=0 else l)+OFF)>>BITS)
        vals[i]=max(last,first);last=first
    return vals
ETA=F('.00015')
LAMBDA=F('.85')
M=F('.03434187')

def grid_scaled(s,v,D,row,w):
    """At i/D represent an upper bound divided by exp(A*v*i/D).
    This is a fixed factor across cell i, not a pointwise normalization."""
    q=F(s,D);p=up(F(A*v,D));l=down(-q);u=up(-q)
    out=[(y*y*z+Q*Q-1)>>(2*BITS) for y,z in zip(row,w)] if w else [(y*y+OFF)>>BITS for y in row]
    t=out[-1]
    for i in range(len(out)-2,-1,-1):
        right=(p*t+OFF)>>BITS
        val=out[i];delta=right-val
        left=val+((delta*(u if delta>=0 else l)+OFF)>>BITS)
        out[i]=max(left,right);t=left
    return out

def check_marks(D=4000,hmax=13,eta=ETA):
    """Check all level patterns, with certified early stopping."""
    w=weights(D,F(0))
    factor=Q;step=up(-A/D)
    for i,val in enumerate(w):
        w[i]=(factor*val+OFF)>>BITS
        factor=(factor*step+OFF)>>BITS
    b=A/2
    c=2*sum(b**j/j for j in range(1,21))+2*b**21/(21*(1-b))
    visits=[0]*(hmax+1);stop=visits.copy();failed=[]
    def search(h,r,row):
        s=(1<<(h+1))-1
        for root in [0,1]:
            v=2*r+root;visits[h]+=1
            new=grid_scaled(s,v,D,row,w if root else None) if v else row
            if eta>=c/s and v==0 or v>0 and max(new)<=down(v*(eta-c/s)+min(eta-c/s,0)):
                stop[h]+=1
            elif h<hmax:search(h+1,v,new)
            else:failed.append(v)
    search(1,0,[Q]*(3*D+1))
    print('internal marks:',D,hmax,'eta',eta,'visited',visits[1:],'stopped',stop[1:],'unresolved',len(failed),failed[:5],flush=True)
    check(not failed,'unresolved mark pattern')

def check_charges(D=4000):
    beta=F(17,20)
    C=weights(D,F(0),include_unmarked=True)
    for b in (0,1):
        for L,I in [(2,0),(0,2-b),(2,2-b)]:
            d1=F(L+I,3);shift=F(0)
            y=weights(D,shift,scale=b)
            factor=high(F(76,100)**L*F(6,10)**I)
            y=[(v*factor+OFF)>>BITS for v in y]
            row=block(3,d1,D,[Q]*len(y),y)
            for h in range(2,10):
                s=(1<<(h+1))-1
                row=block(s,d1*(1<<(h-1)),D,row,C)
            drift=beta*1024-A-d1*256
            check(drift>0,'charged growth')
            lower=Q;step=down(drift/D)
            for j,v in enumerate(row):
                check(7*v<=lower,'charged block '+str((b,L,I,j)))
                lower=lower*step>>BITS
            print('charged cherry:',b,L,I,'root numerator upper',row[0],'denominator',Q,flush=True)
    check(F(2047)/(2047-2048*beta+A)<7,'tail above charged blocks')

def check_leaves(D=1000):
    c=F(76,100);ci=F(6,10)
    w=weights(D,F(0))
    w.extend([w[-1]]*(2*D))
    k=len(w)-1
    l,u=down(-F(1,D)),up(-F(1,D))
    L,U=down(-F(2,D)),up(-F(2,D))
    def blend(y,z,a,b):
        return y+(((z-y)*(b if z>=y else a)+OFF)>>BITS)
    half=[0]*(k+1);half[-1]=(w[-1]+1)//2
    upper=half.copy()
    for j in range(k-1,-1,-1):
        half[j]=blend((w[j]+1)//2,half[j+1],L,U)
        upper[j]=max(half[j],(upper[j+1]*u+OFF)>>BITS)
    allowance=Q;v=down(F(1,3*D))
    for j in range(1,k+1):
        leaf=half[j];mx=upper[j];internal=0;im=0
        for i in range(j-1,-1,-1):
            leaf=blend(w[i],leaf,l,u)
            internal=blend(w[i],internal,l,u)
            if leaf>mx:mx=leaf
            if internal>im:im=internal
        check(mx<=allowance*c and im<=allowance*ci,'leaf kernel at '+str(j))
        allowance=(allowance*v)>>BITS
    check(up(max(G)-F(5,3))<=lo(min(c,ci)),'tail of kernel')
    print('leaf kernels: PASS',c,ci,D,k,flush=True)

def check_signed(D=12000,H=14,m=M,lam=LAMBDA):
    a=F('.14536');b=F('-.5825');c=F('-.6056')
    const=-F(1,4)-b/4-c/12
    def f(x,s):return (s+a)*x+b*abs(x)+c*x*x+const
    def turns(s):
        pts=[-F(1,2),F(0),F(1,2)]
        for z in (-1,1):
            p=-(s+a+z*b)/(2*c)
            if 0<=z*p<=F(1,2):pts.append(p)
        return pts
    signs=(-1,1)
    top=max(f(x,s) for s in signs for x in turns(s))
    # Rigorous enclosures for y=exp(-t)-1/2, including the cell t>=5.
    l,u=down(-F(1,D)),up(-F(1,D))
    L=U=Q;grid=[]
    for i in range(5*D):
        L=L*l>>BITS
        grid.append((F(L,Q)-F(1,2),F(U,Q)-F(1,2)))
        U=min(Q,(U*u+OFF)>>BITS)
    grid.append((-F(1,2),F(U,Q)-F(1,2)))
    factors={}
    for s in signs:
        pts=turns(s);w=[]
        for ll,uu in grid:
            mx=max(f(x,s) for x in [ll,uu]+[p for p in pts if ll<=p<=uu])
            w.append(up(lam*(m+mx)))
        factors[s]=w
    # Every vertex includes exp(lam*m); hence products stay on a fixed grid.
    rows=[[Q]*len(grid)]
    for level in range(1,H+1):
        size=(1<<level)-1
        rows=[block(size,0,D,rows[0],factors[-1])]+[block(size,0,D,r,factors[1]) for r in rows]
    observed=max(map(max,rows));limit=down(-lam*(top+m))
    print('signed:',D,H,'m',m,'lambda',lam,'M(f)',top,'observed',observed,'<=',limit,flush=True)
    check(observed<=limit,'signed moment')

def candidate_density(D,slopes,weight):
    """Heuristic only: 14 fixed-point sweeps select rational test coefficients.
    No numerical integration or convergence assertion is used as proof."""
    x=[exp(-i/D) for i in range(3*D+1)]
    p=[1.]*(3*D+1)
    for it in range(14):
        C=[x[-1]*p[-1]]*len(p)
        for i in range(len(p)-2,-1,-1):
            C[i]=C[i+1]+p[i]*(x[i]-x[i+1])
        z=0.
        for i,s in enumerate(slopes):
            delta=float(weight*s)*(C[i]+C[i+1])/(D*C[0])
            p[i]=exp(z+delta/2);z+=delta
        p[-1]=exp(z)
    return [F(round(x*(1<<36)),1<<36) for x in p]

def log_upper(r):
    # Integral remainder -int_0^(r-1) u^11/(1+u) du <= 0 for all r>0.
    check(r>0,'positive log argument')
    x=r-1
    return sum((-1)**(j+1)*x**j/j for j in range(1,12))

def gamma_check():
    def lc(x):
        v=(x-1)/(x+1)
        y=2*sum(v**(2*i+1)/(2*i+1) for i in range(30))
        return y,y+2*v**61/(61*(1-v*v))
    a,b=lc(F(2))
    check(b<F('.693147180560'),'log 2')
    lower=sum((j-1+lc(F((1<<j)-1,1<<(j-1)))[0]/b)/(1<<j) for j in range(1,51))
    check(lower>F('1.3644364843'),'information bound')

def tilt_bounds(D=400,weight=F('.14')):
    # H(y) is the integral of the chosen step function p(y), normalized by Z.
    slopes=[]
    for l,r,g,k in J:
        slopes += [(k-g)/(r-l)]*int((r-l)*D)
    check(len(slopes)==3*D,'score grid')
    p=candidate_density(D,slopes,weight)
    check(len(p)==3*D+1 and min(p)>0,'strict density')
    L=[Q];U=[Q];d=down(-F(1,D));u=up(-F(1,D))
    for _ in slopes:
        L.append(L[-1]*d>>BITS);U.append((U[-1]*u+OFF)>>BITS)
    # Unnormalized CDF interval [loH,hiH]; P bounds int p log p.
    loH=p[-1]*L[-1]/Q;hiH=p[-1]*U[-1]/Q
    P=max(loH*log_upper(p[-1]),hiH*log_upper(p[-1]))
    mean=F(0)
    for i in range(len(slopes)-1,-1,-1):
        l=F(L[i]-U[i+1],Q);u=F(U[i]-L[i+1],Q);check(l>0,'width')
        r=p[i]
        P+=max(l*r*log_upper(r),u*r*log_upper(r))
        # H0(y) = r*y + b on this interval.
        b1=loH-r*U[i+1]/Q;b2=hiH-r*L[i+1]/Q
        square_l=F(L[i]**2-U[i+1]**2,2*Q*Q)
        square_u=F(U[i]**2-L[i+1]**2,2*Q*Q)
        v=(b1*l,b1*u,b2*l,b2*u)
        il=r*r*square_l + 2*r*min(v)+(F(0) if b1<=0<=b2 else min(b1*b1,b2*b2))/D
        iu=r*r*square_u + 2*r*max(v)+max(b1*b1,b2*b2)/D
        check(il<=iu,'tilt enclosure')
        mean+=min(slopes[i]*il,slopes[i]*iu)
        loH+=r*l;hiH+=r*u
    check(mean>0 and 0<loH<=hiH,'normalizer')
    mu=mean/(hiH*hiH)
    cost=max(P/loH,P/hiH)+log_upper(1/loH)
    check(cost>=0,'entropy')
    # Round down/up to convenient decimal rationals.
    mu=F(mu*10**8//1,10**8)
    cost=F(-((-cost*10**8)//1),10**8)
    print('inverse CDF:',D,weight,'mean >=',mu,'cost <=',cost,flush=True)
    return mu,cost

def combine(mu,cost,m=M,eta=ETA,lam=LAMBDA):
    gamma_check()
    k=mu-eta
    check(k>0,'positive k')
    # Floating bisection is only used to propose a rational dual multiplier.
    l,r=20.,100.
    for _ in range(80):
        u=(l+r)*.5
        if u>6/float(lam)+(1-2*u*log(cosh(1.5/u)))/float(k):r=u
        else:l=u
    u=F(round(r*10**7),10**7);t=3/(2*u)
    check(0<t<1 and u>=6,'dual')
    z=sum(t**(2*j)/factorial(2*j) for j in range(1,6))
    z+=t**12/factorial(12)/(1-t*t/(13*14))
    c=u*(z-z*z/2+z**3/3)
    c1=max(-F(1,2)+8/(u+4),F(3,8)-u/32)
    check(c1<0<c<F(1,2),'signs')
    numer=6*m-c-(1-2*c)*cost/k
    den=max(u,6/lam+(1-2*c)/k)
    check(numer>0,'positive gain')
    base=F('1.3644364843')+numer/den/F('.693147180560')
    coeff=(c-c1)/den/F('.693147180560')
    print('k, u, base and S coefficient x10^12 rounded DOWN:',k,u,base*10**12//1,coeff*10**12//1,flush=True)
    check(base>F('1.37021606') and coeff>F('.01216297'),'claimed estimate')

def main():
    mode=sys.argv[1:] or ['all']
    acts={'marks':check_marks,'charges':check_charges,'leaves':check_leaves,'signed':check_signed,'tilt':tilt_bounds,'combine':lambda:combine(*tilt_bounds())}
    for a in mode:check(a in acts or a=='all','unknown phase')
    for a in acts:
        if a in mode or ('all' in mode and a!='tilt'):acts[a]()
    print('COMPLETE:',*mode)
if __name__=='__main__':main()

