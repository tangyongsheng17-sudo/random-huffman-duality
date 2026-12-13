"""Finite-arithmetic replay of Long 2612.00774v1 (Sections 4-6).
No external packages. This certifies arithmetic conditional on the recurrence.
"""
from fractions import Fraction as F
from functools import cache
from math import comb
def check(ok):
    if not ok:raise ArithmeticError('recurrence check failed')
Q=1<<128
def M(k):return (1<<(k+1))-1
def p(k):return F(1<<(k-1),M(k-1))
def s(k):return F((1<<(k-2))-1,M(k))
def lo(x):return x.numerator*Q//x.denominator
def hi(x):return -lo(-x)
def alpha(K):
    a=sum((h+1+F(h,M(h-1))-F(h+2,M(h)))/(1<<(h+1)) for h in range(1,K+1))
    return a,a+F(K+4,1<<(K+1))
def decimal(x,d,up=False):
    u=(-((-x)*(10**d)//1)) if up else x*(10**d)//1
    return ('-' if u<0 else '')+str(abs(u)//(10**d))+'.'+str(abs(u)%10**d).zfill(d)
@cache
def row(k,m):
    if not m:return (Q,)
    a,b=M(k-1),M(k)-M(k-1)
    numer=[0]+[comb(m-1,i)*a**i*b**(m-1-i) for i in range(m)]+[0]
    den=2*M(k)**(m-1)
    r=tuple((x+y)*Q//den for x,y in zip(numer,numer[1:]))
    check(0<=Q-sum(r)<len(r))
    return r
def trans(k,u,add):
    out=[0]*(len(u)+add)
    for m,v in enumerate(u):
        if v:
            for i,c in enumerate(row(k,m+add)):
                out[i]+=v*c//Q
    check(sum(out)<=sum(u))
    return out
def Fhj(h,j):
    u=[Q]
    for k in range(j,h,-1):u=trans(k,u,1)
    a=b=0
    for d in range(h-1):
        a+=sum(u[1:])<<d
        b+=(Q-u[0])<<d
        if d<h-2:u=trans(h-d,u,0)
    return a//M(h),-(-b//M(h))
def transfer(K):
    a={};b={};S={};f={}
    for h in range(2,K):
        l=u=0
        for j in range(h+1,K+1):
            c,d=Fhj(h,j)
            f[h,j]=F(max(0,c-u),Q),F(d-l,Q)
            l,u=c,d
    A=B=F(0)
    for j in range(4,K+1):
        b[j]=tuple(sum(((1<<(j-h))*a[h][i]*f[h,j][i] for h in range(4,j)),F(0)) for i in (0,1))
        a[j]=F(lo(p(j))+lo(b[j][0]),Q),F(hi(p(j))+hi(b[j][1]),Q)
        A+=(s(j)*a[j][0]-b[j][1])/(1<<(j+1))
        B+=(s(j)*a[j][1]-b[j][0])/(1<<(j+1))
        check(A<=B);S[j]=A,B
    g={};v={}
    for h in range(K,1,-1):
        g[h]=tuple(s(h)-sum((f[h,j][1-i]*(1-v[j][i]) for j in range(h+1,K+1)),F(0)) for i in (0,1))
        check(g[h][0]<=g[h][1] and (g[h][1]<0 if h<4 else g[h][0]>0))
        v[h]=tuple(max(F(0),z) for z in g[h])
    opt=tuple(sum((p(h)*v[h][i]/(1<<(h+1)) for h in range(2,K+1)),F(0)) for i in (0,1))
    check(max(opt[0],A)<=min(opt[1],B))
    return S,f,g,opt
def main():
    checks={5:1792114695340501,8:1706274780977196,12:1679899397060333,20:1678031538548944,32:1678024187107647,48:1678024185312423}
    K=48
    S,f,g,opt=transfer(K)
    print('grid 2^128; all probabilities below first formed by lower rounded integer products')
    for k,ref in checks.items():
        a,b=S[k]
        l,u=a*10**18//1,b*10**18//1
        check(l==u==ref)
        print('K',k,'floor(S_K*10^18), lower/upper',l,u)
    for h,j,r in [(2,3,F(1,14)),(3,5,F(161,1860))]:
        x,y=Fhj(h,j)
        check(F(x,Q)<=r<=F(y,Q))
        print('F',h,j,'contains',r)
    print('backward policy check: all g_2,g_3 negative and g_4,...,g_48 positive')
    for j in [2,3,4,48]:
        print('g',j,'in',decimal(g[j][0],18),decimal(g[j][1],18,True))
    print('S48 forward',decimal(S[48][0],32),decimal(S[48][1],32,True))
    print('S48 backward',decimal(opt[0],32),decimal(opt[1],32,True))
    a,b=alpha(80)
    c,d=S[K]
    tail=F(1,1<<(K+1))
    print('alpha interval',decimal(a,22),decimal(b,22,True))
    print('beta interval',decimal(a-d-tail,21),decimal(b-c+tail,21,True))
    check(F('1.519609879019649')<a-d-tail<=b-c+tail<F('1.519609879019654'))
    print('All finite claims verified conditional on the first-return model.')
if __name__=='__main__':main()

