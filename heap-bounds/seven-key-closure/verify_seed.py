"""Exact construction of a seven-key colored heap from scratch."""
from itertools import product,permutations,groupby
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as F
N=7
def check(t):
    if not t:raise AssertionError("test failed")
def insert(r,i,j):
    return tuple(x | (r[j]|1<<j) if (k==i or (x>>i)&1) else x for k,x in enumerate(r))
@cache
def canonical(r):
    arg=lambda i: (r[i].bit_count(),sum((x>>i)&1 for x in r))
    classes=[list(permutations(b)) for _,b in groupby(sorted(range(N),key=arg),key=arg)]
    best=None
    for w in product(*classes):
        order=sum(w,())
        row=tuple(sum(((r[i]>>j)&1)<<k for k,j in enumerate(order)) for i in order)
        if best is None or row<best:best=row
    return best
@cache
def sz(r,S=(1<<N)-1):
    if not S:return 1
    return sum(sz(r,S^(1<<j)) for j in range(N) if (S>>j)&1 and not S&r[j])
order=['000','001','011','100','101','110','111']
def get_terminals():
    out=defaultdict(list)
    for cc in order:
        r=(0,)*N
        for j in range(1,N):r=insert(r,(j-1)//2,j)
        for q,k in zip(cc,(1,3,5)):
            if q=='1':r=insert(r,k,k+1)
        r=canonical(r);check(sz(r)==80>>cc.count('1'))
        out[r].append(order.index(cc))
    return out
T=get_terminals()
def price(u,p,a,b):
    return (0,a+b,2*(a+b),2*p,2*(p+b),2*(p+a),2*(p+a+b))
@cache
def moves(r):
    s=[]
    for i in range(N):
        for j in range(i):
            if (r[i]>>j)&1 or (r[j]>>i)&1:continue
            l,m=canonical(insert(r,i,j)),canonical(insert(r,j,i))
            check(sz(l)+sz(m)==sz(r))
            if sz(l)%10==0:s.append((l,m,(i,j)))
    return s
def optimum(u,p,a,b):
    V=price(u,p,a,b)
    @cache
    def dp(r):
        g=min((-sz(r)*V[i] for i in T.get(r,[])),default=10**20)
        for l,m,_ in moves(r):g=min(g,dp(l)+dp(m)+2*u*sz(r))
        return g
    z=dp((0,)*N)
    cost=F(z,2*u*5040);dp.cache_clear()
    return cost
def mr():
    z=[0]*7;tot=0;cost=0
    for t in permutations(range(N)):
        def chk(i,j):
            nonlocal R,cost
            a,b=(i,j) if t[i]<t[j] else(j,i)
            if not (R[a]>>b)&1:
                R=insert(R,a,b);cost+=1
            return a
        R=(0,)*N
        def cherry(i): return chk(i,chk(2*i+1,2*i+2))
        u=cherry(1);v=cherry(2);c=chk(u,v)
        x,y=[i for i in ((1,3,4) if c==u else (2,5,6)) if i!=c]
        if chk(chk(x,y),0)==0:chk(0,c)
        C=T[canonical(R)]
        check(len(C)==1)
        z[C[0]]+=1
    print('orders',z,'cost',cost)
    check(cost==5040*149//21)
    return cost,z
if __name__=='__main__':
    check(len(T)==7 and all(len(v)==1 for v in T.values()))
    print('Exact terminal colors',order)
    cost,z=mr()
    for p,a,b in product((0,1),repeat=3):
        V=price(1,p,a,b)
        theory=F(2*cost-sum(i*j for i,j in zip(V,z)),2*5040)
        best=optimum(1,p,a,b)
        print('p,a,b',p,a,b,'MR',theory,'best',best,'improvement',theory-best)
        check(theory==best)
    print('PASS: seed states modulo relabelling',moves.cache_info().currsize)

