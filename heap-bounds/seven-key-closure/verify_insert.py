"""Local eight-key exact comparison DP. Requires Python 3.10+ only.
Convention: rank zero denotes the largest key. Labels 0..6 are an
input colored heap; 7 is the newly inserted key x.
"""
from itertools import permutations,combinations,product
from collections import defaultdict,Counter
from functools import cache
from fractions import Fraction as F
colors=['000','001','011','100','101','110','111']
def check(t):
    if not t:raise ArithmeticError('verification failed')
def heap(t):return all(t[(i-1)//2]<t[i] for i in range(1,7))
data=[r for r in permutations(range(8)) if heap(r)]
H=[r for r in permutations(range(7)) if heap(r)]
check((len(data),len(H))==(640,80))
U=(1<<640)-1
queries={(i,j):sum(1<<k for k,r in enumerate(data) if r[i]<r[j])
         for i,j in permutations(range(8),2)}
Q={p:queries[p] for p in combinations(range(8),2) if queries[p] not in (0,U)}
roots={}
for name in colors:
    bits=U
    for c,k in zip(name,(1,3,5)):
        if c=='1':bits&=queries[k,k+1]
    check(bits.bit_count()==640>>name.count('1'))
    roots[name]=bits

# For every candidate output labelling, collect input worlds compatible with
# the ordinary heap order on that output. A terminal is allowed iff *all*
# 80/2^f extensions of its f-flag colored output are present in the world mask.
T=defaultdict(int)
for k,r in enumerate(data):
    e=tuple(r.index(i) for i in range(8)) # labels, descending
    for h in H:
        T[(e[0],)+tuple(e[i+1] for i in h)]|=1<<k
terminal={}
for t,worlds in T.items():
    pairs=[queries[t[i],t[i+1]] for i in (2,4,6)]
    for f,l,r in product((-1,0,1),repeat=3):
        s=worlds
        for x,q in zip((f,l,r),pairs):
            if x:s&=q if x==1 else ~q
        if s.bit_count()*(1<<sum(map(bool,(f,l,r))))!=80:continue
        a,b=int(bool(l)),int(bool(r))
        if f<0:a,b=b,a
        if not f:a,b=sorted((a,b))
        code=str(int(bool(f)))+str(a)+str(b)
        terminal.setdefault(s,{})[colors.index(code)]=t
check(len(terminal)==702 and all(len(q)==1 for q in terminal.values()))
def base_tree(s,delay):
    paths=[]
    for j,ranks in enumerate(data):
        if not (s>>j&1):continue
        r=s;steps=0
        def cmp(a,b):
            nonlocal r,steps
            q=queries[a,b]
            if (r&q) and (r&~q):steps+=1
            yes=ranks[a]<ranks[b]
            r&=q if yes else ~q
            return yes
        c=1 if cmp(1,2) else 2
        l,b=2*c+1,2*c+2
        if delay and (r&queries[l,b]) and (r&queries[b,l]):
            if not cmp(7,l):cmp(l,b)
            elif not cmp(7,c):cmp(7,b)
            else:cmp(7,0)
        else:
            p=l if cmp(l,b) else b
            if cmp(7,p) and cmp(7,c):cmp(7,0)
        check(len(terminal[r])==1)
        paths.append((int(ranks[7]==0),steps,next(iter(terminal[r]))))
    return Counter(paths)

top=queries[7,0]
def scorev(p,a,b): # twice the rewards
    return (0,a+b,2*(a+b),2*p,2*(p+b),2*(p+a),2*(p+a+b))
bases={s:[base_tree(s,k) for k in (0,1)] for s in roots.values()}
@cache
def moves(s):
    out=[]
    for pair,q in Q.items():
        a,b=s&q,s&~q
        if a and b and a.bit_count()%10==0:
            out.append((a,b,pair))
    return out
def solve(w0,w1,basecheck=False):
    w=(w0,w1)
    unit=(w0[0],w1[0]);rewards=[scorev(*z[1:]) for z in w]
    INF=10**20
    @cache
    def dp(s):
        A=(s&~top).bit_count();B=s.bit_count()-A
        v=2*(unit[0]*A+unit[1]*B)
        best=INF
        if s in terminal:
            check(bool(A)^bool(B))
            i=next(iter(terminal[s]))
            best=-(rewards[0][i]*A+rewards[1][i]*B)
        for l,r,_ in moves(s):
            best=min(best,v+dp(l)+dp(r))
        return best
    diff=[]
    for cc,s in roots.items():
        ref=[sum(c*(2*unit[g]*n-rewards[g][i]) for (g,n,i),c in t.items()) for t in bases[s]]
        if basecheck:
            xp=(unit[1]-w0[2]-w1[2])*(s.bit_count()//8)*2
            f={'000':F(1),'001':F(1,2),'011':F(0),'100':F(1),'101':F(1),'110':F(0),'111':F(0)}[cc]
            check(ref[0]-ref[1]==xp*f)
        diff.append(min(ref)-dp(s))
    dp.cache_clear()
    return diff

def main():
    print('insertion worlds',len(data),'exact output classes',len(terminal))
    print('color order',*colors)
    corner=0
    for z in (0,1):
        histogram=Counter()
        for lp in product((0,1),repeat=3):
            for hp in product((0,1) if z else (0,),repeat=3):
                x,y=(1,*lp),(z,*hp)
                gain=solve(x,y,True)
                check(gain==[0]*7)
                histogram['delay' if lp[1]+hp[1]<z else
                          'MR' if lp[1]+hp[1]>z else 'tie']+=1
                corner+=1
        print('z',z,'vertices',sum(histogram.values()),'thresholds on eligible branches',dict(histogram))
    check(corner==72)
    print('insertion states shared across objectives',moves.cache_info().currsize)
    print('PASS: all',corner*7,'endpoint-color checks, no positive gain')
if __name__=='__main__':main()
