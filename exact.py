"""Deterministic rational checks. No input data, sampling, fitted model or external solver."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from functools import lru_cache

def check(x):
    if not x: raise ArithmeticError('counterexample')

def parts(n,m=1):
    if not n: yield ()
    for a in range(m,n+1):
        for b in parts(n-a,a):yield (a,)+b

@lru_cache(None)
def sets(w):
    return {sum(g) for n in range(len(w)+1) for g in combinations(w,n)}

def fast(w,s,a):
    """One branch. All arguments use the same mass unit. a is the risk cap."""
    if not s:return Q(0)
    b=1-a
    u=s/b
    h=u-s
    small=sum(wi for wi in w if wi<=h)
    large=tuple(wi for wi in w if wi>h)
    def sums(v):
        for k in range(min(len(v),int(1/a))+1):
            for g in combinations(v,k):
                r=sum(g)
                if r<=u:yield r
    if any(t+small>=s for t in sums(large)):return Q(s)
    best=Q(0)
    for j,v in enumerate(large):
        if v in large[:j]:continue
        for t in sums(large[:j]+large[j+1:]):
            if t+v<=u:continue
            for r in (t,t+small):
                check(r<s and r+v>u)
                best=max(best,r+(s-r)*a*r/(b*v-s+r))
    return best

def independent(w,s,a):
    # Each vertex of the success-mass box section has at most one unfilled coordinate.
    # Enumerate vertices, then solve the one-knapsack release LP by all limiting prices.
    b=1-a
    best=0
    for j,v in enumerate(w):
        if v in w[:j]:continue
        other=w[:j]+w[j+1:]
        for t in sets(other):
            c=s-t
            if 0<=c<=v:
                # Pure failures are excluded. The remaining two types have masses t and v.
                prices=[Q(0)]
                if b*v>c: prices.append(c/(b*v-c))
                best=max(best,min(t*(1+a*p)+max(0,c+p*(c-b*v)) for p in prices))
    return best

def full_flow(w,p,a,active=False):
    # Independent test. Enumerate assignments and use all Hall cuts on four success states.
    s=[sum(p[i] for i in range(4) if i&j) for j in (1,2)]
    # Discard partial assignments as soon as a branch exceeds its maximum possible denominator.
    visited=set()
    def assign(i,r):
        key=(i,tuple(r))
        if key in visited:return
        visited.add(key)
        if i==len(w):
            yield r
            return
        for j in range(4):
            v=list(r)
            v[j]+=w[i]
            if all((1-a)*(v[k]+v[3])<=s[k-1] for k in (1,2)):
                yield from assign(i+1,v)
    for r in assign(0,[0]*4):
        if any((1-a)*sum(r[i] for i in range(4) if i&j)>s[j-1] for j in (1,2)):continue
        if sum(abs(v-u) for v,u in zip(p,r))>2*a*(1-r[0] if active else 1):continue
        if all(sum(p[i] for i in range(4) if mask>>i&1)<=sum(r[j] for j in range(4)
              if any((mask>>i&1) and (j&i)==i for i in range(4))) for mask in range(1,16)):return True
    return False

def thin():
    # One cell, three actions, four patterns. Test the entire table, including a randomized atom.
    theta=Q(9,10)
    T=(Q(1,6),Q(1,3),Q(1,2))
    mass=(Q(3,10),Q(2,5),Q(1,5),Q(1,10))
    keep=(Q(7,25),Q(37,100),Q(9,50),mass[-1])
    law=[tuple(Q(x,sum(v)) for x in v) for v in ((1,2,3,4),(4,3,2,1),(1,0,2,3),(2,2,1,2))]
    rule=[(1,0,0),(0,1,0),(0,0,1),(Q(2,5),0,Q(3,5))]
    pooled=[sum((m-k)*v[j] for m,k,v in zip(mass,keep,law)) for j in range(4)]
    check(sum(pooled)==1-sum(keep))
    for z in range(4):
        joint=[]
        for a in range(3):
            before=base=0
            after=pooled[z]*T[a]
            for m,k,v,r in zip(mass,keep,law,rule):
                rate=theta*m/k
                check(0<=rate<=1)
                before+=m*v[z]*r[a]
                base+=m*v[z]*T[a]
                after+=k*v[z]*(rate*r[a]+(1-rate)*T[a])
            check(after==theta*before+(1-theta)*base)
            joint.append(after)
        check(sum(joint)==sum(m*v[z] for m,v in zip(mass,law)))

def main():
    thin()
    n1=n2=0
    for n in range(1,14):
        for w in parts(n):
            for s in (Q(t,2) for t in range(2*n+1)):
                for a in (Q(1,20),Q(1,5),Q(2,5),Q(2,3)):
                    check(fast(w,s,a)==independent(w,s,a))
                    n1+=1
    for n in range(1,10):
        for w in parts(n):
            for a in (Q(1,20),Q(1,5),Q(2,5)):
                x=Q(1,20)
                h=Q(3,5)
                u=Q(3,10)
                p=(h+x,x+a*u,a*(u+x),u-a*(2*u+x))
                check(sum(p)==1)
                check(full_flow((h,u)+tuple(Q(i,10*n) for i in w),p,a)==(Q(n,2) in sets(w)))
                # Second witness: impose an additional conditional error cap among all refined reports.
                q=(1-x-(1-a)*u,x,a*x,(1-a)*u-a*x)
                check(sum(q)==1 and min(q)>=0)
                check(full_flow((h,u)+tuple(Q(i,10*n) for i in w),q,a,True)==(Q(n,2) in sets(w)))
                check(full_flow((h,u)+tuple(Q(i,10*n) for i in w),q,a)==any(x-a*u<=Q(i,10*n)<=x for i in sets(w)))
                n2+=1
    a=Q(1,20)
    check(fast((20,20),35,a)==Q(95,4))
    check(fast((20,20),35,a)/200==Q(19,160))
    check(fast((40,),35,a)==0)
    check(fast((1,1),Q(7,4),a)/10==Q(19,160))
    check(fast((1,1),Q(39,20),a)==Q(39,20))
    # I4 with marginals .04 per branch. I5 disjoint, separate cap only on all reports.
    check(Q(24,25)*Q(1,2)*(1+Q(1,4))==Q(3,5))
    check(Q(1,25)*Q(5,4)==a)
    # Known joint pattern: strict below .05 vs .08, and overlap sensitivity.
    check(full_flow((Q(2,25),Q(23,25)),(Q(23,25),0,0,Q(2,25)),a))
    check(not full_flow((Q(2,25),Q(23,25)),(Q(21,25),Q(2,25),Q(2,25),0),a))
    check((1-2*a)*Q(2,25)==Q(9,125))
    # Tiny finite adverse examples, suppression, maintenance of a clean incumbent.
    check((Q(1,10)-a)/(1-a)==Q(1,19))
    check(Q(2,5)-a-(1-a)*Q(1,5)==Q(4,25))
    # Two branch risks .04 with disjoint errors and always-correct fallback.
    check(Q(1,25)*2>a)
    # In the two-category example with exact margins the overlap cutoff is .072.
    for theta,k in [(Q(9,125),41),(Q(9,10),2)]:
        check((1-theta)**k<a<=(1-theta)**(k-1))
    # Conditional squared deviations in the two-stratum counterexample.
    check(Q(1,4)+Q(1,100)==Q(26,100)==(1+4*Q(1,100))/4)
    # Exact binomial planning for one-sided tests.
    for gamma,k in [(Q(1,20),59),(Q(1,200),104)]:
        check((1-a)**k<gamma<=(1-a)**(k-1))
    def cdf(n,k,p):
        return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k+1))
    for n,k in [(59,0),(100,1),(200,4)]:
        check(cdf(n,k,a)<a<=cdf(n,k+1,a))
    print('PASS',n1,'one-branch comparisons |',n2,'ordinary +',n2,'active-risk +',n2,'removed-cap intervals | thinning, cases and tails')
if __name__=='__main__':main()
