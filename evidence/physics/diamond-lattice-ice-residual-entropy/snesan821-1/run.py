from fractions import Fraction
from math import factorial
import json

def counts(K):
    """Rooted oriented closed trails via a finite ball of B-sublattice vertices."""
    D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
    def add(a,b): return tuple(x+y for x,y in zip(a,b))
    def sub(a,b): return tuple(x-y for x,y in zip(a,b))
    def dist(v): return max(sum(max(0,x) for x in v),sum(max(0,-x) for x in v))
    h=K//2
    B=[(0,0,0)]+[(x,y,z) for x in range(-h,h+1)
                             for y in range(-h,h+1)
                             for z in range(-h,h+1)
                             if (x,y,z)!=(0,0,0) and dist((x,y,z))<=h]
    b_lookup={b:i for i,b in enumerate(B)}
    a_lookup={}
    adj=[]
    for b in B:
        opts=[]
        for i,di in enumerate(D):
            a=sub(b,di)
            ai=a_lookup.setdefault(a,len(a_lookup))
            for j,dj in enumerate(D):
                if i==j: continue
                c=add(a,dj);ci=b_lookup.get(c)
                if ci is not None: opts.append((ai,ci,dist(c)))
        adj.append(tuple(opts))
    seen=bytearray(len(B)); seen[0]=1
    ac=bytearray(len(a_lookup))
    tallies=[[0]*(K+1) for _ in range(K+1)]
    def dfs(cur,prev,first,steps,r):
        for a,b,db in adj[cur]:
            if a==prev: continue
            visits=ac[a]
            if visits>=2: continue
            repeat=r+visits
            if b==0:
                if steps>=3 and a!=first:tallies[steps][repeat]+=1
            elif steps<K and db+steps<=K and not seen[b]:
                ac[a]=visits+1;seen[b]=1
                dfs(b,a,a if first<0 else first,steps+1,repeat)
                ac[a]=visits;seen[b]=0
    # Restrict the first half-edge choices (i,j) to (0,1).
    # All 12 ordered distinct pairs form one automorphism orbit
    # of the rooted diamond lattice; see README for the explicit action.
    a0=a_lookup[(0,0,0)]
    b1=b_lookup[(1,0,0)]
    ac[a0]=1
    seen[b1]=1
    dfs(b1,a0,a0,2,0)
    return [[12*n for n in row] for row in tallies]

def correction(tallies):
    return sum((Fraction(n,4*k*3**(2*k-r))
                for k,row in enumerate(tallies) if k>=3
                for r,n in enumerate(row) if r and n), Fraction(0))

def lower_bound(S_exact):
    ln_lower=2*sum((Fraction(1,(2*j+1)*7**(2*j+1)) for j in range(12)),Fraction(0))
    x=3*S_exact*ln_lower
    return Fraction(3,2)*sum((x**j/factorial(j) for j in range(12)),Fraction(0))

def floor_decimal(a,n=12):
    intvalue=(a.numerator*10**n)//a.denominator
    return f"{intvalue//10**n}.{intvalue%10**n:0{n}d}"

# Guttmann--Jensen appendix, Table 12, Clisby's diamond polygon
# counts per lattice vertex for even lengths 6,...,34.
P = (2,3,24,94,582,3126,19402,118110,759846,4930656,32852424,
     221672022,1519813822,10538532360,73902970188)
UPPER = "30553974767/20000000000"

if __name__ == "__main__":
    K = 12
    hist = counts(K)
    assert all(hist[k][0] == 4*k*P[k-3] for k in range(3,K+1))
    L = correction(hist)
    S34 = sum((Fraction(n,3**ell)
               for n,ell in zip(P,range(6,35,2))), Fraction(0))
    lower = floor_decimal(lower_bound(S34+L),15)
    assert Fraction(lower) > Fraction("1.5054624302")
    print(json.dumps({"interval":[lower,UPPER]}))
