"""Build and verify the edge clique cover. Python 3.10 or later, no dependencies.

The input to cover(G) is a symmetric list of sets of neighbors on 0,...,n-1.
Running the file exercises the construction on all graphs through six vertices
and on larger examples, including the graphs in the lower bound.
"""
from collections import Counter
from itertools import combinations
from math import isqrt
from random import Random

def T(n):
    return n*n//4

def limit(G):
    n = len(G)
    m = sum(map(len,G)) // 2
    M = n*(n-1)//2 - m
    a = 1 + isqrt(4*M+3)
    assert T(a-1) <= M < T(a)
    return min(m,T(a))

def parts(G):
    left = set(range(len(G)))
    A = []
    while True:
        C = next(({v,w,z} for v in left for w in G[v]&left
                  for z in G[v]&G[w]&left), None)
        if not C:
            return A,left
        while True:
            changes = {}
            for v in left-C:
                missing = C-G[v]
                if not missing:
                    C.add(v)
                    break
                if len(missing)==1:
                    x, = missing
                    same = changes.setdefault(x,set())
                    if same & G[v]:
                        C.remove(x)
                        C.update([v,min(same&G[v])])
                        break
                    same.add(v)
            else:
                break
        A.append(C)
        left -= C

def complete_bipartite(G,H,y,A):
    M = []
    left = set(H)
    while left:
        v = left.pop()
        if left&G[v]:
            w = min(left&G[v])
            left.remove(w)
            M.append((v,w))
    L = []
    for e in M:
        if any(len(C-G[v])!=1 for C in A for v in e):
            continue
        if all(sum(y in G[x] for x in e for y in f)==2 for f in L):
            L.append(e)
    assert len(L)>=y
    V = set().union(*(set(e) for e in L[:y]))
    U = V&G[min(V)]
    assert len(U)==y and all(V&G[x]==U for x in V-U)
    return sorted(U),sorted(V-U)

def exchange(G,C,v,w,z):
    assert v in G[w] and z in G[w]&G[v]
    x, = C-G[v]
    y, = C-G[w]
    assert x!=y
    B = C-{x,y}
    Z = C&G[z]
    if Z <= B:
        return [{v}|(G[v]&C),{w}|(G[w]&C),{v,w,z}|Z]
    if y not in Z:
        x,y,v,w = y,x,w,v
    return [{v,w}|B,{v,z}|(Z-{x}),{w,x}|({z} if x in Z else set())]

def cover(G,stats=None):
    if stats is None:
        stats=Counter()
    single = [{a,b} for a in range(len(G)) for b in G[a] if a<b]
    if len(single)<=limit(G):
        stats['single edges']+=1
        return single
    A,H = parts(G)
    p,h = len(A),len(H)
    S = [sum(len(B)-2 for B in A[i+1:]) for i in range(p)]
    E = {frozenset((x,v)) for x in H for v in G[x]&H}
    d = T(h)-len(E)
    f = sum(len(C-G[v])-1 for C in A for v in H)
    y = h//2-d-f
    I = {}
    Q = {}
    for i,C in enumerate(A):
        for j in range(i+1,p):
            if all(len(C-G[z])==1 for z in A[j]):
                I[i] = j
        for v in H.union(*A[i+1:]):
            Q[i,v]={v}|(C&G[v])
    def output(extra,omit):
        ans = [C for i,C in enumerate(A) if i not in omit]
        ans += list(Q.values()) + list(map(set,E)) + extra
        return [C for C in ans if len(C)>=2]

    D = T(h+2*p)+sum(S)-d-limit(G)
    if D<=0:
        stats['original cover']+=1
        return output([],set())
    if y<=0:
        stats['omit internal']+=1
        return output([],set(I))
    U,V = complete_bipartite(G,H,y,A)
    if y+len(I)<=sum(S):
        stats['one matching']+=1
        omit=set(I)
        L=[]
        start=0
        for i in range(p-1):
            end=min(y,start+S[i]-(i in I))
            L.append(list(zip(U[start:end],V[start:end])))
            start=end
        assert start==y
    else:
        stats['factorization']+=1
        omit=set()
        assert y>=S[0]>=p-1
        L=[[(U[k],V[(k+i)%y]) for k in range(S[i])] for i in range(p-1)]
    extra=[]
    for i,X in enumerate(L):
        for j in range(i+1,p):
            used = set()
            bound = len(A[j])-2-(i in omit and j==I[i])
            for _ in range(min(bound,len(X))):
                v,w = X.pop()
                z = min((A[j]&G[v]&G[w])-used)
                used.add(z)
                for s in (v,w,z):
                    Q.pop((i,s))
                E.remove(frozenset((v,w)))
                extra.extend(exchange(G,A[i],v,w,z))
                stats['exchanges']+=1
        assert not X
    return output(extra,omit)

def verify(G,stats,sharp=False):
    R = cover(G,stats)
    assert len(R)<=limit(G)
    if sharp:
        assert len(R)==limit(G)
    C = [set() for _ in G]
    for X in R:
        for v in X:
            C[v].update(X-{v})
    assert C==G
    stats['instances']+=1

def graph(n,edges):
    G=[set() for _ in range(n)]
    for u,v in edges:
        G[u].add(v)
        G[v].add(u)
    return G

if __name__=='__main__':
    stats=Counter()
    rng=Random(4359)
    for n in range(1,7):
        P=list(combinations(range(n),2))
        for mask in range(1<<len(P)):
            verify(graph(n,(e for i,e in enumerate(P) if mask>>i&1)),stats)
    print('Exhaustive through n=6:',stats)
    for n in range(3,26):
        P=list(combinations(range(n),2))
        for M in range(T(n-1)):
            a=1+isqrt(4*M+3)
            r=M-T(a-1)
            G=graph(n,((u,v) for u,v in P if (u<a//2<=v or a<=v) and not (v==a and u<r)))
            verify(G,stats,True)
    for n in range(7,51):
        P=list(combinations(range(n),2))
        for _ in range(30):
            verify(graph(n,rng.sample(P,rng.randrange(T(n),len(P)+1))),stats)
        for k in range(2,n//3+1):
            P1=[(i,j) for i,j in P if i%3 != j%3 or min(i,j)>=3*k]
            verify(graph(n,P1),stats)
            P2=[(i,j) for i,j in P if (i%2 != j%2 or i<k)]
            verify(graph(n,P2),stats)
            G=graph(n,((i,j) for i,j in P if (i<k and j>=k) or (j<k) or (i>=k and i%2!=j%2)))
            verify(G,stats)
    for k in range(2,14):
        for r in range(0,k*k//2+3):
            # Complete tripartite graphs give both uses of the matchings.
            t=k+r
            n=2*t+k
            C=[0,1,2]*k+[0,1]*r
            G=graph(n,((u,v) for u,v in combinations(range(n),2) if C[u]!=C[v]))
            verify(G,stats)
    print('All checks:',stats)
