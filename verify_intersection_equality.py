"""Independent exact tests of equality for the edge clique cover bound.

Python 3.10+, standard library only. The exhaustive part uses all graphs
through seven vertices up to isomorphism, with a check that the computed
orbits account for every labeled graph. Edge clique cover numbers are
obtained by exact set cover, independently of the proof's construction.
"""
from functools import lru_cache
from itertools import combinations, permutations
from math import comb
from collections import Counter

def T(a):
    return a*a//4

def least_a(M):
    return next(a for a in range(1,2*M+4) if T(a)>M)

def edge_mask(edges, subset):
    return sum(1<<i for i,(x,y) in enumerate(edges) if x in subset and y in subset)

def balanced_bicliques(n,edges,a):
    pairs = set()
    for sub in combinations(range(n),a):
        inside = edge_mask(edges,sub)
        for A in combinations(sub,a//2):
            cross = sum(1<<j for j,(x,y) in enumerate(edges)
                        if x in sub and y in sub and (x in A)!=(y in A))
            pairs.add((inside,cross))
    return pairs

def theta(g,cliques):
    # Only maximal cliques are needed. An uncovered edge must be covered
    # by at least one of the maximal cliques containing it.
    maximal = []
    for h in cliques:
        if g & h == h and not any(c & h == h for c in maximal):
            maximal.append(h)
    def options(x):
        return [c for c in maximal if c & x]
    by_edge = sorted([(1<<i,options(1<<i)) for i in range(g.bit_length()) if g>>i&1],
                     key=lambda t:len(t[1]))
    @lru_cache(None)
    def cover(left):
        if not left:
            return 0
        i,choices = next(t for t in by_edge if t[0] & left)
        return 1+min(cover(left & ~c) for c in choices)
    return cover(g)

def exceptional(n,edges,g):
    # Connected components with at least one edge in the complement.
    adj=[set() for _ in range(n)]
    for i,(x,y) in enumerate(edges):
        if not g>>i&1:
            adj[x].add(y)
            adj[y].add(x)
    active={x for x in range(n) if adj[x]}
    components=[]
    while active:
        queue=[active.pop()]
        degrees=[]
        while queue:
            x=queue.pop()
            degrees.append(len(adj[x]))
            for v in adj[x]:
                if v in active:
                    queue.append(v)
                    active.remove(v)
        components.append(tuple(sorted(degrees)))
    # A connected simple 2-regular graph is a cycle.
    return sorted(components) in ([(1,1)]*5,[(2,)*3,(2,)*5],[(2,)*5,(3,)*4])

def check(n):
    edges = list(combinations(range(n),2))
    epos = {p:j for j,p in enumerate(edges)}
    image = [tuple(1<<epos[tuple(sorted((p[i],p[j])))] for i,j in edges)
             for p in permutations(range(n))]
    cliques = [edge_mask(edges,S) for j in range(n,1,-1)
               for S in combinations(range(n),j)]
    triangles=[edge_mask(edges,S) for S in combinations(range(n),3)]
    bicliques = {a:balanced_bicliques(n,edges,a) for a in range(2,n+1)}
    seen = bytearray(1<<len(edges))
    stats = Counter()
    for g in range(1<<len(edges)):
        if seen[g]:
            continue
        E = [i for i in range(len(edges)) if g>>i&1]
        orbit = {sum(p[i] for i in E) for p in image}
        for h in orbit:
            assert not seen[h]
            seen[h] = 1
        stats['unlabeled']+=1
        stats['labeled']+=len(orbit)
        m = len(E)
        M = len(edges)-m
        a = least_a(M)
        c = theta(g,cliques)
        assert c<=min(m,T(a))
        if m<=T(n):
            triangle_free=all(g&mask!=mask for mask in triangles)
            assert (c==m)==triangle_free
            stats['sparse']+=1
            continue
        found = any(g&inside==cross for inside,cross in bicliques[a])
        special = exceptional(n,edges,g)
        assert (c==T(a))==(found or special), (n,m,M,a,c,found,special,g)
        stats['dense']+=1
        stats['dense_labeled']+=len(orbit)
        if c==T(a):
            stats['dense_sharp']+=1
            stats['dense_sharp_labeled']+=len(orbit)
        if M<=T(a)-2:
            stats['domain_unlabeled']+=1
            stats['domain_labeled']+=len(orbit)
            assert (c==T(a))==found, (n,m,M,a,c,found,g)
            if found:
                stats['sharp_unlabeled']+=1
                stats['sharp_labeled']+=len(orbit)
        elif c==T(a) and not found:
            stats['endpoint_exceptions']+=1
    assert all(seen) and stats['labeled']==1<<comb(n,2)
    assert stats['unlabeled']==[0,1,2,4,11,34,156,1044][n]
    print('n =',n,dict(stats),flush=True)
    return stats

def cycle_plus_clique():
    for r in (3,4):
        for isolates in (0,1):
            n=r+5+isolates
            J=set(combinations(range(r),2))
            J.update((i,i+1) for i in range(r,r+4))
            J.add((r,r+4))
            edges=list(combinations(range(n),2))
            g=sum(1<<i for i,e in enumerate(edges) if e not in J)
            a=least_a(len(J))
            assert a==r+3 and len(J)==T(a)-1 and len(edges)-len(J)>T(n)
            assert exceptional(n,edges,g)
            assert not any(g&inside==cross for inside,cross in balanced_bicliques(n,edges,a))
            cliques=[edge_mask(edges,S) for j in range(n,1,-1)
                     for S in combinations(range(n),j)]
            result=theta(g,cliques)
            assert result==3*r==T(a)
            print(f'Complement K{r} + C5 + {isolates} isolate(s): theta = {result}.')
            
def five_pairs():
    # In K(2,2,2,2,2) every maximal clique is a choice of one vertex
    # from each part. Write a cover of at most five cliques as a binary
    # array with five rows, repeating a row if necessary. Complementing
    # columns independently lets the first row be all zero. All four
    # binary pairs must occur in each pair of columns. In particular,
    # the columns are distinct and nonzero. Their order is immaterial.
    n = 10
    E = [(i,j) for i,j in combinations(range(n),2) if i//2!=j//2]
    M = comb(n,2)-len(E)
    a = least_a(M)
    assert (M,a,T(a))==(5,5,6)
    edges = list(combinations(range(n),2))
    G = sum(1<<j for j,e in enumerate(edges) if e in E)
    assert exceptional(n,edges,G)
    assert not any(G&inside==cross for inside,cross in balanced_bicliques(n,edges,a))
    def covers(cols,rows):
        return all(len({((a>>r)&1,(b>>r)&1) for r in range(rows)})==4
                   for a,b in combinations(cols,2))
    checked = 0
    for vals in combinations(range(1,16),5):
        assert not covers([s<<1 for s in vals],5)
        checked+=1
    assert checked==3003
    # The following five columns have pairwise distinct three-element
    # supports in the last five rows, hence all four pairs occur.
    columns = [sum(1<<i for i in s) for s in list(combinations(range(1,6),3))[:5]]
    assert covers(columns,6)
    cliques = [tuple(2*i+((x>>r)&1) for i,x in enumerate(columns)) for r in range(6)]
    assert set(E)=={e for C in cliques for e in combinations(C,2)}
    print('K(2,2,2,2,2):',checked,'normalized five-row arrays rejected.')
    print('Six maximal cliques:',cliques)
    print('No induced K(2,3), and theta = 6.')

if __name__=='__main__':
    total = Counter()
    for n in range(1,8):
        total.update(check(n))
    print('Total:',dict(total))
    five_pairs()
    cycle_plus_clique()
