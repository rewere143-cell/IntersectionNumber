"""Independent full count by exact set cover of the original graph."""
from itertools import combinations
from math import comb
from functools import cache

for n in range(7):
    edges=list(combinations(range(n),2))
    pair={e:1<<i for i,e in enumerate(edges)}
    m=len(edges)
    def edge_set(vertices):
        return sum(pair[e] for e in combinations(vertices,2))
    all_cliques=[edge_set(c) for k in range(n,1,-1)
                 for c in combinations(range(n),k)]
    def intersection_number(G):
        cliques=[]
        for c in all_cliques:
            if c&G==c and not any(c&D==c for D in cliques):
                cliques.append(c)
        @cache
        def cover(U):
            if not U: return 0
            bit=U&(-U)
            return 1+min(cover(U&~c) for c in cliques if c&bit)
        return cover(G)
    best=[0]*(m+1)
    for G in range(1<<m):
        j=G.bit_count()
        best[j]=max(best[j],intersection_number(G))
    expected=[min(j,next(a*a//4 for a in range(1,2*n+3) if a*a//4>m-j))
              for j in range(m+1)]
    assert best==expected
    print(n,best)

