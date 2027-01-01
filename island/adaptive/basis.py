"""All commuting Pauli bases, up to permutations of copies. No external data."""
from itertools import combinations, product
from functools import lru_cache
import math

def all_bases(q,real=False):
    """Binary coordinates (x,z) packed as x + 2**q*z. Project on x.
    RREF B with pivot set J. The kernel is B-perp on z. Lift B via a
    symmetric matrix on J; all other z entries can be cleared by the kernel.
    """
    for k in range(q+1):
        for piv in combinations(range(q),k):
            free=[i for i in range(q) if i not in piv]
            cells=[(i,j) for i,l in enumerate(piv) for j in free if j>l]
            tri=[(i,j) for i in range(k) for j in range(i+int(real),k)]
            for a in product((0,1),repeat=len(cells)):
                B=[1<<i for i in piv]
                for t,(i,j) in zip(a,cells):
                    B[i]|=t<<j
                kernel=[((1<<j)+sum(((b>>j)&1)<<i for i,b in zip(piv,B)))<<q for j in free]
                for h in range(1<<len(tri)):
                    rows=B[:]
                    for r,(i,j) in enumerate(tri):
                        if h>>r&1:
                            rows[i]|=1<<(q+piv[j])
                            rows[j]|=1<<(q+piv[i])
                    yield rows+kernel

def span(rows):
    g=[0]
    for p in rows:g+=[p^w for w in g]
    return g

def sign(a,b,q):
    """Sign for product of commuting Hermitian Paulis i^pop(x&z) X^x Z^z."""
    mask=(1<<q)-1
    def y(p):return (p&(p>>q)&mask).bit_count()
    e=(y(a)+y(b)-y(a^b)+2*((a>>q)&b&mask).bit_count())%4
    if e%2:raise ValueError("noncommuting")
    return 1-e

def signed_span(rows,q):
    g=[0]
    signs=[1]
    for r in rows:
        signs+=[s*sign(w,r,q) for w,s in zip(g,signs)]
        g+=[w^r for w in g]
    return g,signs

def representatives(q,real=False):
    """Deduplicate using adjacent transpositions; count all distinct subgroups."""
    N=1<<q
    trans=[]
    for j in range(q-1):
        def swap(x):
            a=((x>>j)^(x>>(j+1)))&1
            return x^(3*a<<j)
        trans.append([swap(w%N)+N*swap(w//N) for w in range(N*N)])
    from array import array
    def pack(key):return array("H",key).tobytes()
    seen=set()
    count=0
    for rows in all_bases(q,real):
        count+=1
        key=tuple(sorted(span(rows)))
        if pack(key) in seen:continue
        seen.add(pack(key))
        todo=[key]
        while todo:
            group=todo.pop()
            for table in trans:
                nxt=tuple(sorted(table[w] for w in group))
                if pack(nxt) not in seen:seen.add(pack(nxt));todo.append(nxt)
        yield rows
    if count!=len(seen) or count!=math.prod(1+(1<<i) for i in range(1-int(real),q+1-int(real))):
        raise ArithmeticError("basis enumeration")
