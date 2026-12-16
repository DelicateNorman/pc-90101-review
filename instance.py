"""Column construction for Physics Commons 90101, case 7."""
from itertools import permutations,product,combinations
from collections import Counter
from pathlib import Path
from hashlib import sha256

if not __debug__:
    raise RuntimeError('Enable Python assertions')


G=[x+y for x in [(1,2,3),(2,3,1),(3,1,2)] for y in permutations((4,5,6))]
def perm(*cycles):
    a=list(range(1,7))
    for t in cycles:
        for x,y in zip(t,t[1:]+t[:1]):a[x-1]=y
    return tuple(a)
def mul(x,y):return tuple(y[i-1] for i in x)
def inv(x):return tuple(x.index(i)+1 for i in range(1,7))
A=[perm(),perm(),perm((5,6)),perm((5,6)),perm((1,3,2),(4,5,6)),perm((1,3,2),(4,5)),perm((1,3,2),(4,5)),perm((1,3,2),(4,6,5))]
B=[perm(),perm((5,6)),perm((4,5,6)),perm((1,3,2),(4,5)),perm((1,2,3),(4,5)),perm((1,3,2),(4,6))]
HA=[1,2,4,8,14,13,11,7]
GA=[14,13,11,7,1,2,4,8]
HB=[1,2,4,6,5,3]
GB=[6,5,3,1,2,4]
P=[0,1,5,4,3,2]
def tensor(u,v):return sum(v<<(3*r) for r in range(4) if (u>>r)&1)
def graph(p=P):
    X=[];Z=[]
    for i,j,g in product(range(8),range(6),G):
        l=mul(inv(A[i]),g)
        X.append(((G.index(g),tensor(HA[i],GB[j])),(G.index(mul(l,B[j])),tensor(HA[i],GB[p[j]]))))
        Z.append(((G.index(mul(g,B[j])),tensor(GA[i],HB[p[j]])),(G.index(l),tensor(GA[i],HB[j]))))
    return X,Z
def rows(g):
    R=[0]*432
    for q,ends in enumerate(g):
        for k,(v,label) in enumerate(ends):
            for t in range(12):
                if (label>>t)&1:R[216*k+18*t+v]|=1<<q
    return R
def add(b,v):
    while v:
        k=v.bit_length()-1
        if k in b:v^=b[k]
        else:b[k]=v;return True
    return False
def basis(R):
    b={}
    for x in R:add(b,x)
    return b
def tags(H,S):
    b=basis(S);a=basis(H);T=[]
    for i in range(864):
        if i not in b:
            v=1<<i
            for j,z in sorted(b.items()):
                if (z&v).bit_count()%2:v|=1<<j
            if add(a,v):T.append(v)
    assert len(a)+len(b)==864
    return T

# Found respectively in middle (F=57, s=8) and seven (F=53, s=7).
WX = [3,39,61,62,72,97,98,288,290,295,297,304,305,396,398,403,405,412,413,
      544,580,612,626,629,652,688,722,727,729,734,736,760,796,830,835,837,842,844]
WZ = [340,343,345,354,388,389,415,424,425,444,445,449,460,461,463,466,467,
      480,481,484,485,487,489,525,556,568,569,570,595,597,633,664,676,677,678,703,705,741]
DIGEST = {'X0':'001c71478995153a099cd8bfa68092f18166d599d0e1c6a4ce5a0d5b12f72a93',
          'Z1':'b7fb50321e66dddf28561560bffff29223bb0e4cacf0ed14e174afdea0aa0810',
          'plan':'c8d40ac046af524a37a892cc93e0b9a7d927c697ba3854b83575d1771c2be250'}

def rank(words):
    # Opposite pivot convention to basis().
    b={}
    for v in words:
        while v:
            if v&-v not in b:
                b[v&-v]=v
                break
            v^=b[v&-v]
    return len(b)


def witness(q,H,S,weight=38):
    assert len(set(q))==len(q)==weight and min(q)>=0 and max(q)<864
    v=sum(1<<j for j in q)
    assert all((v&x).bit_count()%2==0 for x in H)
    assert rank(S+[v])==429
    return v


def row_build(a,b,ha,ga,hb,gb,p):
    """Read Julia's one-per-row permutations forward; explicit tuples."""
    matrices=[]
    for s in (0,1):
        H=[]
        for c,i,j,g in product(range(2),range(4),range(3),G):
            w=0
            for t,x in enumerate(a):
                if not ((ga if s else ha)[t]>>i&1):continue
                for u,y in enumerate(b):
                    if not ((hb if s else gb)[p[u] if s^c else u]>>j&1):continue
                    h=g
                    if c:h=tuple(h[r-1] for r in x)
                    if s^c:h=tuple(y.index(r)+1 for r in h)
                    w^=1<<(18*(6*t+u)+G.index(h))
            H.append(w)
        matrices.append(H)
    return matrices


def groups(g,H,S,c):
    T=tags(H,S)
    assert len(T)==8 and rank(H+T)==436
    assert not any((v&t).bit_count()%2 for t in T for v in S)
    out=[[] for _ in range(18)]
    for q,pair in enumerate(g):
        (x,l),(y,r)=pair[c],pair[1-c]
        t=sum(((v>>q)&1)<<i for i,v in enumerate(T))
        out[x].append((l,y,r,t,q))
    return out,T


def validate(records,H,S,c):
    matrix=[0]*432
    trows=[0]*8
    used=[]
    assert len(records)==18
    labels=[v[0] for v in records[0]]
    assert len(labels)==len(set(labels))==48 and min(labels)>0
    for x,L in enumerate(records):
        assert [v[0] for v in L]==labels
        for l,y,r,t,q in L:
            assert 0<l<4096 and 0<r<4096 and 0<=y<18 and 0<=t<256 and 0<=q<864
            used.append(q)
            for v,z,h in [(x,l,c),(y,r,1-c)]:
                for j in range(12):
                    matrix[216*h+18*j+v]|=((z>>j)&1)<<q
            for i in range(8):
                trows[i]|=((t>>i)&1)<<q
    assert sorted(used)==list(range(864))
    assert matrix==H and rank(H+trows)==436
    assert not any((v&t).bit_count()%2 for t in trows for v in S)
    return trows


def local_counts(labels):
    dp=[[0]*4096 for _ in range(8)]
    dp[0][0]=1
    for x in labels:
        for d in range(7,0,-1):
            for y,k in enumerate(dp[d-1]):
                dp[d][x^y]+=k
    assert [a[0] for a in dp]==[1,0,0,32,108,672,3808,17472]


def four(records):
    # Use all 432 checks, both before and after appending the tags.
    cols=[[(l<<(216+12*i))|(r<<(12*y)) for l,y,r,t,q in L] for i,L in enumerate(records)]
    aug=[[a|(e[3]<<432) for a,e in zip(M,L)] for M,L in zip(cols,records)]
    null={}
    for F in combinations(range(18),4):
        r=rank(z for i in F for z in cols[i])
        assert rank(z for i in F for z in aug[i])==r
        assert 0<=192-r<=24
        f=min(sum(1<<((x+i)%18) for x in F) for i in (0,6,12))
        assert null.setdefault(f,192-r)==192-r
    assert len(null)==1020
    return null


def prepare():
    gx,gz=graph()
    X,Z=rows(gx),rows(gz)
    assert [X,Z]==row_build(A,B,HA,GA,HB,GB,P)
    assert len(set(G))==18 and sorted(G)==G
    assert all(mul(x,y) in G for x,y in product(G,G))
    assert all(mul(x,G[6])==mul(G[6],x)==G[(i+6)%18] for i,x in enumerate(G))
    assert not any((x&z).bit_count()%2 for x in X for z in Z)
    for H in [X,Z]:
        assert len(H)==432 and rank(H)==428
        assert all(r.bit_count()==12 for r in H)
        ones=0
        for j,r in enumerate(H):
            if j>=216 or (j//18)%3==2:ones^=r
            shifted=sum(1<<(i//18*18+(i+6)%18) for i in range(864) if r>>i&1)
            assert H[j//18*18+(j+6)%18]==shifted
        assert ones==(1<<864)-1
    print('Rows and columns agree. CSS, ranks 428, row weights 12, parity identities and translations OK.')
    null={}
    for name,g,H,S,c,q in [('X0',gz,Z,X,0,WX),('Z1',gx,X,Z,1,WZ)]:
        v=witness(q,H,S)
        L,T=groups(g,H,S,c)
        assert validate(L,H,S,c)==T
        loc=[z[0] for z in L[0]]
        local_counts(loc)
        print(name,'weight 38, zero syndrome, rank 428 -> 429; odd overlaps with tags',
              [j for j,r in enumerate(T) if (v&r).bit_count()%2])
        null[name]=four(L)
        print(name,'four-source nullities',sorted(Counter(null[name].values()).items()))
        raw=''.join('%d %d %d %d %d\n'%e for row in L for e in row).encode()
        assert sha256(raw).hexdigest()==DIGEST[name]
        Path('lift'+name+'.dat').write_bytes(raw)
    return null,{'X0':(Z,X),'Z1':(X,Z)}


if __name__=='__main__':
    prepare()
