"""Check the schedule exported by high --plan without using its generator."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations as C

V=range(18)
pack=lambda S:sum(1<<x for x in S)
def rot(m,r):return pack((x+r)%18 for x in V if (m>>x)&1)

@lru_cache(None)
def canonical(m):
    return min((rot(m,r),r) for r in (0,6,12))

@lru_cache(None)
def orbits(n):
    return {canonical(pack(S))[0] for S in C(V,n)}


def read(rows):
    allrows=defaultdict(list)
    for row in rows:
        f,k,*p=map(int,row.split())
        assert f in orbits(4) and k in [1,2,12]
        assert len(p)==len(set(p))==(8 if k==12 else 3)
        assert min(p)>=0 and max(p)<14
        allrows[f].append((k,*p))
    return allrows


def certify(allrows):
    D={5:defaultdict(set),6:defaultdict(set)}
    whole=set()
    for f,entries in allrows.items():
        outside=[x for x in V if not (f>>x)&1]
        for k,*pos in entries:
            qs=[outside[x] for x in pos]
            if k==12:
                whole.add(canonical(f|pack(qs))[0])
            else:
                h,r=canonical(f|pack(qs[:k]))
                D[4+k][h].add((rot(f,r),rot(pack(qs[k:]),r)))
    assert whole==orbits(12)
    assert all(sum(x<11 for x in q)>=3 for q in C(range(14),6))
    assert all(max(sum(x<7 for x in q),sum(x>=7 for x in q))>=4 for q in C(range(14),7))
    # Each requirement below is checked in the canonical orientation
    # even when the original high set admits nontrivial translations.
    for s in [5,6]:
        assert set(D[s])==orbits(s)
        tested=0
        for h,options in D[s].items():
            heavy=[x for x in V if (h>>x)&1]
            low=[x for x in V if x not in heavy]
            for exc in C(heavy,6-s):
                E=pack(exc)
                need={l for g,l in options if g&E==E}
                assert need
                for Y in C(low,10-s):
                    y=pack(Y)
                    assert any(l&y==l for l in need),(s,h,E,Y)
                    tested+=1
        print(s,len(D[s]),'requirements',tested)
    print('size 12',len(whole),'occupied-set orbits')
def profiles(n,b=36,cap=36):
    if not n:
        yield ()
        return
    for k in range(3,min(b-3*(n-1),cap)+1):
        for p in profiles(n-1,b-k,k):
            yield (k,)+p


def checkdegrees():
    for n in range(5,13):
        count=0
        for d in profiles(n):
            count+=1
            q=d[4:]
            if n==5:assert q[0]<=7
            if n==6:assert q[0]<=7 and q[1]<=6
            if n==7:assert q[0]<=6 and (q[1]<=5 or (q[1]==6 and q[2]==3))
            if n==8:assert q[0]+q[3]<=8 and q[1]+q[2]<=8
            if n==9:assert q[0]<=4
            if n==10:
                h=sum(x>3 for x in d)
                assert h<=6 and (h<=4 or sum(x>4 for x in d)<=6-h)
            if n>=11:assert q[0]==3
        print(n,count)
    assert all(max(sum(i<7 for i in u),sum(i>=7 for i in u))>=3 for u in C(range(14),5))


if __name__=='__main__':
    checkdegrees()
    certify(read(open('plan.txt')))
