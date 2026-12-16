"""Compare with #1743 using our independently built checks and no quotient tags."""
import sys
from pathlib import Path
from instance import A,B,HA,GA,HB,GB,P,row_build,rank,WX,WZ,witness
from shorten import shorten

def check(folder):
    X,Z=row_build(A,B,HA,GA,HB,GB,P)
    data=(folder/'witness.txt').read_text().splitlines()
    assert len(data)==2
    for line,(sec,H,S,q,idx) in zip(data,[('X',Z,X,WX,1254),('Z',X,Z,WZ,1952)]):
        tag,*raw=line.split()
        assert tag==sec
        w=witness(list(map(int,raw)),H,S)
        v=witness(q,H,S)
        diff=w^v
        assert rank(S+[diff])==428
        print(sec,'published support OK. Difference weight',diff.bit_count(),'in stabilizer space.')
        if diff:
            assert sec=='X' and diff==X[224]^X[242]^X[260]
            print('Difference equals X stabilizer rows 224 + 242 + 260 (zero-based Julia block layout).')
        assert bool(diff)==(sec=='X')
        records=[tuple(map(int,line.split())) for line in (folder/(sec+'36.txt')).read_text().splitlines()]
        assert len(records)==2856 and all(len(r)==28 for r in records)
        def rot(x):
            return ((x&4095)<<6)|(x>>12)
        reps=sorted(m for m in range(1<<18) if m.bit_count()==5 and m>max(rot(m),rot(rot(m))))
        assert [(r[0],r[1]) for r in records]==list(enumerate(reps))
        assert [r[0] for r in records if r[3]]==[idx]
        print(sec,'exceptional record',records[idx][:4])
        print('totals',[sum(sum(r[j::3]) for r in records) for j in (4,5,6)])
        F=(0,1,6,11,15) if sec=='X' else (0,2,9,11,13)
        m=sum(1<<i for i in F)
        assert max(m,rot(m),rot(rot(m)))==records[idx][1]
        assert shorten(H,S,1,18,6)==(70 if sec=='X' else 60)

if __name__=='__main__':
    check(Path(sys.argv[1]))
