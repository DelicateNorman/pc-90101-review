"""Optional comparison with the two pinned upstream files, not a Julia execution."""
from ast import literal_eval
from pathlib import Path
from hashlib import sha256
import sys
from instance import A,B,HA,GA,HB,GB,P,graph,rows,row_build


def read(test,constructor):
    raw=Path(test).read_bytes()
    assert sha256(raw).hexdigest()=='987fa879352a5872e96259d1a083a53cbcdc5d7bcba1ed7fd82a131edc1483be'
    assert sha256(Path(constructor).read_bytes()).hexdigest()=='e42e10f6f3014cf020e95b53396a383199266ba568ba253ab40e77bf92cc744b'
    src=raw.decode()
    entry=src.split('    cases = [')[1].split('name = ')[7].split('name = ')[0]
    assert all(k in entry for k in ('group = (18, 3)', 'ca = :c844', 'cb = :c633',
                                      'p1 = 1:8,', 'dx = 42,', 'dz = 40,'))
    def matrix(key):
        body=src.split('    '+key+' = [')[1].split(']')[0]
        mat=[list(map(int,r.split())) for r in body.strip().split(';')]
        return [sum(t<<k for k,t in enumerate(col)) for col in zip(*mat)]
    def array(key):
        return literal_eval('['+entry.split(key+' = [')[1].split(']')[0]+']')
    def images(cycles):
        y=[1,2,3,4,5,6]
        for cycle in cycles:
            for i,x in enumerate(cycle):
                y[x-1]=cycle[(i+1)%len(cycle)]
        return tuple(y)
    a,b=([images(z) for z in array(key)] for key in ('A','B'))
    p=[i-1 for i in array('p2')]
    ha,ga,hb,gb=map(matrix,['H844','G844','H633','G633'])
    assert (a,b,ha,ga,hb,gb,p)==(A,B,HA,GA,HB,GB,P)
    assert row_build(a,b,ha,ga,hb,gb,p)==list(map(rows,graph()))
    print('Both Julia digests; entry 7, generators, local codes, permutations, full matrices OK.')


if __name__=='__main__':
    read(*sys.argv[1:])
