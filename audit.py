"""Independent structural checks. Full exclusion requires running the C++ searches."""
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import re
import subprocess as sp
from tempfile import TemporaryDirectory

import cover
import instance as I

DONE={'low':'5-6','seven':'7','middle':'8-9','high':'10-12'}
SIZES={'low':(5,6),'seven':(7,),'middle':(8,9),'high':(10,11,12)}


def compile_cpp(name,exe,control=False):
    flags=['-std=c++20','-march=native','-fopenmp','-Wall','-Wextra']
    if control:flags+=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
    else:flags+=['-O3']
    sp.run(['g++',*flags,name+'.cpp','-o',exe],check=True)


def plan(exe):
    b=sp.check_output([exe,'--plan'])
    assert sha256(b).hexdigest()==I.DIGEST['plan']
    lines=b.decode().splitlines()
    assert len(lines)==len(set(lines))
    return cover.read(lines)


def dimensions(entries):
    a,b,c,d,e=32,108,672,3808,17472
    B=a+b
    C=B+c
    D=C+d
    E=D+e
    cnt=Counter(row[0] for row in entries)
    pairs=comb(14,2)*(B**2+2*c*a)
    tens=comb(11,3)*a**3+cnt[1]*b*a*a+cnt[2]*b*b*a
    return {5:(0,14*E),6:(14*E,14*D),
            7:(14*D,comb(14,2)*(C*C+2*d*a)),8:(pairs,pairs),
            9:(comb(14,2)*B**2,2*comb(7,3)*B**3),
            10:(comb(14,3)*a**3,tens),11:(0,2*comb(7,4)*a**4),
            12:(cnt[12]*a**4,)*2}


def parse(lines,program,null,dims,HS):
    assert lines[-1]=='DONE '+DONE[program]
    stats={}
    best={}
    for line in lines[:-1]:
        if line.startswith('WORD '):
            prefix,raw=line.split(':')
            hit=re.fullmatch(r'WORD (38|40) F (\d+) s (\d+)',prefix)
            assert hit and program!='low'
            w,f,s=map(int,hit.groups())
            assert f in null and s in SIZES[program] and (f,s) not in stats
            assert w<best.get((f,s),41)
            I.witness(list(map(int,raw.split())),*HS,w)
            best[f,s]=w
            continue
        v=list(map(int,line.split()))
        if program=='low':v.append(0)
        f,k,s,i,p,m,n,b,u=v
        assert f in null and null[f]==k and s in SIZES[program]
        assert (i,p)==dims[f][s] and (f,s) not in stats
        assert m>=0 and n==m<<k and 0<=b<=n and (p or not m)
        assert u==best.get((f,s),0)
        if program!='low':
            assert (not b or u) and (u!=40 or b) and (u!=38 or n>b)
        stats[f,s]=(i,p,m,n,b,u)
    assert set(stats)=={(f,s) for f in null for s in SIZES[program]}
    return stats


def summary(name,tot):
    print(name,'size, inserts, probes, matches, affine assignments, occurrences at 40, rows with 38')
    for s in sorted({s for f,s in tot}):
        V=[v for (f,k),v in tot.items() if k==s]
        print(s,*[sum(x) for x in list(zip(*V))[:5]],sum(v[-1]==38 for v in V))
    print(name,'total assignments',sum(row[3] for row in tot.values()))


def prepare():
    null,mat=I.prepare()
    cover.checkdegrees()
    with TemporaryDirectory() as d:
        exe=str(Path(d).resolve()/'high')
        compile_cpp('high',exe)
        L=plan(exe)
    cover.certify(L)
    dims={f:dimensions(L[f]) for f in cover.orbits(4)}
    return null,mat,dims,L


def reject(fn,*args):
    try:fn(*args)
    except (AssertionError,ValueError):return
    raise RuntimeError('bad control accepted')


def controls(mat,L):
    for n,q in [('X0',I.WX),('Z1',I.WZ)]:
        for bad in [q[:-1],q[:-1]+[q[0]],q[1:]+[0],q[:-1]+[864]]:
            reject(I.witness,bad,*mat[n])
        reject(I.witness,q,*mat[('Z1' if n=='X0' else 'X0')])
        H,S=mat[n]
        c=int(n[1])
        g=I.graph()[1-c]
        for j in range(5):
            records,_=I.groups(g,H,S,c)
            e=list(records[0][0])
            e[j]^=1
            records[0][0]=tuple(e)
            reject(I.validate,records,H,S,c)
    print('Rejected 10 invalid supports and 10 damaged incidence tables.')
    for missing in (12,1,2):
        reject(cover.certify,{f:[z for z in v if z[0]!=missing] for f,v in L.items()})
    print('Rejected missing size 12 and missing high-set schedules.')
    for p in ([0,1,3,4,2,5],[0,1,5,3,4,2]):
        assert list(map(I.rows,I.graph(p)))!=list(map(I.rows,I.graph()))
    print('Matrices distinguish both adjacent cases.')


def lines(prog,n):
    return (Path('logs')/(prog+n+'.txt')).read_text().splitlines()


if __name__=='__main__':
    null,mat,dims,L=prepare()
    controls(mat,L)
    for n in null:
        tot={}
        for prog in DONE:
            ls=lines(prog,n)
            args=(prog,null[n],dims,mat[n])
            tot.update(parse(ls,*args))
            for bad in (ls[:-1],ls[:-2]+ls[-1:],ls[:1]+ls,['HIT']+ls,
                        [' '.join(ls[0].split()[:-1])]+ls[1:]):
                reject(parse,bad,*args)
        summary(n,tot)
    print('Rejected 40 damaged transcripts. Replay needed for the lower bounds.')
