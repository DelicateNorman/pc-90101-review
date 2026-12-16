"""Build and run case 7 from source. The full run is the exclusion proof."""
from pathlib import Path
import argparse
import os
import subprocess as sp
from tempfile import TemporaryDirectory
from hashlib import sha256

import audit
import instance as I


def run(exe,n,f=0,cut=40):
    data=Path('lift'+n+'.dat').read_bytes()
    assert sha256(data).hexdigest()==I.DIGEST[n]
    r=sp.run([exe,str(f),str(cut)],input=data,stdout=sp.PIPE)
    if r.returncode:
        print(r.stdout.decode()[-1024:])
        r.check_returncode()
    return r.stdout.decode().splitlines()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sector',choices=['X','Z'])
    ap.add_argument('--program',choices=list(audit.DONE))
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--control',action='store_true')
    mode.add_argument('--alternate',action='store_true')
    args=ap.parse_args()
    if args.control and (args.sector or args.program):
        ap.error('controls choose their own sectors and programs')
    os.environ.setdefault('OMP_NUM_THREADS','1')
    null,mat,dims,_=audit.prepare()
    with TemporaryDirectory() as d:
        exe=str(Path(d).resolve()/'search')
        if args.control:
            for prog,n,f,s,w,q in [('seven','Z1',53,7,38,I.WZ),
                                     ('middle','X0',57,8,38,I.WX),
                                     ('high','Z1',2436,10,40,None)]:
                audit.compile_cpp(prog,exe,True)
                ls=run(exe,n,f)
                subset=audit.parse(ls,prog,{f:null[n][f]},dims,mat[n])
                assert subset[f,s][-1]==w
                assert any(l.startswith(f'WORD {w} F {f} s {s}:') and
                           (q is None or sorted(map(int,l.split(':')[1].split()))==q)
                           for l in ls)
                print(prog,n,*ls,sep='\n',flush=True)
            print('All three positive controls passed.')
            return
        if args.alternate:
            sp.run(['python3','-B','alternate.py'],check=True)
        for prog in ([args.program] if args.program else audit.DONE):
            name=('alt_' if args.alternate else '')+prog
            audit.compile_cpp(name,exe)
            if prog=='high':audit.plan(exe)
            for n in null:
                if args.sector and args.sector!=n[0]:continue
                print('Running',name,n,flush=True)
                par=prog,null[n],dims,mat[n]
                expect=audit.parse(audit.lines(prog,n),*par)
                got=audit.parse(run(exe,n,0,39 if prog=='low' else 40),*par)
                assert got==expect
                print(name,n,len(got),'records matched')
                audit.summary(n,got)
    if not args.sector and not args.program:
        print('Both sectors exclude all weights below 38.')


if __name__=='__main__':
    main()
