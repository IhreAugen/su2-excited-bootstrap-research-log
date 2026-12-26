"""Serial, fresh reconstruction. Existing results are read only for comparison.

Use --line for the straight winding calculation, --geometry-only for just
the fourteen-face geometry. Earlier supports are the released inputs for
--line. To regenerate them first see the separate series.py instructions.
"""
import argparse
import csv
import gzip
import os
from pathlib import Path
import shlex
import subprocess
import sys
from fractions import Fraction as Q

HERE=Path(__file__).resolve().parent
STRING=HERE.parent/'string'
NAMES=('odd14','bridge12','odd12','odd10','odd6','pairs')


def run(*items,source=None,target=None):
    with (open(source,'rb') if source else open(os.devnull,'rb')) as src:
        if target:
            with open(target,'xb') as dst:
                subprocess.run(items,stdin=src,stdout=dst,check=True)
        else:
            subprocess.run(items,stdin=src,check=True)


def py(file,*a,**kw):
    run(sys.executable,'-BOS',file,*a,**kw)


def same(x,y):
    reader=gzip.open if x.suffix=='.gz' else open
    with reader(x,'rb') as f,reader(y,'rb') as g:
        while True:
            data=f.read(1<<18)
            if data!=g.read(1<<18):
                raise ValueError(('mismatch',x,y))
            if not data:
                break
    print('match',x.name,flush=True)


def build(dest,sanitize):
    options=shlex.split(os.environ.get('CPPFLAGS',''))
    libs=shlex.split(os.environ.get('LDFLAGS',''))
    if Path('/opt/homebrew/include/gmpxx.h').is_file():
        options+=['-isystem','/opt/homebrew/include']
        libs+=['-L/opt/homebrew/lib']
    flags=['-O3'] if not sanitize else ['-O1','-g','-fno-omit-frame-pointer',
                                        '-fsanitize=address,undefined','-fno-sanitize-recover=all']
    for name in ('route','moments'):
        run(*shlex.split(os.environ.get('CXX','c++')),'-std=c++17','-Wall','-Wextra',
            *flags,*options,HERE/(name+'.cpp'),*libs,'-lgmpxx','-lgmp','-o',dest/name)
        (dest/(name+'-data')).mkdir()


def calculate(path,tag,dest,sanitize=False):
    data=dest/(tag+'.feed')
    py(HERE/'feed.py',path,target=data)
    if sanitize:
        take=next(line.split()[1] for line in (HERE/'sanitizer.txt').read_text().splitlines()
                  if line.startswith(tag+'.in '))
        lines=data.read_text().splitlines(True)
        data=dest/(tag+'.sample')
        with data.open('x') as f:
            for index in map(int,take.split(',')):
                f.write(lines[index])
    outputs=[]
    for name in ('route','moments'):
        p=dest/(name+'-data')/(tag+'.out')
        run(dest/name,source=data,target=p)
        outputs.append(p)
    same(*outputs)
    ids=lambda f:[line.split()[0] for line in f.read_text().splitlines()]
    if ids(data)!=ids(outputs[0]):
        raise ValueError(('indices',tag))
    return outputs[0]


def verify_twelve(p):
    with (HERE/'words.csv').open() as f:
        ref=[Q(row['coefficient']) for row in csv.DictReader(f)]
    if [Q(t.split()[1]) for t in p.read_text().splitlines()]!=ref:
        raise ValueError('lower-order mismatch')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest',type=Path)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--line',action='store_true')
    group.add_argument('--geometry-only',action='store_true')
    group.add_argument('--sanitize',action='store_true')
    args=parser.parse_args()
    work=args.dest.resolve()
    work.mkdir(exist_ok=True,parents=True)
    if any(work.iterdir()):
        parser.error('use an empty work directory')
    source,geo=work/'geometry',work/'audit'
    if not args.line:
        if args.sanitize:
            source.mkdir()
            with (HERE/'fourteen'/'words.csv').open() as f:
                lines=f.readlines()
            for name in NAMES:
                with (source/(name+'.in')).open('x') as f:
                    f.writelines([lines[0]]+[s for s in lines[1:] if s.startswith(name+',')])
        else:
            py(HERE/'fourteen.py',source)
            py(HERE/'geometry14.py',source,geo)
            if args.geometry_only:
                return
    build(work,args.sanitize)
    out=work/'tables'
    if not args.line:
        for name in NAMES:
            calculate(source/(name+'.in'),name,work,args.sanitize)
        if not args.sanitize:
            py(HERE/'collect14.py',out,'--gather',source,work/'route-data',geo)
            for file in ('words.csv','shapes.csv.gz','axis.csv','energy.csv'):
                same(out/file,HERE/'fourteen'/file)
    if args.line or args.sanitize:
        low=calculate(HERE/'words.csv','twelve',work,args.sanitize)
        if args.sanitize:
            calculate(STRING/'rows.csv','line',work,True)
            return
        rows=work/'rows.csv'
        py(STRING/'rows.py',rows)
        py(STRING/'check_rows.py',rows)
        pinned=calculate(rows,'line',work)
        py(STRING/'collect.py',pinned,low,out,'--rows',rows,'--bulk',HERE/'words.csv')
        verify_twelve(low)
        same(rows,STRING/'rows.csv')
        for file in ('coefficients.csv','energy.csv'):
            same(out/file,STRING/file)


if __name__=='__main__':
    main()
