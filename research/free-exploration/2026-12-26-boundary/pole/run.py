"""Geometry-only input and restartable independent subjobs. No values are read as targets."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
from queue import Queue,Empty
import subprocess
import sys
import time

BASE=Path(__file__).resolve().parents[1]/'bulk'


def inputs(order,minimum):
    for prefix in ('','fourteen'):
        if prefix and order<14:
            continue
        with (BASE/prefix/'words.csv').open() as f:
            for index,row in enumerate(csv.DictReader(f)):
                n=int(row['n'])
                if minimum<=n<=order:
                    tag=('14-'+row['family']) if prefix else 'through12'
                    label=int(row['group']) if prefix else index
                    words=' '.join(row['signed_words'].split()).replace('.',' ')
                    if len(words.split())!=4*n:
                        raise ValueError('word length')
                    yield tag,label,f'{label} 0 {n} {words}\n'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--order',type=int,default=12)
    parser.add_argument('--start',type=int,default=2)
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--normal',type=int,default=1)
    parser.add_argument('--chunk',type=int,default=12)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--pairs',action='store_true')
    mode.add_argument('--polar',action='store_true',help='one-sided paired principal parts with parity bounds')
    parser.add_argument('--wide',action='store_true')
    parser.add_argument('--origin',type=int)
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--checkpoint',type=Path,help='if this file appears, finish active chunks and exit before joining')
    args=parser.parse_args()
    if not (0<=args.normal<=args.jobs<=5 and args.jobs and args.chunk>0):
        parser.error('invalid scheduling settings')
    cmd=[str(args.exe.resolve())]
    if args.pairs:
        cmd.append('--pairs')
    if args.polar:
        if args.wide or args.origin is not None:
            parser.error('--polar only produces principal parts at energy three')
        cmd.append('--polar')
    if args.wide:
        cmd.append('--wide')
    if args.origin is not None:
        cmd+=['--origin',str(args.origin)]
    groups={}
    for tag,i,ln in inputs(args.order,args.start):
        groups.setdefault(tag,[]).append(ln)
    if not groups:
        parser.error('empty range')
    dest=args.output
    dest.mkdir(exist_ok=args.resume,parents=True)
    work=dest/'jobs'
    work.mkdir(exist_ok=args.resume)
    queue=Queue()
    outputs={}
    start=time.monotonic()
    for name,lines in groups.items():
        files=outputs.setdefault(name,[])
        for j in range(0,len(lines),args.chunk):
            stem=work/f'{name}-{j:06d}'
            source=stem.with_suffix('.in')
            body=''.join(lines[j:j+args.chunk])
            if source.exists() and source.read_text()!=body:
                raise ValueError(('geometry changed',source))
            source.write_text(body)
            out=stem.with_suffix('.out')
            files.append(out)
            if not args.resume or not out.exists():
                queue.put((source,out))
            elif ([k.split()[0] for k in body.splitlines()]!=
                  [k.split()[0] for k in out.read_text().splitlines()]):
                raise ValueError(('incomplete checkpoint',out))

    def worker(i):
        prefix=['/usr/sbin/taskpolicy','-b'] if i>=args.normal and sys.platform=='darwin' else []
        while True:
            if args.checkpoint and args.checkpoint.exists():
                return
            try:
                src,out=queue.get_nowait()
            except Empty:
                return
            tmp=out.with_suffix('.part')
            with src.open('rb') as f,tmp.open('wb') as result:
                subprocess.run(prefix+cmd,stdin=f,stdout=result,check=True)
            ids=lambda p:[line.split()[0] for line in p.read_text().splitlines()]
            if ids(src)!=ids(tmp):
                raise ValueError((src,tmp))
            tmp.replace(out)
            print(i,src.stem,'seconds',round(time.monotonic()-start,2),flush=True)

    print('chunks',queue.qsize(),flush=True)
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(worker,range(args.jobs)))
    if not queue.empty():
        print('checkpoint, remaining chunks',queue.qsize(),flush=True)
        sys.exit(75)
    for name,files in outputs.items():
        with (dest/(name+'.out')).open('wb') as f:
            for p in files:
                f.write(p.read_bytes())
        print(name,len(groups[name]))


if __name__=='__main__':
    main()
