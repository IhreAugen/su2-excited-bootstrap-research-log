"""Pack unmodified CSV/log pairs; do not include partial files or overwrite runs."""
import argparse
from gzip import GzipFile, decompress
from hashlib import sha256
from pathlib import Path


def pack(src, dst, names):
    if len(set(names)) != len(names) or any(not n.isalnum() for n in names):
        raise ValueError(names)
    files=[name+ext for name in names for ext in ('.csv','.log')]
    if any(not (src/f).is_file() for f in files):
        raise FileNotFoundError([f for f in files if not (src/f).is_file()])
    dst.mkdir(parents=True,exist_ok=False)
    with (dst/'raw.sha256').open('x') as listing:
        for f in files:
            data=(src/f).read_bytes()
            if not data.endswith(b'\n'):
                raise ValueError(f+' incomplete')
            out=dst/(f+'.gz')
            with out.open('xb') as binary:
                with GzipFile(fileobj=binary,filename='',mode='wb',mtime=0,compresslevel=6) as z:
                    z.write(data)
            if decompress(out.read_bytes())!=data:
                raise ArithmeticError(f)
            print(sha256(data).hexdigest(),f,sep='  ',file=listing)


def verify(folder, names):
    expected={n+ext for n in names for ext in ('.csv','.log')}
    for row in (folder/'raw.sha256').read_text().splitlines():
        digest,f=row.split('  ')
        expected.remove(f)
        if sha256(decompress((folder/(f+'.gz')).read_bytes())).hexdigest()!=digest:
            raise ArithmeticError(f)
    if expected:
        raise ValueError(expected)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('dest',type=Path)
    ap.add_argument('names',nargs='+')
    args=ap.parse_args()
    pack(args.source,args.dest,args.names)
    verify(args.dest,args.names)
    print('raw pairs verified',len(args.names))
