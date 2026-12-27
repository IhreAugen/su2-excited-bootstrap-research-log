"""Read-only replay. Check raw digests, run controls, shell identities and block summaries."""
import csv
from gzip import decompress
from hashlib import sha256
from math import exp, isfinite, isnan, sqrt, fsum
from pathlib import Path
import sys

from sample import CASES, PILOTS

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'paths'))
from store_batches import verify

BASE = ('free6','6a','8a','10a','10b','12a','12b','16a','16b','deep6')
GROUPS = {'base': BASE, 'restart': ('6b',), 'controls': ('long6','fixed6',), 'mesh': ('fine6',), 'depth': ('deep10','free12',), 'second8': ('8b',), 'particles': ('more6',)}


def require(test, *label):
    if not test:
        raise ArithmeticError(label)


def raw(directory, name, suffix):
    return decompress((HERE/'data'/directory/(name+'.'+suffix+'.gz')).read_bytes())


def stats(values, blocks=16):
    m = len(values)//blocks
    require(m and m*blocks == len(values), 'unequal blocks')
    rows = [fsum(values[i:i+m])/m for i in range(0, len(values), m)]
    mean = fsum(rows)/blocks
    se = sqrt(fsum((r-mean)**2 for r in rows)/(blocks*(blocks-1)))
    return mean, se


def show(values, blocks=16):
    mean, se = stats(values, blocks)
    return f'{mean:.6f}({se:.6f})'


def regression():
    old = ('pilot','slow','fast0','fast1','long','green')
    verify(HERE/'data'/'previous',old)
    verify(HERE/'data'/'trial',tuple(PILOTS))
    for tag in old:
        name = tag if tag != 'green' else 'fast1'
        ref = raw('previous',tag,'csv')
        now = raw('trial',name,'csv')
        width = len(ref.splitlines()[0].split(b','))
        clipped = b''.join(b','.join(r.split(b',')[:width])+b'\n' for r in now.splitlines())
        require(ref == clipped, tag, 'legacy output')
        # /usr/bin/time counters are appended only on the old runs.
        require(raw('previous',tag,'log').startswith(raw('trial',name,'log')), tag, 'legacy log')
        print('legacy', tag, 'to', name, 'columns', width, 'exact, log prefix exact')
    for name, params in PILOTS.items():
        data, _ = load('trial', name, params)
        z = data[params[9]]
        print('pilot', name, 'rows', len(z), 'depth', params[9],
              'mean chi0', format(fsum(x['chi0'] for x in z)/len(z),'.6f'))


def load(directory, name, params):
    L,seed,r,T,dt,burn,rows,hot,stride,depth,layers,*options = params
    n = L*L
    times = [0]+[2**i for i in range(depth.bit_length())]
    data = {h: [] for h in times}
    lines = raw(directory,name,'log').decode().splitlines()
    hdr = lines[0].split()
    require(hdr[0::2] == ['links','faces','T','dt','r','seed','Haar']
            and list(map(float,hdr[1::2])) == [3*L**3,3*L**3,T,dt,r,seed,hot],name,'parameters')
    require(int(lines[1].split()[1]) == burn and int(lines[-1].split()[1]) == burn+rows*stride,
            name,'sweeps')
    outer = [s.split() for s in lines if s.startswith('outer ')]
    inner = [s.split() for s in lines if s.startswith('inner ')]
    for seq in ([outer, inner] if options else [outer]):
        require([int(v[1]) for v in seq] == list(range(1,rows+1)),name,'log coverage')
        require(all(all(isfinite(float(x)) for x in row[2:]) for row in seq),name,'nonfinite log')
    if options and not options[-1]:
        require(all(all(int(v) == 0 for v in row[2:6]) for row in inner),name,'fixed refresh')
    reader = csv.DictReader(raw(directory,name,'csv').decode().splitlines())
    levels = ['shell'+str(k) for k in range(1,L//2+1)]
    lags = [str(int(100*dt*k)) for k in (0,1,2,4,8) if dt*k<=2]
    middle = ('midSelf midNear midFar fiveNear fiveFar oddNear oddFar'.split() if options else [])
    cols = ['overlap']+[p+k for k in lags for p in ('chi','self')]+levels
    require(reader.fieldnames == ['row','h']+cols+middle,name,'schema')
    for index, record in enumerate(reader):
        row, pos = divmod(index,len(times))
        h = times[pos]
        require(int(record.pop('row')) == row+1 and int(record.pop('h')) == h,name,'order')
        item = {k:float(x) for k,x in record.items()}
        require(all(isfinite(item[c]) for c in cols),name,'nan')
        require(all((isfinite if h else isnan)(item[c]) for c in middle),name,'midpoint')
        require(abs(fsum(item[k] for k in levels)+item['self0']-item['chi0'])<1e-8,
                name,'shells',row,h)
        require(-1e-9 <= item['chi0'] <= n+1e-9 and 0 <= item['self0'] <= 1+1e-9
                and n*item['overlap']**2 <= item['chi0']+1e-8,name,'bounds')
        if not h:
            require(all(abs(item['chi'+k]-n)<1e-8 and abs(item['self'+k]-1)<1e-8
                        for k in lags),name,'common initial path')
        if options and not options[-1]:
            # Fixed shared knots invalidate ordinary moment/SE analysis.
            for k in ('oddNear','oddFar'):
                del item[k]
        item['outside1'] = item['chi0']-item['self0']-item['shell1']
        data[h].append(item)
    require(all(len(group)==rows for group in data.values()),name,'depth coverage')
    return data, [float(x[4]) for x in outer]

def analyze(name, directory):
    params = CASES[name]
    data, w = load(directory,name,params)
    L,_,r,_,_,_,rows,_,_,depth,_,particles,redraw = params
    def values(h,k):
        return [v[k] for v in data[h]]
    print(name, 'samples',rows,'records',len(data)*rows,'W',show(w),'depth',depth,
          'particles',particles,'redraw',redraw)
    for h in data:
        if h:
            print(name,h,*(show(values(h,k)) for k in
                    ('overlap','chi0','self0','shell1','outside1','chi50','chi100','chi200')))
    for k in ('overlap','chi0','chi100','outside1'):
        last = values(depth,k)
        diff = [a-b for a,b in zip(last,values(depth//2,k))]
        print(name,k,'last-minus-previous',show(diff),'last 8/32 blocks',
              show(last,8),show(last,32))
    for prefix in ('shell','mid','five','odd'):
        cols = [k for k in data[depth][0] if k.startswith(prefix)]
        if cols:
            print(name,prefix,*(k+'='+show(values(depth,k)) for k in cols))
        elif prefix == 'odd' and not redraw:
            print(name,'fixed knots, oddNear and oddFar excluded')
    if not r:
        for k in ('chi0','chi50','chi100','chi200'):
            lag = int(k[3:])/100
            expected = exp(-1.5*lag)/4
            mean,se = stats(values(depth,k))
            print(name, k, 'independent limit', f'{expected:.6f}', 'z', f'{(mean-expected)/se:.3f}')
    return rows*len(data)


def main():
    regression()
    count = 0
    print('run h overlap chi0 self0 shell1 outside1 chi50 chi100 chi200')
    for directory,names in GROUPS.items():
        verify(HERE/'data'/directory,names)
        for name in names:
            count += analyze(name,directory)
    print('raw production record count',count)
    for line in (HERE/'data'/'pause.sha256').read_text().splitlines():
        digest,size,file = line.split()
        case,suffix = file.split('.')
        directory = next((group for group,names in GROUPS.items() if case in names),None)
        if directory is None:
            print(file,'prefix saved, final batch pending')
            continue
        prefix = raw(directory,case,suffix)[:int(size)]
        require(len(prefix)==int(size) and sha256(prefix).hexdigest()==digest,file,'pause')
        print(file,size,'bytes match the saved prefix')


if __name__ == '__main__':
    main()
