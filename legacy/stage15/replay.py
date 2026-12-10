"""Replay raw finite identities and rational witnesses on a clean extraction."""
from pathlib import Path
from fractions import Fraction as F
import argparse,json,sys,os,time,subprocess,tempfile
ROOT=Path(__file__).resolve().parents[1]
HERE=Path(__file__).resolve().parent
def require(v,msg):
    if not v:raise ArithmeticError(msg)
def run():
    relative='stage15/'
    jobs=[
        ('novelty_fourth/cluster.py',[],'novelty_fourth/coeff.json'),
        ('novelty_fourth/direct.py',[],None),('novelty_fourth/verify_geometry.py',[],None),
        ('novelty_fourth/verify_periodic.py',[],None),
        ('novelty_fourth/symbol.py',[],'novelty_fourth/symbol.json'),
        ('novelty_band/verify_dispersion.py',[],'novelty_band/dispersion.json'),
        ('novelty_bounds/extension48_independent.py',[],'novelty_bounds/extension48_independent.json'),
        (relative+'core/bulk.py',[],relative+'core/rows.json'),
        (relative+'core/finite_example.py',[],relative+'core/finite_example.json'),
        (relative+'sixth/independent_geometry.py',[],relative+'sixth/independent_geometry.json'),
        (relative+'sixth/return_gain.py',[],relative+'sixth/return_gain.json'),
        (relative+'tail/symmetric_exchange.py',['--first','64'],relative+'tail/symmetric64.json'),
        (relative+'tail/symmetric_exchange.py',['--first','64','--anchor-denominator','1800'],relative+'tail/r1800.json'),
        (relative+'tail/audit_return.py',['symmetric64.json'],relative+'tail/audit64.json'),
        (relative+'tail/audit_return.py',['r1800.json'],relative+'tail/audit1800.json'),
        (relative+'audit/extended.py',[],relative+'audit/extended.json'),
        (relative+'audit/independent.py',[],relative+'audit/independent.json'),
        (relative+'sixth/sixth_channels.py',[],relative+'sixth/channels_verified.json'),
        (relative+'sixth/sixth_canonical.py',[],relative+'sixth/sixth_channels.json'),
        (relative+'sixth/audit_channels.py',[],None)]
    data=json.loads((HERE/'core/rows.json').read_text())
    for n,x in enumerate(data['rows']):
        r=F(x['r'])
        require(F(x['original_floor'])==F(x['lower_GNS'])-r**6/4,'original Ky Fan overhead')
        require(F(x['upper'])-F(x['original_floor'])==F(x['width']),'interval')
        require(F(3)-F(71,420)*r*r-1013570*r**4>F(2999,1000),'coarse lower strip')
        if r in (F(1,1800),F(1,2500)):
            f='symmetric64.json' if r==F(1,2500) else 'r1800.json'
            y=json.loads((HERE/'tail'/f).read_text())
            require(x['C6']==y['C6'] and x['upper']==y['upper'] and x['original_floor']==y['lower_KyFan'],'independent endpoints')
    p=argparse.ArgumentParser();p.add_argument('--normal',action='store_true');a=p.parse_args()
    mode='normal' if a.normal else 'optimized'
    entries=[];logdir=HERE/'logs';logdir.mkdir(exist_ok=True)
    with (logdir/(mode+'.txt')).open('w') as f:
        for name,args,record in jobs:
            path=ROOT/name
            cmd=[sys.executable,*([] if a.normal else ['-O']),'-B','-S',path.name,*args]
            with tempfile.TemporaryFile() as out,tempfile.TemporaryFile() as err:
                start=time.monotonic();proc=subprocess.Popen(cmd,cwd=path.parent,stdout=out,stderr=err)
                _,s,ru=os.wait4(proc.pid,0);proc.returncode=os.waitstatus_to_exitcode(s)
                out.seek(0);err.seek(0);body=out.read().decode();msg=err.read().decode()
            require(proc.returncode==0,name+' '+msg[-350:])
            if record:
                got=json.loads(body);want=json.loads((ROOT/record).read_text())
                if isinstance(got,dict):got.pop('seconds',None);want.pop('seconds',None)
                require(got==want,'mismatch in '+name)
            entries.append(dict(script=name,arguments=args,exit=0,seconds=round(time.monotonic()-start,3),max_rss_KiB=ru.ru_maxrss))
            f.write(name+'\n'+body+'\n'+msg+'\n')
            print('PASS',name,flush=True)
    (logdir/(mode+'.json')).write_text(json.dumps(entries,indent=2)+'\n')
if __name__=='__main__':run()
