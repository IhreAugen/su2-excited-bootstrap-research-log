"""Replay the arithmetical certificates and compare to the shipped rational records."""
from pathlib import Path
from tempfile import TemporaryFile
from zipfile import ZipFile
import argparse, json, hashlib, os, subprocess, sys, time
from fractions import Fraction as F

ROOT=Path(__file__).resolve().parents[1]
DIR=ROOT/'next_su2'
def need(test,why):
    if not test:raise RuntimeError(why)
def run(py,flags,path,params,expected=0):
    with TemporaryFile() as stdout, TemporaryFile() as stderr:
        cmd=[py,*flags,'-B','-S',path.name,*params]
        p=subprocess.Popen(cmd,cwd=path.parent,stdout=stdout,stderr=stderr)
        _,s,data=os.wait4(p.pid,0);p.returncode=os.waitstatus_to_exitcode(s)
        stdout.seek(0);stderr.seek(0)
        a=stdout.read().decode();b=stderr.read().decode()
        need(p.returncode==expected,path.name+' '+b[-600:])
        return a,b,data.ru_maxrss
def main():
    pa=argparse.ArgumentParser();pa.add_argument('--normal',action='store_true');args=pa.parse_args()
    flag=[] if args.normal else ['-O'];mode='normal' if args.normal else 'optimized'
    bn=ROOT/'novelty_bounds';fo=ROOT/'novelty_fourth';ba=ROOT/'novelty_band'
    jobs=[(bn/'geometry.py',[],None),
          (bn/'bound_compare.py',['--denoms',*map(str,(5000,2380,1000,800,500,219,218,200,100,64))],bn/'new_rows.json'),
          (bn/'independent.py',[],None),(bn/'odd_transplant.py',[],bn/'odd_rows.json'),
          (fo/'cube.py',[],None),(fo/'cluster.py',[],fo/'coeff.json'),
          (fo/'symbol.py',[],fo/'symbol.json'),(fo/'check.py',[],fo/'check.json'),
          (fo/'direct.py',[],None),(fo/'verify_geometry.py',[],None),
          (fo/'verify_periodic.py',[],None),(fo/'curvature.py',[],fo/'curvature.json'),
          (fo/'sixth.py',[],fo/'sixth.json'),
          (bn/'kato_audit.py',[],bn/'kato_audit.json'),
          (ba/'verify_dispersion.py',[],ba/'dispersion.json'),
          (DIR/'gap6.py',[],DIR/'data/sixth.json'),
          (DIR/'independent_root.py',[],DIR/'data/all_periods.json'),
          (bn/'sixth_transplant.py',[],bn/'sixth_odd.json'),
          (bn/'extension48.py',[],bn/'extension48.json'),(bn/'budget48.py',[],bn/'budget48.json'),
          (bn/'wide48.py',[],bn/'wide48_example.json'),
          (bn/'extension48_independent.py',[],bn/'extension48_independent.json'),
          (DIR/'certify.py',['--r','1/5000','--epsilon','1e-12','--plan-L','first'],DIR/'data/cli_narrow.json'),
          (DIR/'certify.py',['--r','1/48','--epsilon','1/250','--plan-L','first'],DIR/'data/cli_wide.json'),
          (DIR/'certify.py',['--r','13/'+str(10**66),'--plan-L','first'],DIR/'data/cli_tiny.json'),
          (DIR/'certify.py',['--r','1/5000','--epsilon','1e-39','--max-stage','1'],DIR/'data/cli_capped.json'),
          (bn/'wide48.py',['--r','1/48','--epsilon','1e-12','--force-generic','--max-stage','1'],bn/'wide48_capped.json')]
    entries=[]
    with (DIR/'logs'/f'{mode}.txt').open('w') as lg:
        for path,params,reference in jobs:
            expected=2 if reference is not None and reference.stem.endswith('capped') else 0
            t=time.monotonic();out,err,mem=run(sys.executable,flag,path,params,expected)
            if reference:
                a=json.loads(out);b=json.loads(reference.read_text())
                if isinstance(a,dict):a.pop('seconds',None);b.pop('seconds',None)
                need(a==b,path.name+' reference mismatch')
            lg.write(path.name+'\n'+out+'\n'+err+'\n')
            entries.append({'script':str(path.relative_to(ROOT)),'arguments':params,'returncode':expected,'wall_seconds':round(time.monotonic()-t,3),'max_rss_KiB':mem})
            print(path.name,'PASS',flush=True)
    (DIR/'logs'/f'{mode}.json').write_text(json.dumps(entries,indent=2)+'\n')
if __name__=='__main__':main()
