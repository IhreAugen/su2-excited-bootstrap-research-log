"""Re-run finite, independent checks and write a transcript and per-process resource data."""
from pathlib import Path
import argparse, hashlib, io, json, os, subprocess, sys, tempfile, time
from fractions import Fraction as F
from zipfile import ZipFile

BASE=Path(__file__).resolve().parents[1]
HERE=BASE/'infinite_su2'
def checks():
    rows=[
      ('certificate',HERE,'certificate.py',['--check',str(HERE/'data/gap_intervals.json')]),
      ('independent',HERE,'check_independent.py',[]),
      ('ledgers',HERE,'finite_examples.py',[]),
      ('fine interval',HERE,'certify.py',['--r','1/5000','--epsilon','1/100000000','--plan-L','6']),
      ('wide interval',HERE,'certify.py',['--r','1/64','--epsilon','1/8','--plan-L','6']),
      ('wide isolation',BASE/'flow_supplement','verify_wide.py',[]),
      ('spectral flow',BASE/'flow_supplement','flow_constants.py',['--r','1/64']),
      ('bare character',BASE/'wavepacket_supplement','verify_local.py',[]),
      ('complex contours',BASE/'wavepacket_supplement','verify_contour.py',[]),
      ('bare refinement',BASE/'wavepacket_supplement','verify_rational_refinement.py',[]),
      ('broad seed',BASE/'wavepacket_supplement','verify_broad.py',[]),
      ('generic compiler',BASE/'linked_supplement','test_compiler.py',[]),
      ('two-face clusters',BASE/'linked_supplement','test_clusters.py',[]),
      ('Schur lower',BASE/'linked_supplement','finite_witness.py',['lower','--r','1/5000','--n','2','--lower-u','29999/10000']),
      ('Schur upper',BASE/'linked_supplement','finite_witness.py',['upper','--r','1/5000','--n','2','--lo','29999/10000','--hi','30001/10000','--height','1/10000','--kr','1/1000000']),
      ('any-precision oracle',BASE/'linked_supplement','gap_oracle.py',['--r','1/5000','--epsilon','1/2500','--max-stage','1']),
      ('full matrix benchmark',BASE/'full_backend','benchmark.py',['--torus2']),
      ('full matrix independent reconstruction',BASE/'full_backend','independent.py',[])]
    return rows
def measured(command,cwd):
    # wait4 returns the specific child's peak RSS, including descendants on Linux.
    import resource
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        child=subprocess.Popen(command,cwd=cwd,stdout=out,stderr=err)
        _,status,usage=os.wait4(child.pid,0)
        child.returncode=os.waitstatus_to_exitcode(status)
        out.seek(0);err.seek(0)
        result=subprocess.CompletedProcess(command,child.returncode,out.read().decode(),err.read().decode())
        return result,usage.ru_maxrss
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--normal',action='store_true')
    ap.add_argument('--include-negative',action='store_true',help='also replay limited high-precision search, expected incomplete')
    args=ap.parse_args()
    mode='normal' if args.normal else 'optimized'
    outdir=HERE/'logs';outdir.mkdir(exist_ok=True)
    rows=checks()
    oldname='SU2_三空间维全格BTSP_四阶余项与全体积证书_20261114.zip'
    archive=BASE/oldname
    if not archive.exists():archive=BASE/'output'/oldname
    if hashlib.sha256(archive.read_bytes()).hexdigest()!='262a8267c12599856cb48ab1fc2049e971e97bda061bccb269f05ab6607f233c':
        raise ValueError('inherited archive digest mismatch')
    temp=tempfile.TemporaryDirectory()
    root=Path(temp.name)
    with ZipFile(archive) as z:z.extractall(root)
    verifier=next(root.rglob('verify.py'))
    rows.insert(0,('inherited cubic ledger',verifier.parent.parent,str(verifier),[]))
    if args.include_negative:
        rows.append(('capped high precision',BASE/'linked_supplement','gap_oracle.py',['--r','1/5000','--epsilon','1/1000000000000','--max-stage','1']))
    summary=[]
    with (outdir/(mode+'.log')).open('w') as log:
        for name,cwd,prog,opts in rows:
            command=[sys.executable]+([] if args.normal else ['-O'])+['-B','-S',prog]+opts
            start=time.monotonic()
            p,rss=measured(command,cwd)
            expected=2 if name=='capped high precision' else 0
            if p.returncode!=expected:raise RuntimeError(name+': '+p.stderr+p.stdout)
            if name=='capped high precision' and json.loads(p.stdout).get('status')!='incomplete':
                raise RuntimeError('capped search gave unexpected status')
            expected_files={'fine interval':HERE/'data/precision_1e-8.json','wide interval':HERE/'data/precision_1_8.json',
                'ledgers':HERE/'data/finite_examples.json','wide isolation':BASE/'flow_supplement/wide_log.json',
                'spectral flow':BASE/'flow_supplement/sample_wide_dyadic.json',
                'any-precision oracle':BASE/'linked_supplement/oracle_stop.json'}
            if name in expected_files and json.loads(p.stdout)!=json.loads(expected_files[name].read_text()):
                raise ValueError(name+' differs from included reference')
            if name=='full matrix independent reconstruction':
                left=json.loads(p.stdout);right=json.loads((BASE/'full_backend/periodic.json').read_text())
                for k in ('wall_sec','peak_rss_kib'):left.pop(k);right.pop(k)
                if left!=right:raise ValueError('complete pencil ledger differs')
            log.write('\n'+name+'\n'+p.stdout+p.stderr)
            summary.append(dict(name=name,exit=p.returncode,wall_s=round(time.monotonic()-start,4),peak_rss_KiB=rss))
            print(name, p.returncode,flush=True)
    (outdir/(mode+'.json')).write_text(json.dumps(summary,indent=2)+'\n')
    temp.cleanup()
if __name__=='__main__':main()
