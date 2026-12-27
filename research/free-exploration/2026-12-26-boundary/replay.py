"""Read-only replay of finite calculations. Never recompute or replace a sample chain here."""
import argparse
import difflib
import gzip
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
# module: script[:saved output basename]. Where text includes an optional
# numerical section, the rational run is checked against its prefix.
CHECKS = {
    '.': 'corner cuts distinct finite sheet short window_checks wire_pair',
    'momentum': 'check pinning',
    'flow': 'check:bounds audit',
    'compression': 'cutoff',
    'stars': 'triangle_check:triangle audit gaussian design',
    'pressure': 'verify audit channel quadratic quadratic_audit',
    'book': 'energy audit',
    'charged': 'bounds audit',
    'neutral': ('audit bounds causal cone cone_audit current loop_audit loops resolvent '
                'sparse torus_check transfer transfer_audit ward alias'),
    'erase': 'palette',
    'probe': 'algebra geometry kinetic moments',
    'flux': 'crossing cut trace_check',
    'innovations': ('radial coercive direct force plane tilt plane_check '
                    'moment_check response haar_check thin_input'),
    'susceptibility': 'surfaces validate time_order harmonic_check',
    'histogram': 'geometry frames markers radial',
    'pairings': 'link pauli bounds core surface surface_audit raw four',
    'strip': 'tails replica endpoints',
    'bath': 'thresholds audit pressure rotor_check',
    'skeleton': 'bounds corners',
    'bulk': 'supports harmonics orbits front geometry_check audit14',
    'corridors': 'budget audit trees',
    'zeros': 'bounds off_axis',
    'shells': 'surgery shapes audit mixed certificate',
    'cycles': 'geometry tensor budget layers closed growth growth_audit trees',
    'strands': 'bounds forest slots',
    'seams': 'octa octa_audit prices triangle',
    'islands': 'audit balanced boundary kernel one ports shield',
    'exterior': 'legs layout channel_check:channel sides odd audit connector belt belt_audit:belt-audit forest ribbon',
    'curtain': ('budget check charge invariant walks price partners two_charges '
                'all_sides many incidence'),
    'holonomy': 'budget winding jets rails selector',
    'diagonal': 'axis geometry constants',
    'gauge': 'budget verify mixed',
    'stack': 'budget geometry algebra crosscheck',
    'string': 'check_rows tunnel verify',
    'pole': 'band six audit certificate rooted:rooted_small power power_check refined confirm',
    'membrane': 'verify frame star star_check',
    'electric': 'tilted tilted_check bounds',
    'disorder': 'lower check entropy geometry square',
    'reveal': 'check chain masks screen entropy',
    'heat': 'stars costs bridge full comparison',
    'patch': 'fold budget',
    'signs': 'plane plane_check slab slab_check endpoint label label_check extrapolate scan scan_long amplify column lift graph_data product cycle dual_weights tree_tail suffix alignment tail green reverse persistence loops local_bridge overlap_check dissipation patch_ratio',
    'rotor': 'supports independent times volume transport transport_check moving_walk',
    'paths': '',
    'replica': 'harmonics analyze:analysis row_audit',
}
NUMERICAL = [
    ('replica', 'validate --read data/validation.tsv', 'validation'),
    ('signs', 'graph_check', 'graph_check'),
    ('heat', 'crosscheck', 'crosscheck'),
    ('rotor', 'angular', 'angular'),
    ('gauge', 'independent', 'independent'),
    ('curtain', 'quadrature', 'quadrature'),
    ('.', 'interface_checks', 'interface_checks'),
    ('.', 'finite --numerical', 'finite'),
    ('.', 'short --numerical', 'short'),
    ('.', 'window_checks --numerical', 'window_checks'),
    ('flow', 'audit --numerical', 'audit'),
    ('momentum', 'check --numerical', 'numerical'),
    ('stars', 'audit --numerical', 'audit'),
    ('stars', 'scan batches --replay', 'scan'),
    ('innovations', 'haar_check --numerical', 'haar_check'),
    ('innovations', 'explore', 'explore'),
    ('innovations', 'sample_analysis', 'slice_diagnostics'),
    ('innovations', 'event_analysis', 'event_diagnostics'),
    ('innovations', 'event_analysis --out extra', 'extra/event_diagnostics'),
    ('innovations', 'event_analysis --out thin', 'thin/event_diagnostics'),
    ('neutral', 'alias_stats', 'alias_stats'),
    ('neutral', 'contour_check', 'contour_check'),
    ('neutral', 'torus_analysis', 'torus_diagnostics'),
    ('probe', 'analyze', 'diagnostics'),
    ('probe', 'audit', 'audit'),
    ('flux', 'analyze', 'diagnostics'),
    ('flux', 'audit_samples', 'audit_samples'),
    ('paths', 'analyze', 'diagnostics'),
    ('paths', 'corner_analysis', 'corner_diagnostics'),
]


def compare(directory, words, record, numerical=False, prefix=False):
    cmd = words if isinstance(words, list) else words.split()
    path = HERE / directory
    ref = (path / (record+'.txt')).read_text().splitlines()
    proc = subprocess.run([sys.executable, '-BO' if numerical else '-BOS',
                           cmd[0]+'.py', *cmd[1:]], cwd=path,
                          stdout=subprocess.PIPE, text=True, check=True)
    out = proc.stdout.splitlines()
    target = ref[:len(out)] if prefix else ref
    if not out or target != out:
        discrepancy = list(difflib.unified_diff(target, out, n=1))
        raise ValueError('\n'.join(discrepancy[:16]) or 'empty output')
    print(directory, words, len(out), 'lines', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='regenerate susceptibility, open surfaces and position tables')
    parser.add_argument('--bulk', action='store_true', help='regenerate order 12 using all three Python calculations (slow)')
    parser.add_argument('--numerical', action='store_true', help='also run floating-point and archived-batch checks')
    parser.add_argument('--only', nargs='+', help='restrict to these module names, "." for top-level checks')
    args = parser.parse_args()
    selected = args.only or list(CHECKS)
    failed = []
    for name in selected:
        for test in CHECKS[name].split():
            script, _, saved = test.partition(':')
            prefix = (name, script) in {(d, c.split()[0]) for d, c, r in NUMERICAL
                                         if '--numerical' in c and r == (saved or script)}
            try:
                compare(name, script, saved or script, prefix=prefix)
            except Exception as e:
                print('FAIL', name, script, e, flush=True)
                failed.append((name, script))
    if args.full and 'susceptibility' in selected:
        with tempfile.TemporaryDirectory() as tmp:
            compare('susceptibility', 'series '+tmp, 'series')
            for filename in ['multisets.csv', 'coefficients.csv']:
                if (Path(tmp)/filename).read_bytes() != (HERE/'susceptibility'/filename).read_bytes():
                    raise ValueError(filename)
                print('byte-identical', filename, flush=True)
    if args.full and 'cycles' in selected:
        with tempfile.TemporaryDirectory() as tmp:
            result = Path(tmp) / 'contributions.csv'
            path = HERE / 'cycles'
            out = ''
            for extra in ([], ['--compare','../bulk/words.csv']):
                cmd = [sys.executable, '-BOS', 'renewal.py', str(result)] + extra
                out += subprocess.check_output(cmd, cwd=path, text=True)
            if out != (path/'renewal.txt').read_text() or result.read_bytes() != (path/'contributions.csv').read_bytes():
                raise ValueError('open doubled surfaces')
            print('recomputed and compared open surfaces', flush=True)
            more = Path(tmp) / 'shapes14.csv'
            with gzip.open(HERE/'bulk/fourteen/shapes.csv.gz', 'rb') as f, more.open('xb') as g:
                shutil.copyfileobj(f, g)
            result = Path(tmp) / 'contributions14.csv'
            cmd = [sys.executable, '-BOS', 'renewal.py', str(result), '--order', '7', '--shapes', str(more)]
            out = subprocess.check_output(cmd, cwd=path, text=True)
            out += subprocess.check_output(cmd+['--compare','../bulk/fourteen/words.csv'], cwd=path, text=True)
            if out != (path/'renewal14.txt').read_text() or result.read_bytes() != (path/'contributions14.csv').read_bytes():
                raise ValueError('order fourteen open surfaces')
            print('recomputed and compared order fourteen open surfaces', flush=True)
    if args.full and 'pole' in selected:
        with tempfile.TemporaryDirectory() as tmp:
            path=HERE/'pole'
            cmd=[sys.executable,'-BOS','space.py','pairs.dat.gz','principal.csv.gz',tmp,'--order','14',
                 '--fourteen','fourteen']
            subprocess.run(cmd, cwd=path, check=True)
            for filename in ('spatial.csv','spatial_norms.csv'):
                if (Path(tmp)/filename).read_bytes() != (path/filename).read_bytes():
                    raise ValueError(filename)
                print('byte-identical',filename,flush=True)
    if args.bulk and 'bulk' in selected:
        with tempfile.TemporaryDirectory() as tmp:
            compare('bulk', ['series', tmp], 'series')
            compare('bulk', ['halves', str(Path(tmp)/'words.csv')], 'halves')
            compare('bulk', 'marginal', 'marginal')
            for filename in ['energy.csv','axis.csv','shapes.csv','words.csv']:
                if (Path(tmp)/filename).read_bytes() != (HERE/'bulk'/filename).read_bytes():
                    raise ValueError(filename)
                print('byte-identical',filename,flush=True)
    if args.numerical:
        for name, cmd, ref in NUMERICAL:
            if name in selected:
                try:
                    compare(name, cmd, ref, numerical=True)
                except Exception as e:
                    print('FAIL', name, cmd, e, flush=True)
                    failed.append((name, cmd))
    if args.numerical and args.full and 'paths' in selected:
        subprocess.run([sys.executable,'-BO','regression.py','--heat'],cwd=HERE/'paths',check=True)
    if failed:
        raise SystemExit('failed comparisons: '+str(failed))
    print('selected finite replays passed; analytic arguments require separate review')


if __name__ == '__main__':
    main()
