"""Recompute satellite stereo comparisons and assemble the offline analysis figures."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def check_files():
    items = (ROOT / 'SHA256SUMS').read_text(encoding='utf8').splitlines()
    for line in items:
        digest, rel = line.split('  ', 1)
        if hashlib.sha256((ROOT / rel).read_bytes()).hexdigest() != digest:
            raise ValueError(f'File integrity check failed for {rel}')
    print(f'Verified {len(items)} source files and intermediate tables.', flush=True)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def viewer(out):
    info = {}
    for key, path in {
        'runs': 'experiments/runs', 'pairs': 'experiments/pairs',
        'extent': 'experiments/extent', 'models': 'geometry/data/models',
        'tolerance': 'heights/data/tolerances', 'area': 'heights/data/area_changes',
        'dz': 'heights/data/paired_changes', 'changes':'experiments/fusion_changes',
        'mr':'experiments/marseille'
    }.items():
        info[key] = read(ROOT / (path+'.csv'))
    for key,path in {
        'limits': 'experiments/thresholds', 'pooled': 'experiments/marseille_pooled',
        'support': 'geometry/support', 'budget': 'geometry/budget_summary',
        'injected': 'geometry/perturbations', 'dev': 'geometry/diagnostics',
        'uncertainty': 'heights/table08_uncertainty', 'errors':'heights/table06_errors'
    }.items():
        info[key] = read(out / (path+'.csv'))
    info['maps'] = {}
    with gzip.open(ROOT / 'geometry/data/blocks.csv.gz','rt',encoding='utf8') as src:
        rows = csv.reader(src)
        info['block_header'] = next(rows)
        for pair, *nums in rows:
            info['maps'].setdefault(pair, []).append(list(map(int,nums)))
    template = (ROOT/'viewer/template.html').read_text(encoding='utf8')
    pack = json.dumps(info, ensure_ascii=False, separators=(',',':'), allow_nan=False).replace('<', r'\u003c')
    assert template.count('/*DATA*/null') == 1
    (out / 'index.html').write_text(template.replace('/*DATA*/null',pack),encoding='utf8',newline='\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path('results'))
    ap.add_argument('--verify',action='store_true',help='Check the release files before computing.')
    args=ap.parse_args()
    out=args.out.resolve()
    if args.verify:
        check_files()
    if out == ROOT or any((ROOT / part) in [out, *out.parents] for part in
                           ('experiments','geometry','heights','tables','viewer','docs')):
        ap.error('Choose a separate output directory.')
    out.mkdir(parents=True,exist_ok=True)
    for script, opts in [
        ('experiments/analyze.py',['--out',out/'experiments']),
        ('geometry/replay.py',['--out',out/'geometry']),
        ('heights/reproduce.py',['--out',out/'heights']),
        ('paper_tables.py',['--results',out]),
        ('plots.py',['--out',out/'plots'])]:
        subprocess.run([sys.executable,'-B',str(ROOT/script),*map(str,opts)],cwd=ROOT,check=True)
    viewer(out)
    print('Open',out/'index.html')


if __name__ == '__main__':
    main()
