"""Project-level copy. Existing files are never replaced."""
from pathlib import Path
import shutil,argparse
p=argparse.ArgumentParser()
p.add_argument('project',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
target=a.project.resolve()
if not target.is_dir():raise SystemExit('Supply an existing project directory')
base=Path(__file__).resolve().parent/'.opencode'
paths=[base/'skills/simulate-cell',*sorted((base/'agents').glob('cf-*.md')),base/'commands/cell-sim.md']
for f in paths:
    d=target/'.opencode'/f.relative_to(base)
    if d.exists() or d.is_symlink() or not d.resolve().is_relative_to(target):raise SystemExit('Target exists or is external: '+str(d))
    print(d)
if a.apply:
    for f in paths:
        d=target/'.opencode'/f.relative_to(base);d.parent.mkdir(parents=True,exist_ok=True)
        if f.is_dir():shutil.copytree(f,d,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
        else:shutil.copy2(f,d)
else:print('Preview only. Supply --apply to copy the files.')
