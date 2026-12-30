"""Install in a project-local virtual environment. Never change global site-packages."""
import platform,os,sys,subprocess,hashlib,venv,json
from pathlib import Path
base=Path(__file__).resolve().parent
os.chdir(base)
mode=sys.argv[1:] or ['--offline']
if not (3,11)<=sys.version_info[:2]<=(3,12):raise SystemExit('Use CPython 3.11 or 3.12 x64.')
if sys.implementation.name!='cpython' or sys.maxsize<2**32:raise SystemExit('64-bit CPython is required.')
tag=('win' if os.name=='nt' else 'lin' if sys.platform.startswith('linux') else 'other')+str(sys.version_info.major)+str(sys.version_info.minor)
w=base/'wheels'/tag
if mode==['--offline']:
    if not w.is_dir():raise SystemExit('Missing offline wheel set for '+tag+'. Obtain the matching distribution or explicitly use --mirror on your internal index.')
    lock=json.loads((w/'sha256.json').read_text('utf-8'))
    if set(lock)!={p.name for p in w.glob('*.whl')}:raise SystemExit('Wheel inventory mismatch')
    for f,h in lock.items():
        if Path(f).name!=f or hashlib.sha256((w/f).read_bytes()).hexdigest()!=h:raise SystemExit('Damaged package: '+f)
    args=['--no-index','--find-links',str(w),'--only-binary=:all:']
elif mode==['--mirror']:
    if not os.environ.get('CELLFIELD_INDEX_URL','').startswith('https://'):raise SystemExit('IT must set CELLFIELD_INDEX_URL to the approved HTTPS mirror.')
    args=['--only-binary=:all:']
else:raise SystemExit('Use setup_cellfield.py [--offline|--mirror]')
target=base/'.venv'
py=target/('Scripts/python.exe' if os.name=='nt' else 'bin/python')
if not py.exists():venv.EnvBuilder(with_pip=True).create(target)
if subprocess.check_output([py,'-c','import sys; print(sys.version_info.minor)']).decode().strip()!=str(sys.version_info.minor):
    raise SystemExit('Python versions differ. Use a fresh project folder.')
env={k:v for k,v in os.environ.items() if not k.startswith('PIP_') or k=='PIP_CERT'}
env.update(PIP_CONFIG_FILE=os.devnull,PIP_DISABLE_PIP_VERSION_CHECK='1',PYTHONUTF8='1')
if mode==['--mirror']:env['PIP_INDEX_URL']=os.environ['CELLFIELD_INDEX_URL']
subprocess.run([py,'-m','pip','install',*args,'-r','requirements.txt'],check=True,env=env)
subprocess.run([py,'-m','pip','check'],check=True,env=env)
subprocess.run([py,'cf.py','doctor'],check=True,env=env)
print('Ready: python cf.py serve --open')
