"""Build for this interpreter on an IT staging machine with an approved mirror."""
import json,sys,os,hashlib,subprocess
from pathlib import Path
if not os.environ.get('CELLFIELD_INDEX_URL','').startswith('https://'):raise SystemExit('Set CELLFIELD_INDEX_URL to the approved internal mirror')
env={k:v for k,v in os.environ.items() if not k.startswith('PIP_') or k=='PIP_CERT'}
env.update(PIP_CONFIG_FILE=os.devnull,PIP_DISABLE_PIP_VERSION_CHECK='1',PIP_INDEX_URL=os.environ['CELLFIELD_INDEX_URL'])
v=sys.version_info
tag=('win' if os.name=='nt' else 'lin')+str(v.major)+str(v.minor)
args=['-r','requirements-optional.txt'] if '--extras' in sys.argv else []
w=Path('wheels')/tag;w.mkdir(parents=True,exist_ok=False)
subprocess.run([sys.executable,'-m','pip','download','--only-binary=:all:','--dest',str(w),'-r','requirements.txt',*args],check=True,env=env)
(w/'sha256.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in w.glob('*.whl')},indent=2),'utf-8')
