"""Launch using this distribution's interpreter, preserving the caller's working directory."""
from pathlib import Path
import os,subprocess,sys
def main():
    home=Path(__file__).resolve().parent
    py=home/'.venv'/('Scripts/python.exe' if os.name=='nt' else 'bin/python')
    if not py.is_file(): py=Path(sys.executable)
    driver=home/'.opencode/skills/simulate-cell/scripts/sim.py'
    return subprocess.call([str(py),str(driver),*sys.argv[1:]],env={**os.environ,'PYTHONUTF8':'1','PYTHONDONTWRITEBYTECODE':'1'})
if __name__=='__main__':raise SystemExit(main())
