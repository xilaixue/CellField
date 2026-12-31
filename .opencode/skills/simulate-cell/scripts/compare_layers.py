"""Equal total thickness 18 µm. Synthetic conditions only. No external reads or writeback."""
import csv,sys,os
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from cellfield.engine import template,run,refine,dumps
from concurrent.futures import ProcessPoolExecutor
def one(job):
    name,d1,dc,d2,lost=job
    c=template('separator',True)
    c['params'].update(d1=d1,d2=d2,dc=dc,deficit=lost)
    r=refine(c,run(c))
    return {'label':name,'case':c,'metrics':r['metrics'],'refinement':r['refinement'],'checks':r['checks'],'series':r['series']}
def main(folder):
    jobs=[('均匀对照',7.,2.,9.,0.),('有缺陷，无涂层',8.,0.,10.,.45),('有缺陷，1 µm 涂层',7.5,1.,9.5,.45),('有缺陷，2 µm 涂层',7.,2.,9.,.45),('有缺陷，3 µm 涂层',6.5,3.,8.5,.45)]
    with ProcessPoolExecutor(max_workers=min(3,os.cpu_count() or 1)) as pool:out=list(pool.map(one,jobs))
    folder.mkdir(exist_ok=False,parents=True)
    (folder/'comparison.json').write_text(dumps(out,2),'utf-8')
    with (folder/'comparison.csv').open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(['示例','近层 µm','涂层 µm','远层 µm','近层中心相对孔隙损失',*out[0]['metrics'],'检查通过'])
        for job,r in zip(jobs,out):w.writerow([*job,*r['metrics'].values(),all(r['checks'].values())])
    return 0 if all(all(r['checks'].values()) for r in out) else 3
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
