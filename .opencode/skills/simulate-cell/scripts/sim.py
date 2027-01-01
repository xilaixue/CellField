"""CellField CLI. All file arguments are user-supplied paths on this host."""
import os,sys,platform,json,hashlib,shutil,importlib.metadata
from pathlib import Path
import argparse,uuid
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]=os.environ.get('CELLFIELD_THREADS','1')
os.environ['PYBAMM_DISABLE_TELEMETRY']='true'
for stream in (sys.stdout,sys.stderr):
    if hasattr(stream,'reconfigure'):stream.reconfigure(encoding='utf-8')
def doctor():
    s={'python':sys.version.split()[0],'platform':platform.platform(),'cpus':os.cpu_count(),
       'nvidia_smi_on_path':bool(shutil.which('nvidia-smi')),'default_backend':'CPU','opencode_on_path':bool(shutil.which('opencode'))}
    for d in ['numpy','scipy','matplotlib','openpyxl','python-pptx','pillow','pypdf','av','ezdxf','cadquery','pybamm']:
        try:s[d]=importlib.metadata.version(d)
        except importlib.metadata.PackageNotFoundError:s[d]=None
    print(json.dumps(s,ensure_ascii=False,indent=2))
    return 0 if all((s['numpy'],s['scipy'])) else 2
def main(argv):
    if argv and argv[0]=='doctor':return doctor()
    if argv and argv[0] in ('bridge','analyze','team','chat','assess'):
        from importlib import import_module
        return import_module('cellfield.'+{'analyze':'analysis','assess':'screen'}.get(argv[0],argv[0])).main(argv[1:])
    from cellfield.engine import (MODELS,template,normal,readjson,dumps,catalog,validate,digest,run,refine)
    from cellfield.export import export,FORMATS
    p=argparse.ArgumentParser(description='CellField • 离线多物理场仿真')
    sub=p.add_subparsers(dest='cmd',required=True)
    for act in ('doctor','bridge','analyze','team','chat','models','template','check','approve','solve','demo','assess','verify','fundamentals','serve','attach-map','attach-volume','material','suite'):
        s=sub.add_parser(act)
        if act in ('template','demo'):s.add_argument('model',choices=list(MODELS))
        if act=='template':s.add_argument('--demo',action='store_true')
        if act in ('check','solve','approve','attach-map','attach-volume','material'):s.add_argument('project')
        if act=='approve':s.add_argument('--confirmed-digest',required=True)
        if act=='material':
            s.add_argument('--db',required=True);s.add_argument('--id',type=int,required=True);s.add_argument('--key',required=True)
        if act in ('attach-map','attach-volume'):s.add_argument('folder')
        if act in ('solve','demo','suite'):
            s.add_argument('--formats',default='html,png,csv,report',help='all or '+','.join(FORMATS))
            s.add_argument('--refine',action='store_true')
        if act=='serve':
            s.add_argument('--port',type=int,default=8765)
            s.add_argument('--open',action='store_true')
        if act not in ('doctor','bridge','analyze','team','chat','assess'):s.add_argument('--out',required=act in ('approve','attach-map','attach-volume','material'))
    a=p.parse_args(argv)
    def emit(obj,code=0):
        text=dumps(obj,indent=2)
        if a.out:
            with Path(a.out).open('x',encoding='utf-8') as f:f.write(text+'\n')
            print(dumps({'path':str(a.out),'exit':code}))
        else:print(text)
        return code
    if a.cmd=='serve':
        from cellfield.server import serve
        return serve(a.port,Path(a.out or 'cellfield-runs').resolve(),a.open)
    if a.cmd=='models':return emit(catalog())
    if a.cmd=='template':return emit(template(a.model,a.demo))
    if a.cmd=='fundamentals':
        from cellfield.fundamentals import evaluate
        result=evaluate()
        return emit(result,0 if all(result['checks'].values()) else 3)
    if a.cmd=='verify':
        from cellfield.benchmarks import verify
        v=verify()
        return emit(v,0 if all(v['checks'].values()) else 3)
    if a.cmd=='suite':
        root=Path(a.out or ('suite-'+uuid.uuid4().hex[:8]))
        root.mkdir(exist_ok=False,parents=True)
        results={}
        for m in MODELS:
            args=['demo',m,'--out',str(root/m),'--formats',a.formats]
            if m in ('separator','moving') and a.refine:args.append('--refine')
            results[m]=main(args)
        (root/'suite.json').write_text(dumps(results,indent=2),'utf-8')
        return max(results.values())
    c=template(a.model,True) if a.cmd=='demo' else readjson(a.project)
    if a.cmd in ('material','attach-map','attach-volume'):
        if c.get('mode')!='study':raise ValueError('数据导入仅允许正式工程，请使用空白模板。')
        if a.cmd=='attach-volume':
            import numpy as np
            d=Path(a.folder); meta=readjson(d/'meta.json');z=c['params']
            if c['model']!='voxel' or z['radius']!=0 or meta['shape_zyx']!=[z['nz'],z['ny'],z['nx']]:
                raise ValueError('需要匹配的三维体素网格与零夹杂半径。')
            if not np.allclose(np.array(meta['spacing_xyz_um'])*[z['nx'],z['ny'],z['nz']],[z['width'],z['depth'],z['height']],rtol=1e-6,atol=0):
                raise ValueError('体素物理尺寸不匹配。')
            if hashlib.sha256((d/'mask.npz').read_bytes()).hexdigest()!=meta.get('mask_sha256'):
                raise ValueError('三维掩膜已改变，请重新分割并核对版本。')
            with np.load(d/'mask.npz',allow_pickle=False) as b:
                c['mask']=b['void'].tolist()
            c['map_source']=dumps(meta)
        elif a.cmd=='material':
            from cellfield.ingest_material import registry
            unit=MODELS[c['model']]['params'][a.key][1]
            record=registry(a.db,'get',ids=[a.id],unit=unit)
            c['params'][a.key]=record['value']
            c['sources'][a.key]=dumps(record)
        else:
            import numpy as np
            d=Path(a.folder);meta=readjson(d/'review.json');src=d/'porosity.csv'
            if meta['status']!='human_confirmed' or meta['output_row_zero']!='reservoir' or hashlib.sha256(src.read_bytes()).hexdigest()!=meta['output_sha256']:
                raise ValueError('需要复核后且未修改的图谱。')
            z=c['params']
            if c['model']!='separator' or z['deficit']!=0 or not np.allclose([z['width'],z['d1']+z['dc']+z['d2']],[meta['width_um'],meta['thickness_um']],rtol=1e-6,atol=0):
                raise ValueError('请核对工程宽度、总厚度、模型和 deficit。')
            c['map_source']=dumps(meta);c['porosity']=np.loadtxt(src,delimiter=',').tolist()
        c['approval']=''
        return emit(c)
    if a.cmd=='approve':
        if c.get('mode')!='study' or validate(c,False) or a.confirmed_digest!=digest(c):
            raise ValueError('请先 check 并由人确认完全一致的工程。')
        c['approval']=digest(c)
        return emit(c)
    issues=validate(c)
    if a.cmd=='check' or issues:
        obj={'status':'needs_input' if issues else 'ready','questions':issues,'digest':digest(c)}
        if a.cmd=='check':
            if c.get("model")=="wetting" and c.get("mode")=="study" and not validate(c,False):
                from cellfield.screen import wetting_review
                obj["assessment"]=wetting_review(c["params"],c["wetting_context"])
            return emit(obj,2 if issues else 0)
        print(dumps(obj));return 2
    formats=FORMATS if a.formats=='all' else [v.strip() for v in a.formats.split(',') if v.strip()]
    r=run(c)
    if a.refine:r=refine(c,r)
    root=Path(a.out or ('run-'+uuid.uuid4().hex[:10]))
    files=export(root,c,r,formats)
    print(dumps({'status':r['status'],'output':str(root.resolve()),'files':files,'metrics':r['metrics'],'checks':r['checks'],'skipped':r['skipped']}))
    return 0 if all(r['checks'].values()) else 3
if __name__=='__main__':
    try:raise SystemExit(main(sys.argv[1:]))
    except Exception as e:
        print(json.dumps({'status':'stopped','reason':str(e),'type':type(e).__name__},ensure_ascii=False),file=sys.stderr)
        raise SystemExit(2)

