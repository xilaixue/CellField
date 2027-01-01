"""Model registry, strict study gate, finite results, refinement checks."""
import json, hashlib, math, sys
from pathlib import Path
import numpy as np
from . import separator,benchmarks
from .physics import MODELS as AUX
from .extra import MODELS as EXTRA
MODELS=separator.MODELS|AUX|benchmarks.MODELS|EXTRA
from .solid import MODELS as SOLID
MODELS.update(SOLID)
from .moving import MODELS as MOVING
MODELS.update(MOVING)
from importlib.util import find_spec
if find_spec("pybamm") is not None:
    from .dfn import MODELS as PB
    MODELS.update(PB)
VERSION='1.3.0'
ROOT=Path(__file__).resolve().parents[2]

def normal(obj):
    if isinstance(obj,dict):return {str(k):normal(v) for k,v in obj.items()}
    if isinstance(obj,(tuple,list)):return [normal(v) for v in obj]
    if isinstance(obj,np.ndarray):return normal(obj.tolist())
    if isinstance(obj,np.generic):return normal(obj.item())
    if isinstance(obj,float) and not math.isfinite(obj):raise ValueError('发现非有限数值，禁止报告。')
    return obj

def dumps(obj,indent=None):
    return json.dumps(normal(obj),allow_nan=False,ensure_ascii=False,indent=indent)

def readjson(f):
    def pairs(o):
        data={}
        for k,v in o:
            if k in data: raise ValueError(f'重复字段 {k}')
            data[k]=v
        return data
    text=Path(f).read_text(encoding="utf-8-sig")
    return normal(json.loads(text,object_pairs_hook=pairs))

def digest(c):
    obj={k:v for k,v in c.items() if k!='approval'}
    raw=json.dumps([VERSION,normal(obj)],ensure_ascii=True,sort_keys=True,allow_nan=False,separators=(',',':'))
    return hashlib.sha256(raw.encode()).hexdigest()

def catalog():
    return {k:{a:b for a,b in spec.items() if a in ('title','scope','params')} for k,spec in MODELS.items()}

def template(model,demo=False):
    spec=MODELS[model]
    d={'model':model,'mode':'demo' if demo else 'study','params':{k:v[2] if demo else None for k,v in spec['params'].items()},
       'units':{k:v[1] for k,v in spec['params'].items()}}
    if not demo:d.update(sources={k:'' for k in spec['params']},approval='')
    if not demo and model=='wetting':
        from .screen import wetting_fields
        d["wetting_context"]=wetting_fields()
    return d

def validate(c,require_approval=True):
    if not isinstance(c,dict):return ['请提供 JSON 对象']
    m=c.get('model')
    if not isinstance(m,str) or m not in MODELS:return ['请选择已实现的模型，或提交建模需求以供人工审查']
    issues=[]
    mode=c.get('mode')
    if mode not in ('study','demo'):issues.append('请明确 mode 为 study 或 demo')
    extras=set(c)-{'model','mode','params','units','sources','approval','porosity','map_source','mask','notes','case_id'}
    if m=='wetting' and mode=='study':
        extras.discard('wetting_context')
    if extras:issues.append('未知配置字段 '+','.join(sorted(extras)))
    p=c.get('params'); u=c.get('units',{}); src=c.get('sources',{})
    if not all(isinstance(d,dict) for d in (p,u,src)):return ['params / units / sources 应为字典']
    spec=MODELS[m]['params']
    extra=(set(p)|set(u)|set(src))-set(spec)
    if extra:issues.append('未知参数 '+','.join(sorted(extra)))
    for k,(label,unit,default,lo,hi) in spec.items():
        v=p.get(k)
        if v is None:
            issues.append(f'请提供 {k} {label} [{unit}]')
            continue
        if type(v) not in (int,float) or not lo<=v<=hi or not math.isfinite(v):
            issues.append(f'{k} 需要范围 {lo} 至 {hi} 内的有限数值 [{unit}]')
        elif isinstance(default,int) and type(v)!=int:
            issues.append(f'{k} 应为整数')
        if (mode=='study' or k in u) and u.get(k)!=unit:issues.append(f'{k} 需确认单位 [{unit}]')
        if mode=='study' and (not isinstance(src.get(k),str) or not src[k].strip() or src[k].strip().lower() in ('?','待定','demo','unknown','n/a','tbd','示例')):
            issues.append(f'请说明 {k} 的数据来源或设定依据')
    if 'mask' in c:
        try:
            a=np.asarray(c['mask'])
            if m!='voxel' or not isinstance(c.get('map_source'),str) or not c['map_source'].strip() or p['radius']!=0 or a.shape!=tuple(p['n'+d] for d in 'zyx') or not np.isin(a,[0,1]).all(): raise ValueError
        except (ValueError,TypeError,KeyError):issues.append('请核对三维孔结构来源、尺寸、朝向、二值性，radius 需显式设为 0。')
    if 'porosity' in c:
        if m!='separator' or not isinstance(c.get('map_source'),str) or not c['map_source'].strip():
            issues.append('局部孔隙率图仅适用 separator，需给出 map_source、方向与尺度依据')
        if p.get('deficit')!=0:issues.append('需将 deficit 设为 0 并确认覆盖各层初始孔隙率')
        try:
            a=np.asarray(c['porosity'])
            if a.dtype.kind not in 'iuf' or a.ndim!=2 or min(a.shape)<2 or a.size>262144 or not ((a>0)&(a<1)).all():raise ValueError
        except (ValueError,TypeError):
            issues.append('局部孔隙率应为矩形数值阵列，值严格介于 0 与 1，最多 262144 项')
    if mode=='study' and m=='wetting' and not issues:
        from .screen import wetting_review
        try:
            assessment=wetting_review(p,c.get("wetting_context",{}))
            if assessment["status"]!="candidate":
                issues.extend(assessment["questions"]+assessment["cautions"] or ["请复核浸润模型适用性。"])
        except (TypeError,ValueError,ArithmeticError) as exc:
            issues.append(str(exc))
    if mode=='study' and require_approval and not issues and c.get('approval')!=digest(c):
        issues.append('输入已齐，请人核对几何、材料、单位、边界及工况后确认本版摘要。')
    return issues

def run(c):
    errors=validate(c)
    if errors:raise ValueError(' / '.join(errors))
    s=MODELS[c['model']]
    kw={'porosity':c['porosity']} if 'porosity' in c else {}
    if 'mask' in c:kw['mask']=c['mask']
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        r=s['solve'](dict(c['params']),**kw)
    if c['model']=='wetting' and c['mode']=='study':
        from .screen import wetting_review
        r["assessment"]=wetting_review(c["params"],c["wetting_context"])
        r["limits"].append("已做管束适用性预筛，尚未证明实际误差在目标内。")
    if not r.get('checks') or not r.get('metrics'):raise ValueError('缺少自检或指标')
    if any(not isinstance(v,(bool,np.bool_)) for v in r['checks'].values()):raise ValueError('布尔自检无效')
    for f in r.get('fields',{}).values():
        if np.shape(f)!=(len(r['y']),len(r['x'])): raise ValueError('网格尺寸与场不匹配')
    for k in ('series','history'):
        if k in r and len({len(a) for a in r[k].values()})!=1: raise ValueError('列长不一致')
    def finite(v):
        if isinstance(v,dict):
            for u in v.values():finite(u)
        elif isinstance(v,(list,tuple)):
            for u in v:finite(u)
        elif isinstance(v,(np.ndarray,np.number,int,float)) and not np.isfinite(v).all():
            raise ValueError('计算结果含非有限值')
    finite(r)
    r.update(model=c['model'],mode=c['mode'],scope=s['scope'],title=s['title'],version=VERSION,digest=digest(c))
    return r

def refine(c,r):
    if c['model'] not in ('separator','moving'):raise ValueError('自动加密支持 separator 或 moving。')
    p=c['params']
    fine=dict(p,nx=p['nx']*2,nl=p['nl']*2)
    delta=dict(p,steps=p['steps']*2)
    checks={}
    for name,p2 in [('网格加倍',fine),('时间步减半',delta)]:
        c2=dict(c,params=p2)
        # Numerical audit only. Conditions held fixed, not a new experiment.
        if c2['mode']=='study': c2['approval']=digest(c2)
        alt=run(c2)
        dif={}
        for k,base in r['metrics'].items():
            if k in ('等效温升 (K)','沉积厚度 CV (%)'):
                dif[k]=abs(alt['metrics'][k]-base)
            else:
                dif[k]=abs(alt['metrics'][k]-base)/max(abs(alt['metrics'][k]),1e-14)
        checks[name]=dict(nx=p2['nx'],nl=p2['nl'],steps=p2['steps'],metrics=alt['metrics'],delta=dif,
           checks=alt['checks'],residuals=alt.get('residuals',{}))
        r['checks'][name]=bool(all(alt['checks'].values()) and all(v<=(
           .05 if k=='沉积厚度 CV (%)' else .01 if k=='等效温升 (K)' else .01) for k,v in dif.items()))
    r['refinement']=checks
    return r

