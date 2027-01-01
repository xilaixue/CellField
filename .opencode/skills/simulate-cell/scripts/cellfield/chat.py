"""Small chat packets. The existing host handles intent, session state and human identity."""
import argparse,sys,secrets
from pathlib import Path
from .engine import MODELS,validate,template,digest,dumps,readjson
from .export import FORMATS

def missing(c):
    issues=validate(c)
    if not issues:return None
    review=not validate(c,False)
    assessment=None
    if review and c.get("model")=="wetting":
        from .screen import wetting_review
        assessment=wetting_review(c["params"],c["wetting_context"])
    return dict(schema='cellfield.chat.v1',status='needs_approval' if review else 'needs_input',
          assessment=assessment,digest=digest(c) if isinstance(c,dict) else None,questions=issues,files=[],calculated=False,
          markdown=(assessment['markdown']+'\n\n' if assessment else '')+('请核对工程输入、来源和边界条件，确认这一版本后再计算。' if review else
          '还不能求解。请先补充以下信息。\n\n'+'\n'.join('- '+s for s in issues[:6])+('\n\n另有 %d 项待核对，详见 questions。'%(len(issues)-6) if len(issues)>6 else '')))

def packet(r,files,job):
    failed=[k for k,v in r['checks'].items() if not v]
    if not r['checks']:failed=['无内置检查']
    md=['**'+r['title']+'**　'+r['status'],'','| 指标 | 数值 |','|---|---:|']
    md += ['| '+k+' | '+format(v,'.6g')+' |' for k,v in list(r['metrics'].items())[:6]]
    if failed:md+=['','需复核　'+'、'.join(failed)]
    md+=['',r['limits'][0]]
    if r['model']=='conduction':md+=['','独立基准中，相对公开 COMSOL 解的差值超出预设 0.01 K 门槛。']
    if r.get('assessment'):md+=['',r['assessment']['markdown']]
    md.extend(r.get('skipped',[]))
    return dict(schema='cellfield.chat.v1',status='needs_review' if failed else 'computed',
        calculated=True,job=job,mode=r['mode'],model=r['model'],digest=r['digest'],title=r['title'],
        assessment=r.get('assessment'),notice=r['status'],metrics=r['metrics'],checks=r['checks'],limits=r['limits'],markdown='\n'.join(md),
        image='summary.png' if 'summary.png' in files else None,files=files)

def main(argv):
    a=argparse.ArgumentParser(description='Use inside OpenCode chat without starting a web server')
    g=a.add_mutually_exclusive_group(required=True)
    g.add_argument('--demo',choices=sorted(MODELS))
    g.add_argument('--assess',help='Physics triage JSON, no solver dispatched')
    g.add_argument('--project' ,help='Study JSON. No automatic parameter injection.')
    a.add_argument('--out',help='Parent directory for conversation jobs')
    a.add_argument('--formats',default='png,csv,html')
    a.add_argument('--refine',action='store_true')
    x=a.parse_args(argv)
    if x.assess:
        from .regimes import assess
        if x.refine or x.out:
            raise ValueError("选型不直接求解。保存报告请使用 assess --out。")
        result=assess(readjson(x.assess))
        print(dumps(result))
        return {"needs_input":2,"needs_review":3}.get(result["status"],0)
    c=template(x.demo,True) if x.demo else readjson(x.project)
    if not x.demo and (not isinstance(c,dict) or c.get('mode')!='study'):
        raise ValueError('真实项目需要 study 配置。只有明确要求演示时才使用 --demo。')
    pending=missing(c)
    if pending:
        print(dumps(pending));return 2
    from .engine import run,refine
    from .export import export
    fmt=FORMATS if x.formats=='all' else [n.strip() for n in x.formats.split(',') if n.strip()]
    if set(fmt)-set(FORMATS):raise ValueError('输出格式未注册')
    job=secrets.token_hex(16)
    d=Path(x.out or 'cellfield-runs')/job
    r=run(c)
    if x.refine:r=refine(c,r)
    files=export(d,c,r,fmt)
    output=packet(r,files,job)
    output['local_directory']=str(d.absolute())
    print(dumps(output))
    return 3 if output['status']=='needs_review' else 0

