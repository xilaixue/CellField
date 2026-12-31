"""Local command-line adapter. All material writes enter a separate review queue."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from . import ingest_material as m

ASSETS = Path(__file__).resolve().parents[2] / 'assets' / 'bridge'


def literature_check():
    rows, sig = m.rows_from_file(ASSETS/'public.csv')
    result={'input':sig, 'scope':'同一张表的定义与舍入一致性检查，不是镀锂预测验证', 'cases':{}}
    for material in ('Celgard 2500','Celgard 2325'):
        q = {r['property']:r['value'] for r in rows if r['material']==material}
        pred = q['tau_factor']/q['porosity']
        result['cases'][material]={'source':rows[0]['source'], 'N_from_tau_over_epsilon':pred,
            'reported_N':q['macmullin'], 'relative_difference':pred/q['macmullin']-1,
            'N_bruggeman_exponent_1_5':q['porosity']**(-1.5)}
    return result


def parser():
    p=argparse.ArgumentParser(description='CellField • 离线数据与几何入口')
    sub=p.add_subparsers(dest='action',required=True)
    for action in ('import','manual','materials','history','review','get'):
        s=sub.add_parser(action)
        s.add_argument('--db',required=True,help='本地专用 SQLite 文件')
        if action=='import':
            s.add_argument('file')
            s.add_argument('--sheet')
        if action=='manual':
            for field in m.COLUMNS:
                s.add_argument('--'+field,required=True)
        if action=='materials':
            s.add_argument('--config',required=True)
            s.add_argument('--sample',required=True)
        if action=='review':
            s.add_argument('--ids',type=int,nargs='+',required=True)
            s.add_argument('--reviewer',required=True)
            s.add_argument('--decision',choices=['approve','reject'],required=True)
            s.add_argument('--human-confirmed',action='store_true',required=True)
        if action=='get':
            s.add_argument('--id',type=int,required=True)
            s.add_argument('--unit',required=True)
    sub.add_parser('literature')
    s=sub.add_parser('pdf')
    s.add_argument('file')
    s.add_argument('--pages',type=int,nargs='+',required=True)
    s=sub.add_parser('check-map')
    s.add_argument('folder')
    s.add_argument('--width-um',type=float,required=True)
    s.add_argument('--thickness-um',type=float,required=True)
    s.add_argument('--reservoir-edge',choices=['top','bottom'],required=True)
    s.add_argument('--out')
    s.add_argument('--reviewer')
    s.add_argument('--human-confirmed',action='store_true')
    for action in ('segment','virtual','cad','pores'):
        s=sub.add_parser(action)
        s.add_argument('--out',required=True)
        s.add_argument('--grid',type=int,nargs=2,required=True,metavar=('NY','NX'))
        s.add_argument('--px-um',type=float,required=True)
        if action in ('virtual','pores'):
            s.add_argument('--shape',type=int,nargs=3,required=True,metavar=('Z','H','W'))
            if action=='virtual':
                s.add_argument('--sigma-um',type=float,required=True)
            else:
                s.add_argument('--diameters-um',type=float,nargs='+',required=True)
                s.add_argument('--weights',type=float,nargs='+',required=True)
            s.add_argument('--phi',type=float,required=True)
            s.add_argument('--seed',type=int,required=True)
        else:
            s.add_argument('file')
        if action=='segment':
            s.add_argument('--dz-um',type=float)
            s.add_argument('--threshold',type=float,required=True)
            s.add_argument('--void',choices=['dark','bright'],required=True)
            s.add_argument('--roi',nargs=4,type=int)
        if action=='cad':
            s.add_argument('--shape',nargs=2,type=int,required=True,metavar=('H','W'))
            s.add_argument('--origin-um',nargs=2,type=float,required=True)
            s.add_argument('--inside',choices=['solid','void'],required=True)
            s.add_argument('--unit-um',type=float)
            s.add_argument('--z-um',type=float)
    return p


def dispatch(a):
    op=a.action
    if op=='pdf':
        return m.extract_pdf(a.file,a.pages)
    if op=='literature':
        return literature_check()
    if op in ('import','manual','materials'):
        if op=='import':
            rows,origin=m.rows_from_file(a.file,a.sheet)
        elif op=='materials':
            rows,origin=m.materials(a.config,a.sample)
        else:
            rows,origin=[{k:getattr(a,k) for k in m.COLUMNS}],'manual'
        return m.registry(a.db,'stage',rows=rows,origin=origin)
    if op=='history':
        return m.registry(a.db,'list')
    if op=='review':
        return m.registry(a.db,a.decision,ids=a.ids,reviewer=a.reviewer)
    if op=='get':
        return m.registry(a.db,'get',ids=[a.id],unit=a.unit)
    from . import ingest_geometry as g
    if op=='check-map':
        if a.out is not None and not a.human_confirmed:
            raise ValueError('输出映射前必须获得人工复核')
        return g.check_map(a.folder,a.width_um,a.thickness_um,a.reservoir_edge,a.reviewer,a.out)
    if op=='pores':
        geom=g.pore_distribution(a.shape,a.px_um,a.diameters_um,a.weights,a.phi,a.seed)
    elif op=='segment':
        geom=g.segment(a.file,a.px_um,a.dz_um,a.threshold,a.void,a.roi)
    elif op=='virtual':
        geom=g.virtual(a.shape,a.px_um,a.sigma_um,a.phi,a.seed)
    elif op=='cad':
        geom=g.cad(a.file,a.origin_um,a.shape,a.px_um,a.inside,a.unit_um,a.z_um)
    else:
        raise ValueError('不支持的命令')
    return g.save_geometry(a.out,a.grid,*geom)


def main(argv=None):
    a=parser().parse_args(argv)
    try:
        result=dispatch(a)
        print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
        return 0
    except Exception as exc:
        # External data should never leak credentials; keep failures local.
        err = str(exc) if a.action!='materials' else '请核对材料数据服务的授权、证书、白名单、字段映射及样品编号，未导入'
        print(json.dumps({'error':type(exc).__name__,'detail':err},ensure_ascii=False),file=sys.stderr)
        return 2


if __name__=='__main__':
    raise SystemExit(main())
