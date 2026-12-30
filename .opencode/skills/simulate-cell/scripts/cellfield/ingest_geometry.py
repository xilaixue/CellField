"""Generate reviewable pore masks and conservative block averages. Never assign conductivity."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import struct

import numpy as np
from PIL import Image, ImageSequence

VOXELS = 32_000_000


def pos(x):
    if not np.isfinite(x) or x <= 0:
        raise ValueError('尺寸与间距必须为有限正值')
    return x


def fingerprint(f):
    with open(f,'rb') as src:
        h = hashlib.sha256()
        for b in iter(lambda: src.read(65536), b''):
            h.update(b)
        return h.hexdigest()


def segment(path, px_um, dz_um, threshold, void, roi=None):
    """Grayscale only. Reject color overlays, missing z scales or ambiguous clipping."""
    path = Path(path)
    if path.is_dir():
        exts = {'.png','.tif','.tiff','.bmp'}
        key = lambda f: [int(tok) if tok.isdigit() else tok for tok in re.split('(\\d+)', f.name.lower())]
        files = sorted((f for f in path.iterdir() if f.suffix.lower() in exts and f.is_file()), key=key)
    else:
        files = [path]
    if not files or not np.isfinite(threshold) or void not in ('dark','bright'):
        raise ValueError('需指定灰度图、阈值及孔相明暗')
    frames, meta = [], {'kind':'segmented','threshold':threshold,'void':void,'roi':roi,'files':[]}
    size = 0
    reference = None
    for f in files:
        meta['files'].append([f.name,fingerprint(f)])
        with Image.open(f) as im:
            for frame in ImageSequence.Iterator(im):
                if frame.mode not in ('L','I','F','I;16','I;16L','I;16B'):
                    raise ValueError('仅接受原始灰度图，请先去除伪彩、标尺与标注')
                sig = (frame.mode,frame.size)
                if reference is not None and sig != reference:
                    raise ValueError('切片尺寸与灰度位深须一致')
                reference = sig
                if frame.width*frame.height > VOXELS:
                    raise ValueError('切片过大，请先截取 ROI')
                if roi:
                    x0,y0,x1,y1 = roi
                    if not (0 <= x0 < x1 <= frame.width and 0 <= y0 < y1 <= frame.height):
                        raise ValueError('ROI 应为左上、右下像素坐标，右下不含')
                    frame = frame.crop(tuple(roi))
                a = np.asarray(frame)
                size += a.size
                if size > VOXELS or not np.isfinite(a).all():
                    raise ValueError('像素过多或出现非有限数值')
                frames.append(a <= threshold if void == 'dark' else a >= threshold)
    mask = np.stack(frames)
    if mask.all() or not mask.any():
        raise ValueError('未能分出两相，请确认 ROI、灰度范围和阈值')
    if len(mask)>1 and dz_um is None:
        raise ValueError('多切片必须提供 --dz-um')
    return mask, [pos(px_um), pos(px_um), pos(dz_um) if dz_um is not None else None], meta


def virtual(shape, px_um, corr_um, phi, seed):
    from scipy.ndimage import gaussian_filter
    z,h,w = shape
    if min(shape)<1 or z*h*w>VOXELS or not 0 < phi < 1:
        raise ValueError('尺寸越界或孔隙率不在 (0,1)')
    sigma = pos(corr_um)/pos(px_um)
    if sigma>min(w,h)/2 or sigma>128:
        raise ValueError('高斯核相对视场过大')
    a = gaussian_filter(np.random.default_rng(seed).standard_normal(shape,dtype=np.float32),sigma,mode='wrap')
    k = round(phi*a.size)
    if k==0 or k==a.size:
        raise ValueError('像素不足以分辨两相')
    # Stable ties via explicit rank. corr_um is a smoothing sigma, not the physical pore radius.
    indices = np.argpartition(a.ravel(),a.size-k)[-k:]
    mask = np.zeros(shape,dtype=bool)
    mask.ravel()[indices] = True
    return mask, [px_um,px_um,px_um if z>1 else None], {'kind':'virtual','requested_fraction':phi,
                'kernel_sigma_um':corr_um,'seed':seed,'algorithm':'periodic Gaussian-smoothed noise, rank cut'}


def _stl(path):
    b = path.read_bytes()
    n = struct.unpack_from('<I',b,80)[0] if len(b)>=84 else 0
    if n and 84 + 50*n == len(b):
        dtype = [('normal','<f4',(3,)),('vertices','<f4',(3,3)),('attr','<u2')]
        return np.frombuffer(b,dtype=dtype,offset=84)['vertices'].astype(float)
    vv = []
    for line in b.decode('ascii').splitlines():
        toks = line.strip().split()
        if toks and toks[0].lower()=='vertex':
            if len(toks)!=4:
                raise ValueError('ASCII STL 顶点格式错误')
            vv.append([float(t) for t in toks[1:]])
    return np.asarray(vv).reshape(-1,3,3)


def _slice(tri, z):
    if not len(tri) or not np.isfinite(tri).all():
        raise ValueError('空或非法网格')
    if np.isclose(tri[:,:,2], z, atol=1e-10, rtol=0).any():
        raise ValueError('切面经过顶点，请微调 --z-um 避免退化截线')
    a, b = tri, np.roll(tri, -1, axis=1)
    cuts = (a[:,:,2] > z) != (b[:,:,2] > z)
    a, b = a[cuts], b[cuts]
    if not len(a):
        raise ValueError('给定 z 截面未与模型相交')
    t = ((z - a[:,2]) / (b[:,2] - a[:,2]))[:,None]
    lines = (a[:,:2] + t*(b[:,:2]-a[:,:2])).reshape(-1,2,2)
    _, counts = np.unique(lines.reshape(-1,2).round(7), axis=0, return_counts=True)
    if not (counts==2).all():
        raise ValueError('截线不闭合或相互接触，请修复几何')
    return lines


def _dxf(path, scale, tol):
    import ezdxf
    doc = ezdxf.readfile(str(path))
    lines = []
    for e in doc.modelspace():
        kind = e.dxftype()
        if kind not in ('CIRCLE','LWPOLYLINE') or tuple(e.dxf.extrusion)!=(0,0,1):
            raise ValueError('仅接受 XY 平面 CIRCLE 或闭合直边 LWPOLYLINE')
        if kind=='CIRCLE':
            if e.dxf.center.z != 0:
                raise ValueError('DXF 应在 z=0')
            r = pos(float(e.dxf.radius))*scale
            n = max(24, int(np.ceil(np.pi*np.sqrt(r/(2*tol)))))
            if n>100000:
                raise ValueError('圆离散过密')
            t = np.linspace(0,2*np.pi,n,endpoint=False)
            poly = np.array(tuple(e.dxf.center)[:2])*scale + r*np.column_stack((np.cos(t),np.sin(t)))
        else:
            if not e.closed or e.has_arc or e.has_width or e.dxf.elevation!=0 or len(e)<3:
                raise ValueError('DXF 折线须闭合、无 bulge、无宽度，且在 z=0')
            poly = np.array(e.get_points('xy'))*scale
        lines.append(np.stack([poly,np.roll(poly,-1,axis=0)],axis=1))
    if not lines:
        raise ValueError('DXF 无有效轮廓')
    return np.vstack(lines)


def cad(path, origin_um, shape, px_um, inside, unit_um=None, z_um=None):
    """XY plane cut, scanline even-odd fill on supplied rectangular ROI."""
    path=Path(path)
    h,w=shape
    if min(shape)<1 or h*w>VOXELS or path.stat().st_size>64*1024**2:
        raise ValueError('CAD 或栅格过大')
    pos(px_um)
    suffix = path.suffix.lower()
    if suffix in ('.step','.stp'):
        if unit_um is not None or z_um is None:
            raise ValueError('STEP 由 CAD 内核统一到 mm，仅指定 --z-um')
        import cadquery as cq
        shapes=cq.importers.importStep(str(path)).solids().vals()
        if not shapes:
            raise ValueError('STEP 需封闭实体')
        pieces = []
        for obj in shapes:
            vv, idx = obj.tessellate(px_um/4000, 0.1)
            pieces.append(np.array([v.toTuple() for v in vv])[np.asarray(idx,dtype=int)]*1000)
        lines=_slice(np.vstack(pieces), z_um)
    elif suffix=='.stl' and unit_um is not None and z_um is not None:
        lines=_slice(_stl(path)*pos(unit_um), z_um)
    elif suffix=='.dxf' and unit_um is not None and z_um is None:
        lines=_dxf(path,pos(unit_um),px_um/4)
    else:
        raise ValueError('STL 需 --unit-um 和 --z-um，DXF 只需 --unit-um。检查 CAD 后缀')
    if not np.isfinite(lines).all() or not np.isfinite(origin_um).all() or h*len(lines)>150_000_000:
        raise ValueError('请简化轮廓、减小行数或核实坐标')
    x=origin_um[0]+(np.arange(w)+.5)*px_um
    y=origin_um[1]+(h-.5-np.arange(h))*px_um
    x0,y0=lines[:,0].T
    x1,y1=lines[:,1].T
    mask=np.empty((1,h,w),dtype=bool)
    for i, v in enumerate(y):
        s=(y0>v)!=(y1>v)
        xx=x0[s]+(v-y0[s])*(x1[s]-x0[s])/(y1[s]-y0[s])
        if xx.size%2:
            raise ValueError('轮廓不闭合')
        mask[0,i]=np.searchsorted(np.sort(xx),x,side='right')%2==1
    if not mask.any() or mask.all():
        raise ValueError('栅格未分辨两相，请复核单位、ROI 或切片位置')
    if inside=='solid':
        mask=~mask
    return mask,[px_um,px_um,None],{'kind':'cad-section','file':path.name,'sha256':fingerprint(path),
        'unit_um':unit_um,'z_um':z_um,'origin_um_bottom_left':origin_um,'inside':inside,'fill':'even-odd'}


def save_geometry(out, grid, mask, spacing, meta):
    z,h,w=mask.shape
    ny,nx=grid
    if min(grid)<1 or h%ny or w%nx or nx*ny>1_048_576:
        raise ValueError('--grid NY NX 必须整除图像高宽，且不超过 1048576 个单元')
    fractions=mask.reshape(z,ny,h//ny,nx,w//nx).mean(axis=(0,2,4))
    if abs(float(fractions.mean()-mask.mean()))>1e-12:
        raise ValueError('面积平均检查失败')
    metadata={**meta,'status':'review_required','shape_zyx':[z,h,w],'spacing_xyz_um':spacing,
              'grid_yx':grid,'row_zero':'top','aggregation':'mean over z and rectangular XY blocks',
              'fraction':float(mask.mean()),'dx_block_um':w*spacing[0]/nx,'dy_block_um':h*spacing[1]/ny}
    dest=Path(out)
    dest.mkdir(parents=True,exist_ok=False)
    np.savez_compressed(dest/'mask.npz',void=mask)
    np.savetxt(dest/'fraction.csv',fractions,delimiter=',',fmt='%.15g')
    Image.fromarray(mask[z//2].astype(np.uint8)*255).save(dest/'preview.png')
    metadata['mask_sha256']=fingerprint(dest/'mask.npz')
    metadata['csv_sha256']=fingerprint(dest/'fraction.csv')
    (dest/'meta.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2,allow_nan=False),'utf-8')
    return {'out':str(dest),'fraction':metadata['fraction'],'status':'review_required','shape_zyx':[z,h,w]}


def pore_distribution(shape, px_um, diameters, weights, phi, seed):
    """Boolean model of overlapping disks or balls sampled by pore count, periodic box."""
    z,h,w=shape
    if min(shape)<1 or z*h*w>VOXELS or not 0 < phi < 1:
        raise ValueError('尺寸越界或孔隙率不在 (0,1)')
    d=np.asarray(diameters,dtype=float)
    prob=np.asarray(weights,dtype=float)
    r=d/(2*pos(px_um))
    box=np.asarray(shape if z>1 else shape[1:])
    if (len(r)!=len(prob) or not np.isfinite(r).all() or not np.isfinite(prob).all()
        or not 1<=len(r)<=100 or r.min()<1 or r.max()*2>=box.min() or r.max()>(32 if z>1 else 256)
        or prob.min()<0 or not np.isclose(prob.sum(),1,rtol=0,atol=1e-8)):
        raise ValueError('直径与数目权重需等长。权重和为 1，直径至少 2 像素且小于最短边，请确认分辨率')
    mask=np.zeros(tuple(box),dtype=bool)
    rng=np.random.default_rng(seed)
    n=0
    seen=np.zeros(len(r),dtype=int)
    pool={}
    # Stop on the first crossing without altering the shape of the final pore.
    for i in range(250000):
        k=int(rng.choice(len(r),p=prob/prob.sum()))
        seen[k]+=1
        if k not in pool:
            rad=int(np.floor(r[k]))
            ax=np.arange(-rad,rad+1)
            dist2=sum(a*a for a in np.ix_(*([ax]*len(box))))
            pool[k]=np.argwhere(dist2<=r[k]**2)-rad
            if sum(arr.nbytes for arr in pool.values())>96*1024**2:
                raise ValueError('离散孔径集合占用过大，请合并近邻孔径')
        coords=tuple(((pool[k]+rng.integers(0,box))%box).T)
        n+=int((~mask[coords]).sum())
        mask[coords]=True
        if n>=phi*mask.size:
            break
    else:
        raise ValueError('达到孔数上限，未获得目标孔隙率')
    if n==mask.size:
        raise ValueError('已无固相，请调整离散分辨率或目标孔隙率')
    return mask.reshape(shape),[px_um,px_um,px_um if z>1 else None],{
        'kind':'virtual','requested_fraction':phi,'diameters_um':d.tolist(),
        'number_weights':prob.tolist(),'sampled_counts':seen.tolist(),
        'algorithm':'periodic overlapping spheres/disks; first crossing','seed':seed}


def check_map(path, width_um, thickness_um, edge, reviewer=None, out=None):
    """Validate metadata and orientation, requiring human review before sending values downstream."""
    root=Path(path)
    meta=json.loads((root/'meta.json').read_text('utf-8'))
    f=root/'fraction.csv'
    if (f.stat().st_size>32*1024**2 or meta['row_zero']!='top'
        or meta['csv_sha256']!=fingerprint(f) or edge not in ('top','bottom')):
        raise ValueError('映射文件、校验值或行方向不一致')
    q=np.loadtxt(f,delimiter=',',ndmin=2)
    if (list(q.shape)!=meta['grid_yx'] or min(q.shape)<2 or not np.isfinite(q).all()
            or q.min()<=0 or q.max()>=1):
        raise ValueError('局部孔隙率必须在开区间 (0,1)，请重新选取有物理依据的代表体积。不得人为截断')
    if abs(float(q.mean())-meta['fraction'])>1e-10:
        raise ValueError('孔隙率均值校验失败')
    width=q.shape[1]*meta['dx_block_um']
    height=q.shape[0]*meta['dy_block_um']
    if (not np.isclose(width,pos(width_um),rtol=1e-6,atol=0)
            or not np.isclose(height,pos(thickness_um),rtol=1e-6,atol=0)):
        raise ValueError(f'物理尺寸不匹配。图像宽度 {width:g} µm、厚度 {height:g} µm，请人工复核，禁止拉伸')
    report={'source_csv_sha256':meta['csv_sha256'],'width_um':width,'thickness_um':height,
            'mean':float(q.mean()),'min':float(q.min()),'max':float(q.max()),'source_reservoir_edge':edge,
            'grid_yx':list(q.shape),'kind':meta['kind'],'status':'review_required'}
    if out is not None:
        if not reviewer or not reviewer.strip():
            raise ValueError('缺少复核人')
        target=Path(out)
        target.mkdir(parents=True,exist_ok=False)
        dst=target/'porosity.csv'
        np.savetxt(dst,q if edge=='top' else q[::-1],delimiter=',',fmt='%.15g')
        report.update(status='human_confirmed',reviewer=reviewer,output_row_zero='reservoir',
                      output_sha256=fingerprint(dst))
        (target/'review.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),'utf-8')
    return report
