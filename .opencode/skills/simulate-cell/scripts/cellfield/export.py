"""Reproducible, self-contained files. No third-party web requests."""
from pathlib import Path
import csv, platform, io, zipfile, re, hashlib, importlib.metadata
import numpy as np
from xml.sax.saxutils import quoteattr
from .engine import ROOT,dumps,normal,catalog

FORMATS=('html','png','svg','pdf','csv','xlsx','vtk','vtu','gif','mp4','report','pptx','source')
def write(f,obj):
    Path(f).write_text(dumps(obj,indent=2),encoding='utf-8')
def filehash(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def mark(r):
    return ('示例工况' if r['mode']=='demo' else '工程输入')+' · '+('模型自检通过' if all(r['checks'].values()) else '有检查未通过，禁止定量采用')+' · 未经实测验证'
def caption(r):
    return mark(r)+'  /  '+r['digest'][:10]
def viewer(payload=None):
    text=(ROOT/'assets/web/index.html').read_text('utf-8')
    data='null' if payload is None else dumps(payload).replace('<','\\u003c').replace('>','\\u003e').replace('&','\\u0026')
    return text.replace('/*EMBED*/null',data)
def tables(r):
    yield 'metrics', ['指标','数值'],list(r['metrics'].items())
    yield 'checks', ['自检','通过'],list(r['checks'].items())
    for name in ('series','history','residuals'):
        tab=r.get(name)
        if tab:
            if name=='residuals': yield name,['残差','数值'],list(tab.items())
            else:yield name,list(tab),list(zip(*tab.values()))
    if r.get('fields'):
        x,y=np.meshgrid(r['x'],r['y'])
        columns={r['xlabel']:x,r['ylabel']:y}
        if 'physical_y' in r:columns['物理坐标 y (µm)']=r['physical_y']
        yield 'fields',[*columns,*r['fields']],zip(*(np.ravel(a) for a in [*columns.values(),*r['fields'].values()]))
    if 'geometry' in r:
        geom=r['geometry']
        yield 'boundary',['时间 (s)','横向 x (µm)','金属界面 y (µm)'],((t,x,v) for t,frame in zip(geom['times_s'],geom['node_y_um']) for x,v in zip(geom['x_um'],frame[0]))
    if r.get('volume'):
        vol=r['volume'];z,y,x=np.meshgrid(vol['z'],r['y'],r['x'],indexing='ij')
        yield 'volume',[r['xlabel'],r['ylabel'],vol['zlabel'],*vol['fields']],zip(*(np.ravel(a) for a in [x,y,z,*vol['fields'].values()]))
def sheet_outputs(root,r,formats):
    if 'xlsx' in formats:
        import openpyxl
        wb=openpyxl.Workbook(write_only=True)
        wb.create_sheet('说明').append([r['title'],caption(r),r['scope']])
    for name,col,rows in tables(r):
        if 'xlsx' in formats:
            ws=wb.create_sheet(name)
            ws.append(col)
        f=None
        try:
            if 'csv' in formats:
                f=(root/(name+'.csv')).open('w',encoding='utf-8-sig',newline='')
                w=csv.writer(f); w.writerow(col)
            for row in rows:
                if f:w.writerow(row)
                if 'xlsx' in formats:ws.append([float(a) if isinstance(a,np.number) else a for a in row])
        finally:
            if f:f.close()
    if 'xlsx' in formats:wb.save(root/'data.xlsx')
def meshes(root,r,formats):
    # Point-based VTK dataset at actual sample locations. Quads or hexahedra between samples.
    vol=r.get('volume'); x,y=r['x'],r['y']
    z=vol['z'] if vol else [0.]
    Z,Y,X=np.meshgrid(z,y,x,indexing='ij')
    if "physical_y" in r:Y=np.asarray(r["physical_y"])[None,:,:]
    xyz=np.column_stack([X.ravel(),Y.ravel(),Z.ravel()])
    data=vol['fields'] if vol else r['fields']
    names={f'field_{i}':s for i,s in enumerate(data)}
    write(root/'field_units.json',{'axes':[r['xlabel'],'物理坐标 y (µm)' if 'physical_y' in r else r['ylabel'],vol['zlabel'] if vol else '0'],**names})
    if 'vtk' in formats:
        with (root/'field.vtk').open('w',encoding='ascii') as f:
            f.write('# vtk DataFile Version 3.0\nCellField - sample centers, units in field_units.json\nASCII\nDATASET STRUCTURED_GRID\n')
            f.write(f'DIMENSIONS {len(x)} {len(y)} {len(z)}\nPOINTS {len(xyz)} double\n')
            np.savetxt(f,xyz,fmt='%.15g')
            f.write(f'POINT_DATA {len(xyz)}\n')
            for key,lab in names.items():
                f.write(f'SCALARS {key} double 1\nLOOKUP_TABLE default\n')
                np.savetxt(f,np.ravel(data[lab]),fmt='%.15g')
    if 'vtu' in formats:
        i=np.arange(len(xyz)).reshape(X.shape)[:(-1 if vol else 1),:-1,:-1].ravel()
        q=np.array([i,i+1,i+len(x)+1,i+len(x)]).T
        if vol:q=np.hstack((q,q+len(x)*len(y)))
        with (root/'field.vtu').open('w',encoding='utf-8') as f:
            f.write(f'<?xml version="1.0"?><VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian"><UnstructuredGrid><Piece NumberOfPoints="{len(xyz)}" NumberOfCells="{len(q)}"><Points>')
            def item(a,name='',typ='Float64',n=1):
                f.write(f'<DataArray type="{typ}" Name={quoteattr(name)} NumberOfComponents="{n}" format="ascii">\n')
                np.savetxt(f,a,fmt='%.15g' if typ=='Float64' else '%d')
                f.write('</DataArray>')
            item(xyz,'Points',n=3)
            f.write('</Points><Cells>')
            item(q,'connectivity','Int64');item(np.arange(1,len(q)+1)*q.shape[1],'offsets','Int64')
            item(np.full(len(q),12 if vol else 9),'types','UInt8')
            f.write('</Cells><PointData>')
            for name,a in data.items():item(np.ravel(a),name)
            f.write('</PointData></Piece></UnstructuredGrid></VTKFile>')
def graphics():
    import matplotlib as mpl
    mpl.use('Agg')
    from matplotlib import font_manager as fm
    available={i.name for i in fm.fontManager.ttflist}
    fonts=[i for i in ['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','SimHei','WenQuanYi Zen Hei','Source Han Sans SC','SimSun','PingFang SC'] if i in available]
    mpl.rcParams.update({'font.family':fonts+['DejaVu Sans'],'axes.unicode_minus':False,'svg.fonttype':'none',
        'pdf.fonttype':42,'axes.edgecolor':'#ccd9dc','text.color':'#143145','axes.labelcolor':'#345466',
        'xtick.color':'#436073','ytick.color':'#436073','axes.spines.right':False,'axes.spines.top':False})
    import matplotlib.pyplot as plt
    return plt
def show_map(ax,r,data,**kwargs):
    xx=r.get('xedges',r['x']); yy=r.get('yedges',r['y'])
    im=ax.pcolormesh(xx,yy,data,shading='auto',cmap='viridis',**kwargs)
    ax.set_xlabel(r['xlabel']);ax.set_ylabel(r['ylabel'])
    return im
def draw(r):
    plt=graphics()
    fig=plt.figure(figsize=(13,6.6),dpi=125)
    fig.text(.055,.907,r['title'],fontsize=21,weight='bold')
    fig.text(.055,.847,caption(r),fontsize=11,color='#516a7b')
    fig.text(.945,.916,'CELLFIELD    /    01',ha='right',color='#087e7e',fontsize=11,weight='bold')
    a=fig.add_axes([.09,.20,.38,.515]);b=fig.add_axes([.59,.20,.36,.515])
    names=list(r['series'])
    def curve(ax,i,j):
        x,y=names[i],names[j]
        ax.plot(r['series'][x],r['series'][y],color='#087e7e',lw=2.3)
        ax.set_xlabel(x);ax.set_ylabel(y);ax.set_title(y,loc='left',pad=14,weight='bold')
        ax.grid(True,alpha=.17)
        ax.ticklabel_format(useOffset=False)
        if r['model']=='eis' and i==0:ax.set_xscale('log')
    if r.get('fields'):
        name=next(iter(r['fields']));im=show_map(a,r,r['fields'][name])
        a.set_title(name,loc='left',pad=14,weight='bold')
        fig.colorbar(im,ax=a,pad=.03,aspect=24)
        curve(b,0,1)
    else:
        curve(a,1,2);curve(b,0,3 if r['model']=='eis' else 2)
    fig.text(.055,.047,r['limits'][0][:72],fontsize=10,color='#536979')
    return fig

def movie(root,r,formats):
    from PIL import Image
    plt=graphics()
    f=r['frames']; v=np.asarray(f['values'])
    fig=plt.figure(figsize=(8,5),dpi=100)
    ax=fig.add_axes([.11,.16,.85,.66])
    im=show_map(ax,r,v[0],vmin=v.min(),vmax=v.max())
    fig.colorbar(im,ax=ax);fig.text(.1,.035,caption(r),fontsize=9)
    frames=[]
    for a,t in zip(v,f['times']):
        im.set_array(a.ravel())
        ax.set_title(f['label']+f'    ·    {t:.4g} '+f.get('unit','s'),loc='left',pad=12)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy()))
    plt.close(fig)
    if 'gif' in formats:frames[0].save(root/'evolution.gif',save_all=True,append_images=frames[1:],duration=167,loop=0)
    if 'mp4' in formats:
        import av
        with av.open(str(root/'evolution.mp4'),'w') as stream:
            out=stream.add_stream('mpeg4',rate=6)
            out.width,out.height=frames[0].size
            out.pix_fmt='yuv420p';out.bit_rate=2500000
            for img in frames:
                for packet in out.encode(av.VideoFrame.from_image(img)):stream.mux(packet)
            for packet in out.encode():stream.mux(packet)
def slides(root,r,fig):
    from pptx import Presentation
    from pptx.util import Inches,Pt
    from pptx.dml.color import RGBColor
    deck=Presentation();deck.slide_width=Inches(13.333);deck.slide_height=Inches(7.5)
    def txt(slide,x,y,w,h,t,size=16,color='163346',bold=False):
        box=slide.shapes.add_textbox(Inches(x),Inches(y),Inches(w),Inches(h))
        box.text_frame.word_wrap=True;p=box.text_frame.paragraphs[0]
        run=p.add_run();run.text=t;run.font.size=Pt(size);run.font.name='Microsoft YaHei'
        run.font.bold=bold;run.font.color.rgb=RGBColor.from_string(color)
    slide=deck.slides.add_slide(deck.slide_layouts[6])
    png=io.BytesIO();fig.savefig(png,format='png',dpi=180);png.seek(0)
    slide.shapes.add_picture(png,Inches(.15),Inches(.16),width=Inches(13))
    txt(slide,.75,6.92,12,.36,'01    /    '+r['scope'][:68],12,'08766F')
    slide=deck.slides.add_slide(deck.slide_layouts[6])
    txt(slide,.65,.36,12,.6,'计算指标与适用范围',27,bold=True)
    txt(slide,.65,1.12,12,.45,caption(r),14,'08766F')
    for i,(k,v) in enumerate(list(r['metrics'].items())[:8]):
        txt(slide,.65,1.85+i*.5,4.2,.43,k,14);txt(slide,4.9,1.85+i*.5,1.8,.43,f'{v:.6g}',15,'08766F',True)
    failures='、'.join(k for k,a in r['checks'].items() if not a)
    txt(slide,7,1.85,5.6,1.25,('未通过  '+failures)[:66] if failures else f'本次通过 {len(r["checks"])} 项模型自检',16,'9C552E' if failures else '08766F',True)
    txt(slide,7,3.2,5.6,3.6,'\n\n'.join(r['limits'])[:168],14)
    txt(slide,.65,6.88,12,.32,'02    /    复算时请同时使用工程输入与对应的求解器版本。',12,'08766F')
    deck.save(root/'brief.pptx')
def export(root,c,r,formats):
    root=Path(root)
    if set(formats)-set(FORMATS):raise ValueError('不支持的格式')
    root.mkdir(exist_ok=False,parents=True)
    write(root/'project.json',c)
    r['status']=mark(r);r['skipped']=[]
    if 'csv' in formats or 'xlsx' in formats:sheet_outputs(root,r,formats)
    if {'vtk','vtu'}&set(formats):
        if r.get('fields'):meshes(root,r,formats)
        else:r['skipped'].append('没有空间网格，跳过 VTK/VTU')
    if {'png','pdf','svg','pptx'}&set(formats):
        fig=draw(r)
        for ext in ('png','svg','pdf'):
            if ext in formats:fig.savefig(root/('summary.'+ext),dpi=180)
        if 'pptx' in formats:slides(root,r,fig)
        graphics().close(fig)
    if {'gif','mp4'}&set(formats):
        if 'frames' in r:movie(root,r,formats)
        else:r['skipped'].append('没有时序场，跳过动画')
    if 'report' in formats:
        lines=['# '+r['title'],'',caption(r),'',r['scope'],'','## 计算结果','',*(f'- {k}　{v:.7g}' for k,v in r['metrics'].items()),'','## 本次检查','',
          *(f'- {"通过" if v else "待复核"}　{k}' for k,v in r['checks'].items()),'','## 适用边界','',*('- '+s for s in r['limits']),'',
          '输入、计算明细与再现条件分别见 project.json、result.json、manifest.json。']
        if r.get("assessment"):
            lines.extend(["","## 计算前适用性复核","",r["assessment"]["markdown"]])
        (root/'report.md').write_text('\n'.join(lines)+'\n','utf-8')
    files=[f for f in (ROOT/'scripts').rglob('*.py') if '__pycache__' not in f.parts]
    if 'source' in formats:
        with zipfile.ZipFile(root/'source.zip','w',zipfile.ZIP_DEFLATED) as z:
            for f in files+[ROOT/'assets/web/index.html',ROOT/'assets/bridge/public.csv',ROOT/'assets/bridge/materials.example.json',ROOT/'references/electrochemistry.md',ROOT/'references/selection.md']+[ROOT/'assets/calibration'/a for a in ['separator_design.json', 'observed.csv', 'gitt.json', 'jansen.json', 'prediction.csv', 'eis_holdout.csv', 'thermal.json', 'compare.json', 'eis.json', 'discharge.json', 'design.json', 'profile.json', 'eis.csv', 'reference.csv']]+[ROOT/'requirements.txt']:
                if f.exists() and not f.is_symlink():z.write(f,f.relative_to(ROOT).as_posix())
    (root/'result.json').write_text(dumps(r),'utf-8')
    if 'html' in formats:(root/'viewer.html').write_text(viewer({'config':c,'result':r,'models':{c['model']:catalog()[c['model']]}}),'utf-8')
    libs={}
    for m in ['numpy','scipy','matplotlib','openpyxl','pillow','av','python-pptx','pybamm']:
        try:libs[m]=importlib.metadata.version(m)
        except importlib.metadata.PackageNotFoundError:pass
    write(root/'manifest.json',{'version':r['version'],'id':r['digest'],'mode':r['mode'],'python':platform.python_version(),'dependencies':libs,
        'sources':{f.relative_to(ROOT).as_posix():filehash(f) for f in files},'artifacts':{f.name:filehash(f) for f in root.iterdir() if f.is_file()}})
    return sorted(f.name for f in root.iterdir())

