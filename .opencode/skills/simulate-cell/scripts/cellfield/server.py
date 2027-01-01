"""Local single-project adapter. Publish only behind an access-controlled gateway."""
import json, os, sys, tempfile, subprocess, threading, secrets, mimetypes, re, webbrowser
from pathlib import Path
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from urllib.parse import urlsplit
from .engine import ROOT,catalog,digest,validate,dumps,normal
from .export import FORMATS,viewer

def execute(c,formats,refine,folder):
    with tempfile.TemporaryDirectory() as td:
        cfg=Path(td)/'input.json';cfg.write_text(dumps(c),'utf-8')
        args=[sys.executable,str(ROOT/'scripts/sim.py'),'solve',str(cfg),'--out',str(folder),'--formats',','.join(formats)]
        if refine:args.append('--refine')
        result=subprocess.run(args,capture_output=True,encoding='utf-8',errors='replace',timeout=300)
        if result.returncode not in (0,3):
            try:msg=json.loads(result.stderr.strip().splitlines()[-1]).get('reason','计算中断')
            except Exception:msg='任务中断，请在后端检查参数或依赖。'
            raise ValueError(msg)
        return (folder/'result.json').read_text('utf-8'),json.loads(result.stdout)['files']
def serve(port,root,launch=False):
    key=os.environ.get('CELLFIELD_WEB_KEY','')
    root.mkdir(exist_ok=True,parents=True)
    slots=threading.BoundedSemaphore(2)
    class Handler(BaseHTTPRequestHandler):
        def log_message(self,format,*args):pass
        def send(self,status,data,mime='application/json; charset=utf-8',dl=None):
            data=data if isinstance(data,bytes) else (data if isinstance(data,str) else dumps(data)).encode('utf-8')
            self.send_response(status);self.send_header('Content-Type',mime)
            self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store')
            self.send_header('X-Content-Type-Options','nosniff')
            self.send_header('Content-Security-Policy',"default-src 'self'; style-src 'self' 'unsafe-inline'; script-src 'self' 'unsafe-inline'; img-src 'self' data:; object-src 'none'; base-uri 'none'; frame-ancestors 'self'")
            if dl:self.send_header('Content-Disposition','attachment; filename="'+dl+'"')
            self.end_headers();self.wfile.write(data)
        def allowed(self,path):
            host=self.headers.get('Host','')
            if host not in (f'127.0.0.1:{port}',f'localhost:{port}'):
                self.send(403,{'error':'Host'});return False
            if self.headers.get('Origin') not in (None,'http://'+host) and not key:
                self.send(403,{'error':'Origin'});return False
            if key and path!='/' and not secrets.compare_digest(self.headers.get('X-CellField-Key','').encode(),key.encode()):
                self.send(401,{'error':'需要网关凭据'});return False
            return True
        def do_GET(self):
            path=urlsplit(self.path).path
            if not self.allowed(path):return
            if path=='/':return self.send(200,viewer(),'text/html; charset=utf-8')
            if path=='/api/v1/assess/examples':
                from .screen import cases
                return self.send(200,cases())
            if path=='/api/v1/models':return self.send(200,{'models':catalog(),'formats':list(FORMATS)})
            m=re.fullmatch(r'/api/v1/files/([0-9a-f]{32})/([a-z0-9_]+\.[a-z0-9]+)',path)
            if m:
                f=root/m[1]/m[2]
                if f.is_file() and f.resolve().parent==root/m[1] and not f.is_symlink():
                    return self.send(200,f.read_bytes(),mimetypes.guess_type(f.name)[0] or 'application/octet-stream',f.name)
            self.send(404,{'error':'未找到'})
        def do_POST(self):
            path=urlsplit(self.path).path
            if not self.allowed(path):return
            try:
                if path not in ('/api/v1/check','/api/v1/solve','/api/v1/chat','/api/v1/assess'):return self.send(404,{'error':'未找到'})
                if self.headers.get_content_type()!='application/json':return self.send(415,{'error':'需要 application/json'})
                size=int(self.headers.get('Content-Length',0))
                if not 0<size<=6_000_000:return self.send(413,{'error':'输入大小无效'})
                def unique(pairs):
                    if len(dict(pairs))!=len(pairs):raise ValueError('重复 JSON 字段')
                    return dict(pairs)
                body=normal(json.loads(self.rfile.read(size),object_pairs_hook=unique))
                if not isinstance(body,dict):
                    raise ValueError("需要 JSON 对象")
                if path.endswith("/assess") or (path.endswith("/chat") and "assessment" in body):
                    from .regimes import assess
                    if not isinstance(body,dict) or set(body)!={"assessment"}:
                        raise ValueError("请单独传入 assessment，不得同时提交求解或审批。")
                    return self.send(200,assess(body["assessment"]))
                c=body['config']; errors=validate(c)
                if path.endswith('/chat'):
                    from .chat import packet,missing
                    if errors:return self.send(200,missing(c))
                    if c.get('mode')=='demo' and body.get('explicit_demo') is not True:
                        return self.send(422,{'error':'仅明确要求示例时，传 explicit_demo=true。'})
                extra={}
                if path.endswith('check') and c.get("model")=="wetting" and c.get("mode")=="study" and not validate(c,False):
                    from .screen import wetting_review
                    extra["assessment"]=wetting_review(c["params"],c["wetting_context"])
                if errors or path.endswith('check'):
                    return self.send(200 if path.endswith('check') else 422,{'status':'needs_input' if errors else 'ready',
                        'questions':errors,'approval_needed':bool(errors and not validate(c,False)),'digest':digest(c),**extra})
                formats=body.get('formats',['csv','png','report','html'])
                if not isinstance(formats,list) or set(formats)-set(FORMATS):raise ValueError('格式不支持')
                if not slots.acquire(False):return self.send(429,{'error':'任务繁忙，请稍后重试'})
                try:
                    job=secrets.token_hex(16)
                    raw,files=execute(c,formats,body.get('refine') is True,root/job)
                    if path.endswith('/chat'):return self.send(200,packet(json.loads(raw),files,job))
                    self.send(200,'{"job":"'+job+'","files":'+dumps(files)+',"result":'+raw+'}')
                finally:slots.release()
            except subprocess.TimeoutExpired:self.send(408,{'error':'达到 300 秒上限，转至 CLI 核查。'})
            except (ValueError,TypeError,KeyError,AttributeError,RecursionError,ArithmeticError) as err:self.send(422,{'error':str(err)[:400]})
            except OSError:self.send(500,{'error':'文件读写失败'})
    with ThreadingHTTPServer(('127.0.0.1',port),Handler) as server:
        url=f'http://127.0.0.1:{port}/';print(url,flush=True)
        if launch and not key:webbrowser.open(url)
        try:server.serve_forever()
        except KeyboardInterrupt:return 0

