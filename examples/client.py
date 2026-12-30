"""Loopback smoke test. Never submits private data, never auto-approves study inputs."""
import os,json,urllib.request
URL='http://127.0.0.1:8765/api/v1/'
def api(endpoint,body=None):
    data=None if body is None else json.dumps(body,ensure_ascii=False).encode()
    headers={'Content-Type':'application/json'}
    if os.getenv('CELLFIELD_WEB_KEY'):headers['X-CellField-Key']=os.getenv('CELLFIELD_WEB_KEY')
    req=urllib.request.Request(URL+endpoint,headers=headers,data=data)
    with urllib.request.build_opener(urllib.request.ProxyHandler({})).open(req,timeout=320) as h:return json.load(h)
spec=api('models')['models']['separator']['params']
conf={'model':'separator','mode':'demo','params':{k:v[2] for k,v in spec.items()},'units':{k:v[1] for k,v in spec.items()}}
assert api('check',{'config':conf})['status']=='ready'
assert api('check',{'config':dict(conf,mode='study')})['status']=='needs_input'
data=api('solve',{'config':conf,'refine':True,'formats':['html','png','csv']})
assert all(data['result']['checks'].values())
print(data['job'],data['result']['metrics'])
for name in data['files']:print(URL+'files/'+data['job']+'/'+name)
