"""Read-only input adapters and append-only material review log. No solver defaults."""
from __future__ import annotations

import csv
from contextlib import closing
from datetime import datetime, timezone
from hashlib import sha256
import io
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import ssl
import urllib.parse as url
import urllib.request as request
import zipfile

COLUMNS = ('material', 'property', 'value', 'unit', 'conditions', 'source')
LIMIT = 8 * 1024**2
MAX_ROWS = 10000


def text(x, field):
    if not isinstance(x, str) or not x.strip() or len(x) > 1024:
        raise ValueError(f'请补充有效文本 {field}（1–1024 字符）')
    if any(ord(c) < 32 for c in x):
        raise ValueError(f'{field} 含控制字符')
    return x.strip()


def record(r):
    if not isinstance(r, dict) or set(r) != set(COLUMNS):
        raise ValueError('仅允许六列，缺失参数请询问用户。' + ','.join(COLUMNS))
    clean = {k: text(r[k], k) for k in COLUMNS if k != 'value'}
    v = r['value']
    if isinstance(v, bool) or not isinstance(v, (int, float, str)):
        raise ValueError('value 必须是有限数值')
    v = float(v)
    if not math.isfinite(v):
        raise ValueError('value 必须是有限数值')
    clean['value'] = v
    return clean


def _unique(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError('JSON 出现重复字段')
    return result


def _table(rows):
    header = next(rows, ())
    if len(header) != len(COLUMNS) or set(header) != set(COLUMNS):
        raise ValueError('表头必须为 ' + ','.join(COLUMNS))
    for row in rows:
        if not row or all(v is None or v == '' for v in row):
            continue
        if len(row) != len(header):
            raise ValueError('行宽与表头不一致')
        yield dict(zip(header, row))


def rows_from_file(path, sheet=None):
    f = Path(path)
    if f.stat().st_size > LIMIT:
        raise ValueError('文件过大，请按材料拆分到 8 MiB 以内')
    b = f.read_bytes()
    ext = f.suffix.lower()
    if ext == '.csv':
        rows = list(_table(csv.reader(io.StringIO(b.decode('utf-8-sig')))))
    elif ext == '.json':
        rows = json.loads(b.decode('utf-8-sig'), object_pairs_hook=_unique)
        if isinstance(rows, dict):
            rows = [rows]
    elif ext == '.xlsx':
        import openpyxl
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if sum(i.file_size for i in z.infolist()) > 64 * 1024**2:
                raise ValueError('工作簿解压体积过大')
        wb = openpyxl.load_workbook(io.BytesIO(b), read_only=True, data_only=False, keep_links=False)
        try:
            if not sheet and len(wb.sheetnames) != 1:
                raise ValueError('多页工作簿必须指定 --sheet')
            ws = wb[sheet or wb.sheetnames[0]]
            if (ws.max_row or 0) > MAX_ROWS+1 or (ws.max_column or 0) > len(COLUMNS):
                raise ValueError('工作表范围过大或列过多，请只保留材料表')
            def values():
                for cells in ws.iter_rows():
                    if any(c.data_type in ('f', 'e') for c in cells):
                        raise ValueError('请人工复核公式与错误值，另存纯数值表')
                    yield [c.value for c in cells]
            rows = list(_table(values()))
        finally:
            wb.close()
    else:
        raise ValueError('仅支持 JSON、UTF-8 CSV 或 XLSX')
    if not isinstance(rows, list) or not 1 <= len(rows) <= MAX_ROWS:
        raise ValueError('需提供 1–10000 条材料记录')
    return [record(r) for r in rows], f.name + '@' + sha256(b).hexdigest()


def _now():
    return datetime.now(timezone.utc).isoformat()


def registry(db, mode, *, rows=None, origin=None, ids=None, reviewer=None, unit=None):
    """No implicit latest or writeback. Release one approved exact ID only."""
    new = mode == 'stage'
    if not new and not Path(db).is_file():
        raise ValueError('请先建立本地材料库')
    with closing(sqlite3.connect(db)) as con:
        con.row_factory = sqlite3.Row
        con.execute('PRAGMA trusted_schema = OFF')
        con.execute('PRAGMA foreign_keys = ON')
        with con:
            if new:
                if not rows or len(rows) > MAX_ROWS:
                    raise ValueError('需提供 1–10000 条记录')
                con.execute('''CREATE TABLE IF NOT EXISTS materials (
                    id INTEGER PRIMARY KEY AUTOINCREMENT, material TEXT NOT NULL,
                    property TEXT NOT NULL, revision INTEGER NOT NULL,
                    value REAL NOT NULL, unit TEXT NOT NULL, conditions TEXT NOT NULL,
                    source TEXT NOT NULL, origin TEXT NOT NULL, created TEXT NOT NULL,
                    UNIQUE(material,property,revision))''')
                con.execute('''CREATE TABLE IF NOT EXISTS reviews (
                    id INTEGER PRIMARY KEY REFERENCES materials(id),
                    status TEXT NOT NULL, reviewer TEXT NOT NULL, reviewed TEXT NOT NULL)''')
                con.execute('BEGIN IMMEDIATE')
                ids = []
                for r in map(record, rows):
                    rev = con.execute('SELECT COALESCE(MAX(revision),0)+1 FROM materials WHERE material=? AND property=?',
                                      (r['material'], r['property'])).fetchone()[0]
                    cid = con.execute('''INSERT INTO materials
                        (material,property,revision,value,unit,conditions,source,origin,created)
                        VALUES (:material,:property,:revision,:value,:unit,:conditions,:source,:origin,:created)''',
                        dict(r, revision=rev, origin=text(origin, 'origin'), created=_now())).lastrowid
                    ids.append(cid)
                return {'status': 'pending', 'ids': ids}
            if mode in ('approve', 'reject'):
                if not ids:
                    raise ValueError('缺少记录 id')
                reviewer = text(reviewer, 'reviewer')
                for i in ids:
                    con.execute('INSERT INTO reviews(id,status,reviewer,reviewed) VALUES(?,?,?,?)',
                                (i, mode, reviewer, _now()))
                return {'status': mode, 'ids': ids}
            sql = ('SELECT m.*,coalesce(r.status,\'pending\') as status,r.reviewer,r.reviewed '
                   'FROM materials m LEFT JOIN reviews r USING(id) ')
            if mode == 'list':
                return [dict(r) for r in con.execute(sql + 'ORDER BY m.id')]
            if mode != 'get' or not ids or len(ids) != 1:
                raise ValueError('需要单条已批准材料编号')
            r = con.execute(sql + 'WHERE m.id=?', ids).fetchone()
            if r is None or r['status'] != 'approve':
                raise ValueError('未批准此版本，请向工程师核实')
            if unit != r['unit']:
                raise ValueError('单位不匹配。须人工复核单位并登记新版本')
            return dict(r)


class _NoRedirect(request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError('材料数据接口禁止重定向')


def materials(config, sample):
    """An administrator fixes endpoint and mapping outside model prompts."""
    cfg = json.loads(Path(config).read_text('utf-8-sig'), object_pairs_hook=_unique)
    endpoint = cfg['endpoint']
    u = url.urlsplit(endpoint)
    allowed = {x.strip().lower() for x in os.environ.get('CELLFIELD_MATERIALS_ALLOWED', '').split(',') if x.strip()}
    if (u.scheme != 'https' or not u.hostname or not u.path.startswith('/') or u.username is not None
            or u.password is not None or u.query or u.fragment or '\\' in endpoint
            or re.search(r'[\x00-\x20]', endpoint) or not re.fullmatch(r'[A-Za-z0-9.-]+', u.hostname)
            or f'{u.hostname.lower()}:{u.port or 443}' not in allowed or u.port == 0):
        raise ValueError('需 IT 预设白名单 host:port 及固定 HTTPS 只读路径')
    fields = cfg['columns']
    if set(fields) != set(COLUMNS) or len(set(fields.values())) != len(COLUMNS):
        raise ValueError('材料数据服务的六列映射必须一一对应')
    token = text(os.environ.get('CELLFIELD_MATERIALS_TOKEN'), 'CELLFIELD_MATERIALS_TOKEN')
    sample = text(sample, 'sample')
    query = url.urlencode({text(cfg['query_key'], 'query_key'): sample})
    req = request.Request(endpoint + '?' + query, method='GET',
                          headers={'Accept': 'application/json', 'Authorization': 'Bearer ' + token})
    try:
        # Disable implicit proxying and redirects. Verify TLS with the configured trust store.
        ctx = ssl.create_default_context(cafile=os.environ.get('CELLFIELD_MATERIALS_CA') or None)
        op = request.build_opener(request.ProxyHandler({}), _NoRedirect(), request.HTTPSHandler(context=ctx))
        with op.open(req, timeout=15) as response:
            if response.status != 200:
                raise ValueError('材料数据服务 HTTP 错误')
            raw = response.read(LIMIT+1)
    except Exception:
        raise ValueError('材料数据服务的只读请求失败。请在内网检查授权、证书与接口，禁止在对话中填写密钥') from None
    if len(raw) > LIMIT:
        raise ValueError('请缩小查询范围')
    data = json.loads(raw.decode('utf-8-sig'), object_pairs_hook=_unique)
    for k in cfg['rows_path']:
        data = data[k]
    if not isinstance(data, list) or not 1 <= len(data) <= MAX_ROWS:
        raise ValueError('无记录或结果过多，请核实编号或分页')
    rows = []
    for r in data:
        if r[cfg['sample_field']] != sample:
            raise ValueError('材料数据服务返回的样品编号不一致，已停止')
        rows.append(record({k: r[v] for k, v in fields.items()}))
    return rows, 'materials:' + sample[:200] + '@' + sha256(raw).hexdigest()


# Candidate strings only. Do not silently join split exponents, reinterpret ranges, or infer units.
NUMBER = r'[+\-−]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+\-−]?\d+)?'
UNITS = r'(?:[mµμ]?S\s*(?:/\s*(?:cm|m)|(?:cm|m)[−\-⁻][1¹])|[mµμ]?A\s*/\s*cm[²2]|(?:cm|m)[²2]\s*/\s*s|(?:m|µ|μ|n)?m|mV|V|kPa|MPa|Pa|°C|K|M|%|mol\s*/\s*L|mAh\s*/\s*g|m?Ω)'
CANDIDATE = re.compile(r'(?<![\w.])(' + NUMBER + r')\s*(' + UNITS + r')(?![A-Za-z0-9⁻¹²³/])')


def extract_pdf(path, pages):
    from pypdf import PdfReader
    path = Path(path)
    if path.stat().st_size > 64 * 1024**2:
        raise ValueError('请拆分大 PDF 并指定页码')
    b = path.read_bytes()
    doc = PdfReader(io.BytesIO(b))
    if doc.is_encrypted:
        raise ValueError('仅处理有权限读取的未加密文献')
    if not pages or len(pages)>50 or any(p < 1 or p > len(doc.pages) for p in pages):
        raise ValueError('要求 1–50 个有效 PDF 页码，从 1 起')
    out = {'status': 'candidate_only', 'pdf_sha256': sha256(b).hexdigest(), 'rows': [], 'empty_pages': []}
    for page in pages:
        s = ' '.join((doc.pages[page-1].extract_text() or '').split())
        if not s:
            out['empty_pages'].append(page)
        for hit in CANDIDATE.finditer(s):
            out['rows'].append({'page': page, 'raw': hit.group(), 'context': s[max(0,hit.start()-55):hit.end()+55]})
            if len(out['rows']) >= MAX_ROWS:
                raise ValueError('候选过多，请减少页数')
    return out
