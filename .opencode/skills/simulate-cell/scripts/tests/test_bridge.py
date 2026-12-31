"""Portable bridge tests using only synthetic fixtures or the included public values."""
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from PIL import Image

from cellfield import bridge as b, ingest_geometry as g, ingest_material as m


class Cases(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.db=self.root/'review.sqlite'
        self.rows,self.source=m.rows_from_file(b.ASSETS/'public.csv')

    def test_import_review(self):
        ids=m.registry(self.db,'stage',rows=self.rows,origin=self.source)['ids']
        with self.assertRaises(ValueError):
            m.registry(self.db,'get',ids=ids[:1],unit='1')
        m.registry(self.db,'approve',ids=ids[:1],reviewer='tester')
        m.registry(self.db,'reject',ids=ids[1:2],reviewer='tester')
        self.assertAlmostEqual(m.registry(self.db,'get',ids=ids[:1],unit='1')['value'],0.55)
        with self.assertRaises(ValueError):
            m.registry(self.db,'get',ids=ids[:1],unit='%')
        with self.assertRaises(ValueError):
            m.registry(self.db,'get',ids=ids[1:2],unit='µm')
        m.registry(self.db,'stage',rows=self.rows[:1],origin=self.source)
        history=m.registry(self.db,'list')
        self.assertEqual(history[-1]['revision'],2)
        self.assertEqual(history[-1]['status'],'pending')
        self.assertEqual(history[0]['value'],0.55)
        with self.assertRaises(ValueError):
            m.registry(self.db,'stage',rows=[self.rows[0],dict(self.rows[1],value='nan')],origin=self.source)
        self.assertEqual(len(history),len(m.registry(self.db,'list')))

    def test_json_and_literature(self):
        p=self.root/'data.json'
        p.write_text(json.dumps(self.rows))
        self.assertEqual(m.rows_from_file(p)[0],self.rows)
        p.write_text('{"value":0,"value":1}')
        with self.assertRaises(ValueError):
            m.rows_from_file(p)
        with self.assertRaises(ValueError):
            m.record(dict(self.rows[0],unit=''))
        self.assertAlmostEqual(b.literature_check()['cases']['Celgard 2500']['N_from_tau_over_epsilon'],2.5/0.55)

    @unittest.skipUnless(importlib.util.find_spec('openpyxl'),'xlsx extra')
    def test_spreadsheet(self):
        import openpyxl
        p=self.root/'data.xlsx'
        book=openpyxl.Workbook()
        book.active.append(m.COLUMNS)
        book.active.append([self.rows[0][k] for k in m.COLUMNS])
        book.save(p)
        self.assertEqual(m.rows_from_file(p)[0],self.rows[:1])
        book.active['C2']='=2-1'
        book.save(p)
        with self.assertRaises(ValueError):
            m.rows_from_file(p)

    def test_materials_restrictions_and_fixture(self):
        cfg=b.ASSETS/'materials.example.json'
        keys=json.loads(cfg.read_text())['columns']
        r={v:self.rows[0][k] for k,v in keys.items()}
        r['sample_id']='A42'
        def respond(row):
            fh=io.BytesIO(json.dumps({'data':{'records':[row]}}).encode())
            fh.status=200
            return fh
        with patch.dict(os.environ, {'CELLFIELD_MATERIALS_ALLOWED':'','CELLFIELD_MATERIALS_TOKEN':'test'}), \
             patch.object(m.request,'build_opener') as builder:
            with self.assertRaises(ValueError):
                m.materials(cfg,'A42')
            builder.assert_not_called()
            os.environ['CELLFIELD_MATERIALS_ALLOWED']='materials.example.invalid:443'
            builder.return_value.open.return_value=respond(r)
            self.assertEqual(m.materials(cfg,'A42')[0], self.rows[:1])
            self.assertEqual(builder.return_value.open.call_args[0][0].method,'GET')
            builder.return_value.open.return_value=respond(r)
            with self.assertRaises(ValueError):
                m.materials(cfg,'A43')

    @unittest.skipUnless(importlib.util.find_spec('pypdf'),'pdf extra')
    def test_pdf(self):
        from pypdf import PdfWriter
        from pypdf.generic import DictionaryObject, NameObject, DecodedStreamObject
        pdf=self.root/'field.pdf'
        w=PdfWriter()
        pg=w.add_blank_page(150,150)
        name=NameObject
        font=DictionaryObject({name('/Type'):name('/Font'),name('/Subtype'):name('/Type1'),
                               name('/BaseFont'):name('/Helvetica')})
        pg[name('/Resources')]=DictionaryObject({name('/Font'):DictionaryObject({name('/F1'):font})})
        st=DecodedStreamObject()
        st.set_data(b'BT /F1 10 Tf 12 50 Td (9.25 mS/cm) Tj ET')
        pg[name('/Contents')]=w._add_object(st)
        w.write(str(pdf))
        record=m.extract_pdf(pdf,[1])
        self.assertEqual(record['status'],'candidate_only')
        self.assertEqual(record['rows'][0]['raw'],'9.25 mS/cm')

    def test_virtual(self):
        sample=g.virtual((4,24,64),.25,.4,.34,123)
        self.assertAlmostEqual(sample[0].mean(),.34,delta=.5/sample[0].size)
        self.assertTrue(np.array_equal(sample[0],g.virtual((4,24,64),.25,.4,.34,123)[0]))
        with self.assertRaises(ValueError):
            g.save_geometry(self.root/'bad',(3,3),*sample)
        g.save_geometry(self.root/'good',(8,4),*sample)
        fractions=np.loadtxt(self.root/'good'/'fraction.csv',delimiter=',')
        self.assertEqual(fractions.shape,(8,4))
        self.assertAlmostEqual(fractions.mean(),sample[0].mean())

    def test_map_review(self):
        sample=g.virtual((8,32,128),.25,.25,.45,10)
        source=self.root/'field'
        out=self.root/'reviewed'
        g.save_geometry(source,(4,8),*sample)
        self.assertEqual(g.check_map(source,32,8,'top')['status'],'review_required')
        with self.assertRaises(ValueError):
            g.check_map(source,32,80,'bottom')
        g.check_map(source,32,8,'bottom','tester',out)
        a=np.loadtxt(source/'fraction.csv',delimiter=',')
        self.assertTrue(np.allclose(a[::-1],np.loadtxt(out/'porosity.csv',delimiter=',')))
        (source/'fraction.csv').write_text('0,0')
        with self.assertRaises(ValueError):
            g.check_map(source,32,8,'top')

    def test_pores(self):
        for z in (1,10):
            mask,_,meta=g.pore_distribution([z,40,40],.1,[.2,.4],[.4,.6],.3,1)
            self.assertGreaterEqual(mask.mean(),.3)
            self.assertLess(mask.mean(),.32)
            self.assertGreater(min(meta['sampled_counts']),0)

    def test_stack(self):
        source=self.root/'stack'
        source.mkdir()
        a=np.zeros((8,8),dtype=np.uint16)
        a[:,2:]=40000
        Image.fromarray(a).save(source/'slice2.tiff')
        Image.fromarray(40000-a).save(source/'slice10.tiff')
        with self.assertRaises(ValueError):
            g.segment(source,.1,None,20000,'bright')
        sample=g.segment(source,.1,.2,20000,'bright')
        self.assertEqual(sample[0].shape,(2,8,8))
        self.assertEqual(sample[0][0].mean(),.75)
        self.assertEqual(sample[0][1].mean(),.25)
        self.assertEqual(sample[2]['files'][0][0],'slice2.tiff')

    def test_stl_section(self):
        vertices=[(0,0),(1,0),(1,1),(0,1)]
        mesh=[]
        for i in range(4):
            a,c=vertices[i],vertices[(i+1)%4]
            mesh.extend([[(a[0],a[1],0),(c[0],c[1],0),(c[0],c[1],1)],
                         [(a[0],a[1],0),(a[0],a[1],1),(c[0],c[1],1)]])
        path=self.root/'cube.stl'
        path.write_text('solid test\n'+''.join('vertex %f %f %f\n'%v for tri in mesh for v in tri)+'endsolid\n')
        section=g.cad(path,[-.5,-.5],(20,20),.1,'solid',1,.4)
        self.assertAlmostEqual(section[0].mean(),.75)
        with self.assertRaises(ValueError):
            g.cad(path,[-.5,-.5],(20,20),.1,'solid',1,0)

    @unittest.skipUnless(importlib.util.find_spec('ezdxf'),'DXF extra')
    def test_dxf_section(self):
        import ezdxf
        doc=ezdxf.new()
        modelspace=doc.modelspace()
        modelspace.add_lwpolyline([(0,0),(10,0),(10,10),(0,10)],close=True)
        modelspace.add_circle((5,5),2)
        f=self.root/'cut.dxf'
        doc.saveas(f)
        section=g.cad(f,[0,0],(200,200),.05,'solid',1,None)
        self.assertAlmostEqual(section[0].mean(),4*np.pi/100,delta=.003)

    @unittest.skipUnless(importlib.util.find_spec('cadquery'),'STEP extra')
    def test_step_section(self):
        import cadquery as cq
        f=self.root/'cut.step'
        cq.exporters.export(cq.Workplane('XY').box(1,1,1),str(f))
        sample=g.cad(f,[-1000,-1000],(100,100),20,'solid',None,40)
        self.assertAlmostEqual(sample[0].mean(),.75)


if __name__=='__main__':
    unittest.main()
