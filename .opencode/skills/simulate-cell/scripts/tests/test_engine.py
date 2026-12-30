import unittest, time, threading, copy, tempfile, subprocess, sys
from pathlib import Path
import numpy as np
from cellfield import engine as e
from cellfield.benchmarks import series_reference,verify
from cellfield.team import ROLES, WAVES, review
from cellfield.export import export
from cellfield.ingest_geometry import virtual,save_geometry

class Methods(unittest.TestCase):
    def calc(self,m,**values):
        c=e.template(m,True)
        c['params'].update(values)
        return e.run(c)

    def test_blank(self):
        for name in e.MODELS:
            with self.subTest(name=name):
                c=e.template(name)
                self.assertEqual(len(e.validate(c)),len(c['params']))
                with self.assertRaises(ValueError):e.run(c)

    def test_every_example(self):
        for k in e.MODELS:
            if k=='dfn':continue
            with self.subTest(name=k):
                r=self.calc(k)
                self.assertTrue(all(r['checks'].values()))
                self.assertNotIn('NaN',e.dumps(r))

    def test_approval(self):
        c=e.template('eis',True);c['mode']='study'
        self.assertTrue(e.validate(c))
        c['sources']={k:'operator confirmed synthetic test' for k in c['params']}
        self.assertTrue(e.validate(c));c['approval']=e.digest(c)
        self.assertFalse(e.validate(c));e.run(c)
        c['params']['tau_s']*=2
        self.assertTrue(e.validate(c))
        c['units']['tau_s']='hours'
        self.assertTrue(e.validate(c,False))
        c['params']['points']=True
        self.assertGreater(len(e.validate(c,False)),1)

    def test_fail_safe(self):
        for kv in [{'current':float('nan')},{'kappa':0},{'steps':1.2},{'salt':.05,'current':60.},{'diff':1e-14,'current':100.},{'width_mm':13}]:
            with self.assertRaises(ValueError):self.calc('separator',**kv)

    def test_comparison(self):
        c=e.template('separator',True);c['params']['nx']=24
        r=e.refine(c,e.run(c))
        self.assertEqual(len(r['refinement']),2)
        self.assertTrue(all(r['checks'].values()))
        self.assertGreater(r['metrics']['沉积厚度 CV (%)'],1.)
        self.assertLess(self.calc('separator',deficit=0.)['metrics']['沉积厚度 CV (%)'],1e-10)

    def test_map(self):
        c=e.template('separator',True)
        c['params'].update(deficit=0,steps=4)
        c.update(map_source='synthetic unit test',porosity=[[0.4,.4],[.4,.4]])
        self.assertLess(e.run(c)['metrics']['沉积厚度 CV (%)'],1e-8)
        c['porosity'][0][0]=1.
        self.assertTrue(e.validate(c))
    def test_heat(self):
        v=verify()
        self.assertAlmostEqual(series_reference(),18.253756537,8)
        self.assertLess(v['thermal']['error_to_series_K'],.001)
        self.assertTrue(v['checks']['NAFEMS ±0.03 K'])
        self.assertEqual(v['checks']['公开 COMSOL ±0.01 K'],v['thermal']['difference_to_COMSOL_K']<.01)
        self.assertLess(v['planar']['relative_error_R'],1e-8)
        self.assertLess(v['planar']['relative_error_c'],1e-7)
        self.assertLess(v['conductivity']['relative_L2_CG_vs_LU'],1e-8)

    def test_voxel(self):
        v=self.calc('voxel',radius=0.)
        self.assertAlmostEqual(v['metrics']['有效电导率 (S/m)'],.9,8)
        c=e.template('voxel',True);c['params'].update(nx=6,ny=6,nz=6,radius=0.)
        a=np.zeros((6,6,6),int);a[:3]=1
        c.update(mask=a.tolist(),map_source='test')
        r=e.run(c);self.assertAlmostEqual(r['metrics']['有效电导率 (S/m)'],2/(1/.9+1/.01),7)
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/'study'
            files=export(out,c,r,['vtu','csv','html'])
            self.assertIn('volume.csv',files)
            import xml.etree.ElementTree as ET
            self.assertEqual(ET.parse(out/'field.vtu').find('.//Piece').attrib['NumberOfCells'],'125')
    def test_volume_import(self):
        with tempfile.TemporaryDirectory() as td:
            d=Path(td)
            save_geometry(d/'geometry',[3,3],*virtual([6,6,6],1.,1.,.45,12))
            c=e.template('voxel');c['params'].update(nx=6,ny=6,nz=6,width=6.,depth=6.,height=6.,radius=0.)
            f=d/'base.json';f.write_text(e.dumps(c),'utf-8')
            subprocess.run([sys.executable,str(e.ROOT/'scripts/sim.py'),'attach-volume',str(f),str(d/'geometry'),'--out',str(d/'out.json')],check=True,capture_output=True)
            self.assertEqual(len(e.readjson(d/'out.json')['mask']),6)

    def test_solid(self):
        r=self.calc('solid',amp=0.,E1=200.,E2=200.,load=.5)
        self.assertAlmostEqual(r['metrics']['平均顶边位移 (µm)'],.5/200*18,9)
        np.testing.assert_allclose(r['fields']['法向应力 (MPa)'],.5,rtol=1e-8)
    def test_contact_and_filling(self):
        r=self.calc('pressure',relief_um=0.)
        self.assertLess(r['metrics']['电流变异系数 (%)'],1e-8)
        r=self.calc('wetting',angle_deg=90.,pressure_kPa=0.)
        self.assertAlmostEqual(r['metrics']['终点饱和度 (%)'],0.)
    def test_tab_constant_source(self):
        r=self.calc('thermal',background_W_m2=0.)
        self.assertTrue(all(r['checks'].values()))
        self.assertGreater(r['metrics']['集流体焦耳热 (W)'],0.)
    def test_autonomy(self):
        seen={};lock=threading.Lock()
        def fake(role,c):
            with lock:seen[role]=(threading.get_ident(),list(c['reviews']))
            time.sleep(.025)
            return role
        out=review({'sample':'non-sensitive mock'},fake)
        self.assertEqual(set(out),set(ROLES))
        self.assertEqual(len({seen[k][0] for k in WAVES[0]}),4)
        self.assertEqual(seen['verification'][1],[])
        self.assertEqual(len(seen['reviewer'][1]),9)

if __name__=='__main__':unittest.main()
