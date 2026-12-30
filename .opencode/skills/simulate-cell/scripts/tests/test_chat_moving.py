"""Independent, simple invariants and fail-closed chat behavior."""
import unittest
import numpy as np
from cellfield import engine as e, chat
from cellfield.separator import F
from cellfield.export import mark

class ChatAndMotion(unittest.TestCase):
    def test_questions_and_version(self):
        c=e.template('moving')
        a=chat.missing(c)
        self.assertEqual(a['status'],'needs_input')
        self.assertFalse(a['calculated'])
        self.assertEqual(len(a['questions']),len(c['params']))
        c['params']=e.template('moving',True)['params']
        c['sources']={k:'unit-test fixture' for k in c['params']}
        a=chat.missing(c)
        self.assertEqual(a['status'],'needs_approval')
        c['approval']=a['digest']
        self.assertIsNone(chat.missing(c))
        c['params']['current']*=.5
        self.assertEqual(chat.missing(c)['status'],'needs_approval')
        self.assertEqual(chat.missing(None)['status'],'needs_input')

    def test_packet(self):
        c=e.template('eis',True)
        r=e.run(c)
        r['status']=mark(r)
        a=chat.packet(r,['summary.png'],'a'*32)
        self.assertEqual(a['image'],'summary.png')
        self.assertEqual(a['status'],'computed')
        self.assertEqual(a['mode'],'demo')
        self.assertNotIn('local_directory',a)
        r['checks']['control']=False
        r['status']=mark(r)
        self.assertEqual(chat.packet(r,[],'b'*32)['status'],'needs_review')

    def test_planar_exact_transport(self):
        c=e.template('moving',True)
        p=c['params']
        p.update(deficit=0.,ea=0.,nx=12,nl=3)
        r=e.run(c)
        J=10*p['current']
        h_um=p['duration']*J*p['vm']/F
        d=p['d1']-h_um
        e1=1-(1-p['e1'])*p['d1']/d
        resistance=d*p['tau1']/e1+p['dc']*p['tauc']/p['ec']+p['d2']*p['tau2']/p['e2']
        cs=p['salt']-(1-p['tplus'])*J/F*resistance*1e-6/p['diff']/1000
        self.assertLess(r['metrics']['沉积厚度 CV (%)'],1e-10)
        np.testing.assert_allclose(r['series']['界面盐浓度 (mol/L)'],cs,rtol=1e-11)
        np.testing.assert_allclose(r['series']['金属界面高度 (µm)'],h_um,rtol=1e-11)

    def test_mesh_tracks_plating(self):
        c=e.template('moving',True)
        r=e.refine(c,e.run(c))
        g=r['geometry']
        y=np.asarray(g['node_y_um'])
        self.assertTrue(all(r['checks'].values()))
        self.assertTrue(np.all(np.diff(y,axis=1)>0))
        self.assertTrue(np.all(np.diff(y[:,0],axis=0)>0))
        np.testing.assert_allclose(y[:,-1],sum(c['params'][k] for k in ('d1','d2','dc')))
        np.testing.assert_allclose(y[-1,0],r['series']['金属界面高度 (µm)'])
        np.testing.assert_allclose(r['frames']['values'][-1],r['fields']['网格位移 (µm)'],atol=1e-12)
        self.assertEqual(len(g['times_s']),len(r['frames']['values']))
        self.assertGreater(np.ptp(y[-1,0]),0.001)

