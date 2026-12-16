import importlib.util
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

path=Path(__file__).resolve().parents[1]/'skills/11-scrna-infer-grn/scripts/review.py'
spec=importlib.util.spec_from_file_location('regulon_review',path)
review=importlib.util.module_from_spec(spec)
spec.loader.exec_module(review)


class ReviewTests(unittest.TestCase):
    def test_small_groups_are_descriptive(self):
        groups=pd.Series(['A','A','B','B'])
        x=pd.DataFrame({'r':[0,1,2,3]})
        result=review.effects(x,groups,{'b-a':{'B':1,'A':-1}},'all',3)[0]
        self.assertEqual(result.delta.iloc[0],2)
        self.assertTrue(result.stable.iloc[0])
        self.assertTrue(result.p.isna().all())
        self.assertEqual(result.loo_min.iloc[0],1.5)

    def test_interaction(self):
        groups=pd.Series(list('ABCD')).repeat(3).reset_index(drop=True)
        x=pd.DataFrame({'r':np.repeat([1,3,2,8],3)+np.tile([-.2,0,.2],4)})
        result=review.effects(x,groups,{'interaction':dict(A=1,B=-1,C=-1,D=1)},'all',3)[0]
        self.assertAlmostEqual(result.delta.iloc[0],4)
        self.assertLess(result.p.iloc[0],.01)

    def test_rss_and_variance(self):
        m=pd.DataFrame({'condition':['a']*4,'sample_id':['a','a','b','b'],'cluster':['0','1']*2})
        a=pd.DataFrame({'A':[1,0,1,0],'B':[0,1,0,1]})
        out={}
        save=lambda x,k:out.update({k:x})
        rss=review.specificity(a,m,save)
        np.testing.assert_allclose(rss,np.eye(2))
        review.variance(a,m,save)
        np.testing.assert_allclose(out['variance_fraction'].cluster,1)

    def test_network_and_single_query(self):
        x=pd.DataFrame({'a':[1,2,3,4],'b':[1,2,3,4],'c':[4,3,2,1]})
        e=pd.DataFrame({'tf':list('abc'),'target':list('bad'),'weight':[1,1,1]})
        out={}
        save=lambda x,k:out.update({k:x})
        review.modules(x,e,save,.9)
        self.assertAlmostEqual(out['csi'].b.iloc[0],1)
        review.screening({'a':{'b'}},{'one':{'b'},'absent':{'z'}},set('abcd'),save)
        q=out['target_screen'].set_index('query')
        self.assertTrue(q.p.isna().all())
        self.assertEqual(q.loc['one','hits'],1)
        self.assertEqual(q.loc['absent','covered'],0)
