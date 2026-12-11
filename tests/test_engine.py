import unittest, csv, io, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from engine import chronology, morphometry, spatial, gpa, align, normalize, FEATURES
ROOT=Path(__file__).resolve().parents[1]
def make_csv(fields,data):
    s=io.StringIO();w=csv.writer(s);w.writerow(fields);w.writerows(data);return s.getvalue()
class TestEngine(unittest.TestCase):
    def test_chronology(self):
        d=chronology((ROOT/'data/evidence.csv').read_text());self.assertEqual(len(d['records']),6);self.assertEqual(len(d['fossil_records']),1);self.assertEqual(d['oldest_candidate_by_younger_bound']['site'],'Iho Eleru');self.assertEqual(len(d['undated']),5)
    def test_invalid_age(self):
        with self.assertRaises(ValueError):chronology((ROOT/'data/evidence.csv').read_text().replace('11700,16300','17000,16000'))
    def test_alignment(self):
        rng=np.random.default_rng(4);x=rng.normal(size=(12,3));q,_=np.linalg.qr(rng.normal(size=(3,3)));q[:,0]*=np.linalg.det(q);y=3*x@q+10;a,m,i=gpa([x,y]);self.assertLess(np.linalg.norm(a[0]-a[1]),1e-10);self.assertAlmostEqual(normalize(y)[1]/normalize(x)[1],3.)
    def test_morph(self):
        rng=np.random.default_rng(42);base=rng.normal(size=(8,3));data=[]
        for i in range(7):
            for j,pt in enumerate(base+rng.normal(0,.1,base.shape)):
                data.append([f'S{i}','test','reference' if i<6 else 'target',f'L{j}',*pt,'https://example.org/synthetic','test-v1','synthetic'])
        raw=make_csv('specimen_id,group,role,landmark_id,x,y,z,source_url,protocol_id,data_kind'.split(','),data);d=morphometry(raw);self.assertEqual(d['reference_count'],6);self.assertEqual(d['target_count'],1);self.assertEqual(d['data_kind'],'synthetic');self.assertEqual(len(d['specimens'][-1]['nearest_reference_shapes']),5)
        with self.assertRaises(ValueError):morphometry(raw.replace(',synthetic\r\n',',empirical\r\n',1))
    def test_spatial(self):
        rng=np.random.default_rng(4);data=[]
        for i in range(60):
            label=i%2;features=rng.normal(0,1,5)+label*2;data.append([str(i),str(i//20),'presence' if label else 'background','https://example.org/synthetic','synthetic',*features])
        d=spatial(make_csv(['record_id','region_id','label','source_url','data_kind']+FEATURES,data));self.assertEqual(len(d['models']),2);self.assertEqual(len(d['models'][0]['folds']),3);self.assertEqual(d['data_kind'],'synthetic')
    def test_spatial_reject(self):
        with self.assertRaises(ValueError):spatial('record_id,region_id,label,source_url,data_kind,'+','.join(FEATURES)+'\n')
if __name__=='__main__':unittest.main()
