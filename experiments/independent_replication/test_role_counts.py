import unittest
from audit_role_counts import audit

def fixture(n,m,large):
    return [dict(domain=d,unit=f'{d}{j}',cluster=f'{d}{j}',row=f'{d}{j}:{i}',reference_id=f'{d}{j}:{i}',valid='1')
            for d,num in [('S',n),('T',m)] for j in range(num) for i in range(10 if d=='S' and j<large else 1)]
def check(r,K): return next(x for x in audit(r)['directions'] if x['source']=='S' and x['K']==K)['count_feasible']
class TestGate(unittest.TestCase):
    def test_primary(self): self.assertTrue(check(fixture(8,4,5),5))
    def test_small(self): self.assertTrue(check(fixture(7,4,4),4)); self.assertFalse(check(fixture(7,4,4),5))
    def test_shortfall(self): self.assertFalse(check(fixture(8,4,4),5)); self.assertFalse(check(fixture(8,3,5),5))
    def test_duplicate(self):
        r=fixture(8,4,5)
        with self.assertRaises(ValueError): audit(r+[dict(r[0],row='extra')])
    def test_shared(self):
        r=fixture(8,4,5)
        for x in r:
            if x['unit']=='S1': x['cluster']='S0'
        self.assertFalse(check(r,5))
    def test_leakage(self):
        r=fixture(8,4,5);r[0]['Y']='0'
        with self.assertRaises(ValueError): audit(r)
    def test_invalid(self):
        r=fixture(8,4,5);r[0]['valid']='0';self.assertFalse(check(r,5))
if __name__=='__main__': unittest.main()
