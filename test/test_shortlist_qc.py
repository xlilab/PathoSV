import unittest,tempfile
from pathlib import Path
from src import shortlist_qc as qc, exploration as ex

class ScreenTests(unittest.TestCase):
    def setUp(self):
        self.r=dict(CHROM="chr1",SVTYPE="DEL",START="100",END="200",ENSG="G",SYMBOL="TEST",Call_ID="A",
          FT="PASS",gt="0/1",rd_state="not_assessed",integrated_technical="high_confidence",imprecise="0",SR="15")
        self.b=dict(self.r,START="300",END="400",Call_ID="B")
    def check(self,other=True):
        return next(iter(qc.scan([(self.r,self.r)],[self.r]+([self.b] if other else []),
            {"G":{"tx":[(1,100),(201,300),(401,510)]}},{"tx":"MANE_Select"}).values()))["screen_flags"]
    def test_db(self):
        self.assertTrue(len(qc.read_db())>10000)
        with tempfile.TemporaryDirectory() as path:
            p=Path(path)/'bad';p.write_bytes(b'bad')
            with self.assertRaises(ValueError):qc.read_db(p)
    def test_common(self):
        db={('chr1','DEL',100):[(200,'0.02','0.03')]}
        self.assertIn("paper",qc.match(db,"chr1",100,200,"DEL")[0])
        self.assertNotIn("paper",qc.match(db,"chr1",101,202,"DEL")[0])
        self.assertFalse(qc.match(db,"chr1",100,200,"DUP")[0])
        self.assertFalse(qc.match(db,"chr1",99,250,"DEL")[0])
    def test_tap2(self):
        self.assertIn("0.244",qc.match({},"chr6",32827726,32827903,"DEL")[0])
        self.assertFalse(qc.match({},"chr6",32827726,32827903,"DUP")[0])
        self.assertFalse(qc.match({},"chr6",32827726,32828003,"DEL")[0])
    def test_retrocopy(self):
        self.assertIn("retrocopy_pattern",self.check())
        self.assertFalse(self.check(False))
        self.b.update(FT="LowQual")
        self.assertFalse(self.check())
    def test_repeated_same_intron(self):
        self.b.update(START="101",END="202")
        self.assertFalse(self.check())
    def test_rd_rescue(self):
        self.r.update(rd_state="supports")
        self.assertFalse(self.check())
        self.r.update(rd_state="not_assessed",dual_class="strong")
        self.assertFalse(self.check())
    def test_imprecise(self):
        self.r.update(SR="",imprecise="1",integrated_technical="exploratory")
        self.r.update(q0_ratio=".98",q20_ratio=".93")
        self.assertIn("imprecise_no_sr_near_neutral_depth",self.check(False))
        self.r.update(SR="3")
        self.assertFalse(self.check(False))

    def test_unmeasured_does_not_exclude(self):
        self.r.update(SR="",imprecise="1",integrated_technical="exploratory",rd_qc="no_alignment")
        self.assertFalse(self.check(False))
        self.r.update(q0_ratio="1.04",q20_ratio="")
        self.assertFalse(self.check(False))
    def test_sex_and_low_depth(self):
        self.r.update(SR="",imprecise="1",integrated_technical="exploratory",q0_ratio=".99",q20_ratio=".99",CHROM="chrX")
        self.assertFalse(self.check(False))
        self.r.update(CHROM="chr1",q20_ratio=".54")
        self.assertFalse(self.check(False))
        self.r.update(q20_ratio=".93",corrected_q20=".51")
        self.assertFalse(self.check(False))
