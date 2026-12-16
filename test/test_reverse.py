import unittest
from src import clinical_triage as ct, reverse as rev


class ReverseTests(unittest.TestCase):
    def setUp(self):
        self.rows = rev.rank_tissues(["Low","Retina","Zero","Peak"],[.01,50,0,52],[.01,42,0,5],{})
        self.c = ct.empty_context()
        self.c["_reverse_groups"] = {"retinopathy":["MONDO:0000001"]}
        self.p = dict(gene="ABC", disease="hypothesis", mechanism="unknown", inheritance="AD",
                      gene_disease_evidence="strong", source="demo", hpo=["HP:0000001","HP:0000002"],
                      disease_aliases=["MONDO:0000001"])
        self.a = dict(zip(rev.KEY,["chr1","500","1200","DEL","C","ABC","G"]))
        self.r = dict(self.a,size="700",focus="unresolved",gt="0/1",integrated_technical="high_confidence",
                    rd_state="not_assessed",strict_af="",hold="",genotype_fit="unassessed",review="")

    def check_entry(self, **params):
        return rev.evaluate(self.c,self.r,self.a,self.rows,"AUTO",dict(self.p,**params))

    def test_expression(self):
        self.assertEqual(self.rows[0]["tissue"],"Retina")
        self.assertFalse(self.rows[1]["eligible"])
        self.assertIsNone(self.rows[-1]["tdr"])
        self.assertIsNone(self.rows[-1]["rank"])
        self.assertIsNone(self.rows[0]["mods"])
        self.assertEqual(rev.rank_tissues(["a","b"],[3,40],[3,40],{})[0]["tissue"],"b")
        self.assertFalse(rev.rank_tissues(["a"],[3],[.9],{})[0]["eligible"])
        self.assertFalse(rev.rank_tissues(["a"],[4],[1],{})[0]["eligible"])
        with self.assertRaises(ValueError):
            rev.rank_tissues(["x"],[1],[2],{})

    def test_no_context(self):
        result = self.check_entry()
        self.assertEqual(result["disposition"],"eligible")
        self.assertIn("Retina",result["tissue_group"])
        self.assertEqual(result["af_status"],"unresolved")
        self.assertNotIn("tier",result)
        self.assertIn("gene_only",self.check_entry(disease_aliases=[])["reasons"])
        self.assertIn("no_gene",rev.evaluate(self.c,self.r,self.a,self.rows,"AUTO",None)["reasons"])

    def test_specified(self):
        x = rev.evaluate(self.c,self.r,self.a,self.rows,"Low",self.p)
        self.assertEqual(x["disposition"],"appendix")
        self.assertEqual(x["tissue"],"Low")
        self.c["disease"]="different"
        self.assertIn("outside_disease", self.check_entry()["reasons"])
        self.c["disease"]=""
        self.c["hpo"]=["HP:0000001"]
        self.assertIn("insufficient_HPO",self.check_entry()["reasons"])
        self.c["hpo"].append("HP:0000002")
        self.assertEqual(self.check_entry()["disposition"],"eligible")

    def test_alleles(self):
        self.assertIn("second_allele",self.check_entry(inheritance="AR")["reasons"])
        self.c["allelic_evidence"]=[dict(caller_id="C",gene="ABC",disease="hypothesis",phase="in_trans",
                                         second_allele_id="other",second_allele_review="P_LP")]
        self.assertEqual(self.check_entry(inheritance="AR")["disposition"],"eligible")
        self.c["allelic_evidence"][0]["phase"]="in_cis"
        self.assertIn("second_allele",self.check_entry(inheritance="AR")["reasons"])
        self.assertIn("check_X",self.check_entry(inheritance="XL")["reasons"])

    def test_holds(self):
        for kind in ("DUP","INV","INS"):
            self.r["SVTYPE"]=kind
            self.assertIn("structure_only",self.check_entry(mechanism="HI")["reasons"])
        self.r["SVTYPE"]="DEL"
        for mech in ("GOF","TS","DN","splice"):
            self.assertIn("mechanism_review",self.check_entry(mechanism=mech)["reasons"])
        self.r["hold"]="depth_review"
        self.assertIn("technical_review",self.check_entry()["reasons"])
        self.c["sample_qc"]="fail"
        self.assertIn("sample_qc_failed",self.check_entry()["reasons"])

    def test_report_and_deduplication(self):
        cache={tuple(self.a[x] for x in rev.KEY if x!="Call_ID"): self.rows}
        profiles, rows, shown=rev.analyze([(self.r,self.a)],None,self.c,"AUTO",
            {"ABC":[self.p,dict(self.p,disease="alias")]},cache)
        self.assertEqual(len(rows),1)
        self.assertEqual(len(shown),1)
        page=rev.render(self.c,dict(tissue="AUTO",sample_alias="<bad>"),profiles,rows,shown)
        self.assertIn("MONDO:0000001",page)
        self.assertIn(shown[0]["disease"],page)
        self.assertIn("频率未定",page)
        self.assertNotIn("<bad>",page)

    def ranked(self, policies, rows=None):
        key=tuple(self.a[x] for x in rev.KEY if x!="Call_ID")
        result=rev.analyze([(self.r,self.a)],None,self.c,"AUTO",
                           {self.a['SYMBOL']:policies},{key:rows or self.rows})
        return rev.leads(result[1])

    def test_no_false_promotion(self):
        lead=self.ranked([dict(self.p,inheritance="AR")])[0]
        self.assertIn("第二等位",lead["inheritance_note"])
        self.assertEqual(lead["disposition"],"appendix")
        self.assertEqual(lead["research_rank"],1)
        self.assertFalse(self.ranked([]))
        self.assertFalse(self.ranked([dict(self.p,mechanism="TS")]))
        self.assertFalse(self.ranked([self.p],rev.rank_tissues(["Retina"],[.3],[.3],{})))
        self.r["hold"]="depth_review"
        self.assertFalse(self.ranked([self.p]))
        self.r["hold"]=""
        self.c["sample_qc"]="fail"
        self.assertFalse(self.ranked([self.p]))

    def test_subtype_and_input_priority(self):
        self.a["SYMBOL"]="ITPR1"
        p1=dict(self.p,gene="ITPR1",disease="SCA29",disease_aliases=["MONDO:0007298"],gene_disease_evidence="definitive")
        p2=dict(self.p,gene="ITPR1",disease="SCA15/16",disease_aliases=["MONDO:0011694"])
        self.r["integrated_technical"]="exploratory"
        self.assertEqual(self.ranked([p1,p2])[0]["disease"],"SCA15/16")
        self.c["disease"]="SCA29"
        self.assertEqual(self.ranked([p2,p1])[0]["disease"],"SCA29")
        self.c["disease"]="wrong"
        self.assertFalse(self.ranked([p2,p1]))

    def test_three_distinct_events(self):
        records=[];panel={};cache={}
        for n in range(6):
            name=f"G{n}"
            x=dict(self.a,Call_ID=str(n),START=str(100+n//2),SYMBOL=name,ENSG=name)
            records.append((dict(self.r,**x,integrated_technical="exploratory"),x))
            panel[name]=[dict(self.p,gene=name)]
            cache[tuple(x[k] for k in rev.KEY if k!="Call_ID")]=self.rows
        def ranked(inputs):
            out=rev.analyze(inputs,None,self.c,"AUTO",panel,cache)
            return [(x["START"],x["research_rank"]) for x in rev.leads(out[1])]
        expected=[("100",1),("101",2),("102",3)]
        self.assertEqual(ranked(records),expected)
        self.assertEqual(ranked(reversed(records)),expected)

    def test_late_tissue(self):
        ts=rev.rank_tissues(["A","B","C","Retina"],[90,70,50,10],[90,70,50,10],{})
        x=self.ranked([self.p],ts)[0]
        self.assertEqual((x["tissue"],x["linked_tissue"],x["linked_rank"]),("A","Retina",4))
        self.assertEqual(x["profile"],"broad")
        self.assertFalse(x["tissue_group"])

    def test_non_deletions(self):
        genes=[dict(ENSG="G",CHROM="chr1",START=600,END=1800)]
        for kind in ("INV","INS","DUP"):
            r=dict(self.r,SVTYPE=kind)
            a=dict(self.a,SVTYPE=kind)
            _,items,_=rev.analyze([(r,a)],None,self.c,"AUTO",{"ABC":[self.p]})
            self.assertFalse(rev.leads(items))
            checks=rev.exploration.structure_checks(items,genes,self.c)
            self.assertEqual(len(checks),int(kind!="INS"))
            self.assertIsNone(items[0]["tdr"])
            self.assertFalse(rev.exploration.structure_checks(items,genes,dict(self.c,sample_qc="fail")))

    def test_hpo_exclusions_and_missing_ploidy(self):
        self.c["excluded_hpo"]=["HP:0000001"]
        self.assertFalse(self.ranked([self.p]))
        self.c["excluded_hpo"]=[]
        x=self.ranked([dict(self.p,inheritance="XL")])[0]
        self.assertIn("倍性",x["inheritance_note"])
        self.assertEqual(x["disposition"],"appendix")
