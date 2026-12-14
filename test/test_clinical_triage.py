import csv
import json
import tempfile
import unittest
from pathlib import Path

from src import clinical_triage as ct
from src.sv_confidence import EVIDENCE, score_vcf


class ClinicalReviewTests(unittest.TestCase):
    def test_partner_trace(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            vcf=root/"trace.vcf"
            vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                           "chr1\t180\ta\tA\tA]chr2:300]\t60\tPASS\tSVTYPE=BND;MATEID=b\tGT:GQ:PR:SR\t0/1:40:10,6:10,6\n"
                           "chr2\t300\tb\tA\tA]chr1:180]\t60\tPASS\tSVTYPE=BND;MATEID=a\tGT:GQ:PR:SR\t0/1:40:10,6:10,6\n")
            score_vcf(vcf,root)
            a,b=list(ct.rows(root/EVIDENCE))
            self.assertEqual((a["partner_chromosome"],a["partner_pos_1based"],a["mate_id"]),("chr2","300","b"))
            self.assertEqual(b["structure"],"reciprocal_breakends")

    def test_exclusions(self):
        for excluded in (["HP:0001251"], ["invalid"]):
            with self.assertRaises(ValueError):
                ct.validate_case(dict(hpo=["HP:0001251"],excluded_hpo=excluded),ct.empty_context())

    def test_protection_and_priority_gates(self):
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory)
            case = p / "case.json"
            case.write_text(json.dumps({
                "assembly": "GRCh38", "disease": "Disease", "version": "test",
                "hpo": ["HP:0001251"], "sample_qc": "pass",
                "panel": [{"gene": "GENE", "disease": "Disease", "source": "curated",
                           "mechanism": "HI", "inheritance": "AD", "hpo": ["HP:0001251"]}],
                "reviewed_variants": [{"chromosome": "chr1", "start_1based": 100,
                                       "end_1based": 200, "sv_type": "DEL", "gene": "GENE",
                                       "review": "expert_panel", "disease": "Disease", "source": "review"}],
            }))
            ctx = ct.read_case(case)
            headers = "CHROM\tSTART\tEND\tSVTYPE\tCall_ID\n"
            calls = p / "calls.tsv"
            calls.write_text(headers + "chr1\t100\t200\tDEL\tfoo\n")
            (p / "gene.tsv").write_text("CHROM\tSTART\tEND\tSYMBOL\nchr1\t120\t190\tGENE\n")
            (p / "clinvar.tsv").write_text("CHROM\tSTART\tEND\tSVTYPE\tALLELEID\tCLNSIG\n"
                                           "chr1\t300\t400\tDeletion\t2\tPathogenic\n")
            vcf = p / "calls.vcf"
            header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            vcf.write_text(header +
                           "chr1\t100\tfoo\tA\t<DEL>\t60\tPASS\tEND=200;SVTYPE=DEL\tGT:GQ:PR:SR\t0/1:40:10,6:10,6\n"
                           "chr1\t300\tfiltered\tA\t<DEL>\t20\tLowQual\tEND=400;SVTYPE=DEL\tGT:GQ:PR:SR\t0/1:15:10,2:10,1\n")
            mask = p / "mask.bed"
            mask.write_text("chr1\t800\t900\n")
            score_vcf(vcf, p, mask_bed=mask)
            protected, _, eligible = ct.discover(p, calls, p / EVIDENCE,
                                                {"gene": p/"gene.tsv", "clinvar": p/"clinvar.tsv"}, ctx)
            self.assertEqual(eligible, 1)
            self.assertEqual(len(protected), 2)
            (p / "candidate_svs.tsv").write_text("caller_id\n")
            (p / "pathosv_background_af_annotation.txt").write_text(
                headers.rstrip() + "\tBackground_AF\nchr1\t100\t200\tDEL\tfoo\t0.05\n")
            annotated = p / "protected.tsv"
            annotated.write_text(headers.rstrip() + "\tSYMBOL\tTDR_raw\nchr1\t100\t200\tDEL\tfoo\tGENE\t0.01\n")
            status = {"sample_alias": "TEST", "assembly": "GRCh38", "tissue": "Retina", "release": "test"}
            summary = ct.write_findings(p, protected, [annotated], status, ctx, "snapshot")
            self.assertEqual(summary["categories"], {"C1a": 0, "C1b": 0, "C2": 1, "C3": 1, "C4": 0})
            with (p / ct.TABLE).open() as handle:
                report = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(report[0]["max_tdr"], "0.01")
            self.assertEqual(report[0]["population_af"], "0.05")
            self.assertEqual(report[0]["selection"], "protected")
            self.assertEqual(report[0]["matched_hpo"], "HP:0001251")
            self.assertIn("GENE TDR 0.01", report[0]["disease_gene_evidence"])
            self.assertIn("background_af_review", report[0]["review_flags"])
            background = p / "pathosv_background_af_annotation.txt"
            background.write_text(background.read_text().replace("0.05", "0.001"))
            summary = ct.write_findings(p, protected, [annotated], status, ctx, "snapshot")
            self.assertEqual(summary["categories"]["C1a"], 1)
            key = next(key for key in protected if key[-1] == "foo")
            protected[key][0]["depth_evidence"] = "discordant"
            summary = ct.write_findings(p, protected, [annotated], status, ctx, "snapshot")
            self.assertEqual(summary["categories"]["C1a"], 0)
            self.assertEqual(summary["categories"]["C2"], 0)
            self.assertEqual(summary["categories"]["C4"], 1)
            self.assertIn("technical_conflict",(p/"clinical_recheck.tsv").read_text())
            self.assertIn("优先补证",(p/ct.REPORT).read_text())
            ctx["sample_qc"] = "fail"
            ct.write_findings(p, protected, [annotated], status, ctx, "snapshot")
            self.assertIn("样本临床质控未通过", (p / ct.REPORT).read_text())

    def test_novel_and_wrong_panel_carrier_mask_gates(self):
        key = ("chr1", 100_000, 300_000, "DEL", "x")
        case = ct.empty_context()
        case.update(disease="Disease", sample_qc="pass", hpo=["HP:0001251"])
        entry = {"gene": "GENE", "disease": "Disease", "source": "curated",
                 "mechanism": "HI", "inheritance": "AD", "gene_disease_evidence": "strong",
                 "hpo": ["HP:0001251"]}
        case["panel"] = [entry]
        hit = ("GENE", 150_000, 250_000)
        record = {"gt": "0/1", "technical_tier": "high_confidence", "depth_evidence": "supports",
                  "breakpoint_context": "clear"}
        gene_stats = {"GENE": {"tdr": 0.7}, "OTHER": {"tdr": 1.0}}

        def route(record, key=key, stats=gene_stats):
            return ct.classify(key, record, [hit], (), [], [], case, ct.group_context(case)[0],
                               0.001, stats, "matched")[0]

        self.assertEqual(route(record), "C1b")
        for af in (None, float("nan"), -0.01):
            result = ct.classify(key, record, [hit], (), [], [], case, ct.group_context(case)[0], af, gene_stats, "matched")
            self.assertEqual(result[0], "C2")
        case["excluded_hpo"]=["HP:0000510"]
        entry["hpo"].append("HP:0000510")
        self.assertEqual(route(record), "C2")
        case["excluded_hpo"]=[]
        case["disease"]=""
        case["hpo"]=["HP:0001251"]*2
        self.assertEqual(route(record), "C3")
        case["hpo"].append("HP:0000510")
        self.assertEqual(route(record), "C2")
        case["disease"]="Group"
        entry["disease_aliases"]=["MONDO:0000002"]
        case["_group_query"]="group"
        case["_descendants"]={"MONDO:0000002"}
        self.assertEqual(route(record), "C2")
        case.update(disease="Disease",hpo=["HP:0001251"])
        self.assertEqual(route(record, stats={"OTHER": {"tdr": 1}}), "C2")
        self.assertEqual(route(dict(record, breakpoint_context="not_assessed")), "C2")
        self.assertEqual(route(dict(record, depth_evidence="discordant")), "C2")
        self.assertEqual(route(dict(record, depth_evidence="discordant"), key=("chr1", 1, 11_000_001, "DEL", "x")), "C4")
        case["disease"] = "Wrong disease"
        self.assertEqual(route(record), "C3")
        case["disease"], entry["inheritance"] = "Disease", "AR"
        self.assertEqual(route(record), "C2")
        self.assertEqual(route(record, key=("chr1", 1, 11_000_001, "DEL", "x")), "C2")
        self.assertEqual(route(record, key=("chr1", 160_000, 170_000, "DEL", "x"),
                               stats={"GENE": {"tdr": 0.0, "exon_hit": False}}), "C3")
        self.assertEqual(route(record, key=("chr1", 160_000, 170_000, "DEL", "x"),
                               stats={"GENE": {"tdr": 0.4, "exon_hit": True}}), "C2")
        entry["inheritance"] = "AD"
        self.assertEqual(route(dict(record, depth_evidence="not_assessed"),
                               key=("chr1", 140_000, 251_000, "DEL", "x")), "C2")
        self.assertEqual(route(dict(record, depth_evidence="not_assessed"),
                               key=("chr1", 149_999, 250_000, "DEL", "x")), "C2")
        narrow = ("GENE", 160_000, 190_000)
        short = ("chr1", 150_000, 191_000, "DEL", "x")
        result = ct.classify(short, dict(record, depth_evidence="not_assessed"), [narrow], (), [], [],
                             case, ct.group_context(case)[0], 0.001, gene_stats, "matched")
        self.assertEqual(result[0], "C2")
        result = ct.classify(short, record, [narrow], (), [], [], case, ct.group_context(case)[0],
                             None, gene_stats, "not_assessed")
        self.assertEqual(result[0], "C2")

    def test_ar_phase_and_bnd_functional_review(self):
        case = ct.empty_context()
        case.update(disease="Disease", sample_qc="pass")
        panel = {"gene": "GENE", "disease": "Disease", "source": "curation",
                 "mechanism": "biallelic_LoF", "inheritance": "AR", "hpo": []}
        case["panel"] = [panel]
        hit = ("GENE", 150, 250)
        record = {"gt": "0/1", "technical_tier": "high_confidence", "breakpoint_context": "clear"}
        evidence = [{"gene": "GENE", "disease": "Disease", "source": "review"}]
        def route(event, extra=None):
            return ct.classify(event, record, [hit], (), evidence if extra else [], [], case,
                               ct.group_context(case)[0], 0.001, {"GENE": {"tdr": 0.8}}, "matched")
        inversion = ("chr1", 110, 290, "INV", "x")
        self.assertEqual(route(inversion)[0], "C3")
        self.assertIn("intact_inversion_topology_only", route(inversion)[7])
        for kind in ("INV","BND","INS"):
            self.assertEqual(route(("chr1",180,290,kind,"x"))[0], "C2")
            self.assertEqual(route(("chr1",110,190,kind,"x"))[0], "C2" if kind=="INV" else "C3")
        self.assertEqual(route(inversion)[-2], "not_assessed")
        deletion = ("chr1", 110, 290, "DEL", "x")
        for phase, review, tier in (("unknown", "P_LP", "C2"), ("in_cis", "P_LP", "C2"),
                                    ("in_trans", "candidate", "C2"), ("in_trans", "P_LP", "C1a")):
            case["allelic_evidence"] = [{"caller_id":"x", "gene":"GENE", "disease":"Disease", "phase":phase,
                                        "source":"synthetic evidence", "second_allele_id":"v2",
                                        "second_allele_review": review}]
            result = route(deletion, extra=True)
            self.assertEqual((result[0], result[-2]), (tier, phase))

    def test_offline_knowledge_matches_disease_alias_or_hpo(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            panel = {"gene": "GENE", "disease": "Disease", "source": "fixture",
                     "mechanism": "HI", "inheritance": "AD", "hpo": ["HP:0001251"],
                     "disease_aliases": ["MONDO:0000001"]}
            knowledge = root / "knowledge.json"
            knowledge.write_text(json.dumps({"assembly": "GRCh38", "version": "v1",
                                             "source": "fixture", "license": "synthetic", "panel": [panel]}))
            case = root / "case.json"
            for context in ({"disease": "MONDO:0000001"}, {"hpo": ["HP:0001251"]},
                            {"disease": "Wrong", "hpo": ["HP:0001251"]}):
                case.write_text(json.dumps({"assembly": "GRCh38", **context}))
                result = ct.read_case(case, knowledge)
                self.assertEqual(len(result["panel"]), 1)
                self.assertEqual(len(result["knowledge"]["sha256"]), 64)

    def test_empty_without_context(self):
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory)
            status = {"sample_alias": "TEST", "assembly": "GRCh38", "tissue": "Retina", "release": "test"}
            summary = ct.report(p, [], ct.read_case(None), status, "snapshot", 0)
            self.assertFalse(summary["patient_context_present"])
            self.assertIn("无法作患者特异判断", (p / ct.REPORT).read_text())

    def test_opposing_boundary_flag(self):
        from src.sv_confidence import opposing_cnvs
        boundary = {}
        self.assertEqual(opposing_cnvs({"a": ("chr1", 100, 2441, "DEL"),
                                        "b": ("chr1", 264, 3034, "DUP")}, boundary), {})
        self.assertEqual(boundary, {"a": ["b"], "b": ["a"]})

    def test_scope_and_summary(self):
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory)
            case = p / "case.json"
            status = dict(sample_alias="T", assembly="GRCh38", tissue="Retina", release="test")
            entry = dict(gene="GENE", disease="D", source="lab", mechanism="HI",
                         inheritance="AD", hpo=["HP:0001251"])
            for disease, hpo, expected in [
                ("<unknown>", [], "unmatched"), ("", ["HP:0001251"], "hpo_only"),
                ("X", ["HP:0001251"], "secondary_only"), ("D", ["HP:0000001"], "partial"),
                ("D", [], "disease_match"), ("", [], "no_context")]:
                case.write_text(json.dumps(dict(assembly="GRCh38", disease=disease,
                    version="lab1", hpo=hpo, panel=[entry, dict(entry, gene="gene")])))
                ctx = ct.read_case(case)
                result = ct.report(p, [], ctx, status, "test", 0)
                scope = result["coverage"]
                self.assertEqual(scope["state"], expected)
                self.assertEqual(scope["matched_genes"], int(expected not in {"no_context", "unmatched"}))
                self.assertNotIn("<unknown>", (p / ct.REPORT).read_text())
                self.assertIn("不能据此排除疾病", result["conclusion"])
                self.assertEqual("暂无重点" in result["conclusion"], expected in {"disease_match", "partial"})
                ctx["sample_qc"] = "fail"
                failed = ct.report(p, [], ctx, status, "test", 0)
                self.assertTrue(failed["conclusion"].startswith("样本临床质控未通过"))
                self.assertNotIn("暂无重点", failed["conclusion"])

class PilotRegression(unittest.TestCase):
    def test_zero_span(self):
        import pathosv
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            v=p/"x.vcf"
            v.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                         "chr1\t100\tz\tA\t<INV>\t80\tPASS\tEND=100;SVTYPE=INV;SVLEN=0\tGT\t0/1\n"
                         "chr1\t200\ty\tA\t<DEL>\t80\tPASS\tEND=400;SVTYPE=DEL\tGT\t0/1\n")
            counts=pathosv.eligible_calls(v,p/"calls.tsv",pathosv.PRIMARY)
            self.assertEqual((counts["zero_span_inversion"],counts["eligible"]),(1,1))
            v.write_text(v.read_text().replace("END=100","END=99"))
            with self.assertRaises(ValueError):
                pathosv.eligible_calls(v,p/"bad.tsv",pathosv.PRIMARY)

    def test_group_features_are_not_patient_hpo(self):
        from src import syndrome
        c=ct.empty_context()
        rows=[dict(gene="G"+str(i),disease_aliases=["MONDO:%07d"%i],hpo=["HP:0000001" if i<21 else "HP:0000002"],inheritance="AD") for i in range(300)]
        group={r["disease_aliases"][0] for r in rows[:20]}
        signals,extra=syndrome.index(rows,group,c)
        self.assertEqual(set(extra),{"G20"})
        self.assertEqual(c["hpo"],[])
        c["excluded_hpo"]=["HP:0000001"]
        self.assertFalse(syndrome.index(rows,group,c)[1])

    def test_breakpoint_gates(self):
        c=ct.empty_context()
        c.update(disease="group",_group_query="group",_descendants={"MONDO:0000001"})
        c["panel"]=[dict(gene="G",disease="D",disease_aliases=["MONDO:0000001"],mechanism="unknown",inheritance="AD",hpo=[])]
        def route(kind,af,flags,exon):
            return ct.classify(("chr1",100,180,kind,"id"),dict(gt="0/1",technical_tier="exploratory",technical_flags=flags),
                [("G",80,190)],(),[],[],c,ct.group_context(c)[0],af,{"G":{"exon_hit":exon}},"matched")[0]
        self.assertEqual(route("INS",0.01,"",True),"C3")
        self.assertEqual(route("INS",0.009,"",True),"C2")
        self.assertEqual(route("INS",0.009,"",False),"C3")
        self.assertEqual(route("BND",0.001,"unresolved_breakend",False),"C3")

    def test_supplement_excludes_intact_inversions_and_qc_failure(self):
        from src import syndrome as s
        c=ct.empty_context()
        e=dict(disease="D",inheritance="AR",disease_aliases=["MONDO:0000001"],source="test")
        c.update(_signals={"H":(10,20,12)},_extra={"G":[(e,["H"])]})
        def run(pos):
            k=("chr1",pos,500,"INV","id")
            return s.screen(c,{k:dict(filter="PASS",technical_tier="exploratory",gt="0/1",sample_filter="PASS",breakpoint_context="clear")},
                {k:{"G":{"tdr":0.9}}},{k[:4]:0},{},[dict(SYMBOL="G",CHROM="chr1",START=100,END=400)],0.01,0.25)
        self.assertFalse(run(80))
        self.assertIn("single_ar_allele",run(120)[0]["review"])
        c["sample_qc"]="fail"
        self.assertFalse(run(120))

class SyndromeProtectionTests(unittest.TestCase):
    def test_missing_pair_and_isolation(self):
        import pathosv
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as d:
            o=Path(d)
            ctx=ct.empty_context()
            ctx.update(disease="Group",_extra={"G":[],"H":[]})
            (o/"gene").write_text("CHROM\tSTART\tEND\tSYMBOL\nchr1\t120\t180\tG\nchr1\t130\t150\tH\n")
            (o/"clin").write_text("CHROM\tSTART\tEND\tSVTYPE\tALLELEID\tCLNSIG\n")
            head="CHROM\tSTART\tEND\tSVTYPE\tCall_ID"
            call="chr1\t100\t200\tDEL\tx"
            (o/"eligible").write_text(head+"\n"+call+"\n")
            (o/"evidence").write_text("chromosome\tpos_1based\tend_1based\tsv_type\tcaller_id\ttechnical_flags\nchr1\t100\t200\tDEL\tx\t.\n")
            refs=dict(gene=o/"gene",clinvar=o/"clin")
            prot,_,n=ct.discover(o,o/"eligible",o/"evidence",refs,ctx)
            self.assertEqual((prot,n),({},0))
            self.assertEqual(len(ctx["_syndrome_calls"]),1)
            partial=o/"partial"
            partial.write_text(head+"\tSYMBOL\n"+call+"\tG\n")
            with patch.object(pathosv,"annotate_function",return_value=o/"extra") as fn:
                args=o,ctx,[partial],"Retina",o/"log",refs,False
                self.assertEqual(pathosv.targeted_annotations(*args),o/"extra")
                fn.assert_called_once()
                with partial.open("a") as f:f.write(call+"\tH\n")
                self.assertIsNone(pathosv.targeted_annotations(*args))
                self.assertEqual(len(ctx["_pending"]),0)
                self.assertEqual(ctx["_target_paths"],[])
                self.assertEqual(fn.call_count,1)

    def test_technical_and_frequency_gates(self):
        from src import syndrome as s
        key=("chr1",1,500,"DEL","x")
        record=dict(filter="PASS",gt="0/1",sample_filter="PASS",technical_tier="high_confidence",breakpoint_context="clear")
        for af,expected in [("0.01","frequency"),("nan","frequency"),("0.001","pass")]:
            self.assertEqual(s.gate(key,record,{key[:4]:1},{key:af},.01),expected)
        self.assertEqual(s.gate(key,dict(record,depth_evidence="discordant"),{key[:4]:0},{},.01),"technical")

    def test_screened_mode_preserves_rare_missing_pair(self):
        import pathosv
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as d:
            o=Path(d)
            ctx=ct.empty_context()
            k=("chr1",100,200,"DEL","x")
            ctx.update(_syndrome_pairs={k:{"G"}},_syndrome_calls={k:dict(zip(("CHROM","START","END","SVTYPE","Call_ID"),k))})
            (o/"gene").write_text("CHROM\tSTART\tEND\tSYMBOL\nchr1\t120\t180\tG\n")
            (o/"sv_technical_evidence.tsv").write_text("chromosome\tpos_1based\tend_1based\tsv_type\tcaller_id\ttechnical_flags\ttechnical_tier\tfilter\tsample_filter\tgt\tbreakpoint_context\nchr1\t100\t200\tDEL\tx\t.\thigh_confidence\tPASS\tPASS\t0/1\tclear\n")
            args=o,ctx,[],"Retina",o/"log",dict(gene=o/"gene"),False,"screened"
            with patch.object(pathosv,"annotate_function",return_value=o/"extra") as fn:
                with patch.object(ct,"branch_frequencies",return_value=({k[:4]:1},{k:0.5})):
                    self.assertIsNone(pathosv.targeted_annotations(*args))
                    self.assertEqual(ctx["_skipped"],{k:"frequency"})
                with patch.object(ct,"branch_frequencies",return_value=({k[:4]:0},{k:0})):
                    self.assertEqual(pathosv.targeted_annotations(*args),o/"extra")
                    self.assertEqual(ctx["_skipped"],{})
                fn.assert_called_once()

class TestEvidenceSnapshot(unittest.TestCase):
    def test_intervals(self):
        from src.evidence_kb import region_match
        for start,end,result in [(100,200,'exact_coordinates'),(99,201,'contains_region'),(110,200,'reciprocal_90'),(111,200,'partial_overlap'),(200,300,None),(0,100,None)]:
            self.assertEqual(region_match(start,end,101,200),result)
    def test_mapping(self):
        from src import tissue_map as tm
        from collections import Counter
        rows=tm.mapping()
        self.assertEqual(Counter(r['match'] for r in rows.values() if r['mods']),{'alias':10,'exact':39})
        col=next(k for k,v in rows.items() if v['match']=='alias')
        with self.assertRaises(ValueError):tm.resolve(col,[])
        with self.assertRaises(ValueError):tm.resolve(col,[rows[col]['mods']]*2)
        self.assertFalse(tm.resolve('Retina',[])['mods'])
    def test_terms(self):
        import sqlite3
        from src.evidence_kb import distinct_terms
        db=sqlite3.connect(':memory:')
        db.executescript("create table term(id,obsolete);insert into term values('a',0),('b',0),('c',0),('d',1);create table parent(child,parent);insert into parent values('a','b'),('b','c');")
        self.assertEqual(distinct_terms(db,['c','a','a','d','unknown'])[0],['a'])
        db.close()

class TestCandidateBranch(unittest.TestCase):
    def check_rule(self,expected,kind='DEL',gt='0/1',inheritance='unknown',tdr=.25,**override):
        from src.kb_candidates import decide
        r=dict(source='G2P',scope='direct',inheritance='AD',mechanism='loss of function',consequence='absent gene product')
        r.update(override)
        self.assertEqual(decide(r,kind,gt,inheritance,dict(exon_hit=True,tdr=tdr),.25)[1],expected)
    def test_effect(self):
        self.check_rule('review')
        for k in ('INV','DUP','INS'):self.check_rule('appendix',kind=k)
        for m in ('gain of function','dominant negative','undetermined'):self.check_rule('appendix',mechanism=m)
        self.check_rule('appendix',consequence='altered gene product structure')
        self.check_rule('appendix',tdr=.249)
    def test_context(self):
        for s in ('panel_only','group_hypothesis','mechanism_only'):self.check_rule('hypothesis',scope=s)
        self.check_rule('appendix',source='PanelApp')
        self.check_rule('appendix',inheritance='AR')
        self.check_rule('review',source='ClinGen')
    def test_recessive(self):
        from src.kb_candidates import decide
        r=dict(source='G2P',scope='group',inheritance='AR',mechanism='loss of function',consequence='absent gene product')
        for gt,q in [('0|1','appendix'),('1/0','appendix'),('1/1','review')]:
            self.assertEqual(decide(r,'DEL',gt,'unknown',dict(exon_hit=True,tdr=.3),.25)[1],q)

class TestRecurrence(unittest.TestCase):
    def make_summary(self):
        import sqlite3
        db=sqlite3.connect(':memory:')
        self.addCleanup(db.close)
        db.execute('create table counts(ch,k,a,z,kg,gt)')
        db.execute('create table excess(ch,k,xmax,ymin,end_floor,start_cap,lmin,lmax,kg,gt)')
        db.executemany("insert into counts values('chr1','DEL',?,?,?,?)",[(100,200,1,8),(110,200,1,1),(111,200,1,1)])
        # For [100,200) and [110,200) one individual in each cohort
        # was counted twice. This domain covers only simultaneous hits.
        db.execute("insert into excess values('chr1','DEL',110,200,191,110,90,100,1,1)")
        return db

    def test_aggregate_thresholds(self):
        from src.recurrence import lookup
        db=self.make_summary()
        self.assertEqual(lookup(db,'chr1',100,200,'DEL'),(1,8,'below_screen'))
        db.execute("insert into counts values('chr1','DEL',90,200,1,1)")
        self.assertEqual(lookup(db,'chr1',100,200,'DEL'),(2,9,'recurrent'))
        self.assertEqual(lookup(db,'chr1',100,200,'DUP'),(0,0,'below_screen'))
        self.assertEqual(lookup(db,'chr1',100,200,'INV')[2],'not_applicable')
        self.assertEqual(lookup(db,'chr1',100,100,'DEL')[2],'not_applicable')

    def test_aggregate_exact_boundaries(self):
        from src.recurrence import lookup
        db=self.make_summary()
        for a in range(85,121):
            for length in range(78,115):
                z=a+length
                def match(x):
                    overlap=min(z,200)-max(x,a)
                    return 10*overlap>=9*length and 10*overlap>=9*(200-x)
                k=int(match(100) or match(110))+int(match(111))
                g=7*int(match(100))+k
                self.assertEqual(lookup(db,'chr1',a,z,'DEL'),(k,g,'recurrent' if k>=2 or g>=9 else 'below_screen'))

    def test_cohort_thresholds_independent(self):
        from src.recurrence import lookup
        db=self.make_summary()
        for k,g,status in [(2,0,'recurrent'),(0,9,'recurrent'),(1,8,'below_screen')]:
            db.execute('delete from counts')
            db.execute("insert into counts values('chr2','DUP',10,110,?,?)",(k,g))
            self.assertEqual(lookup(db,'chr2',10,110,'DUP'),(k,g,status))

    def test_wrong_snapshot(self):
        from src.recurrence import collect
        with self.assertRaises(ValueError): collect([],Path(__file__))
    def test_large_and_repeated(self):
        from src.recurrence import route
        for depth,raw,tier in [('supports','below_screen','C2'),('supports','recurrent','C3'),('not_assessed','below_screen','C3'),('discordant','below_screen','C4')]:
            r=dict(technical_flags='',sv_type='DEL',start_1based=1,end_1based=100001,depth_evidence=depth,tier='C2',reason='',review_flags='')
            route(r,(0,0,raw))
            self.assertEqual(r['tier'],tier)
            self.assertEqual(r['original_tier'],'C2')
    def test_breakend(self):
        from src.recurrence import route
        for mode,expected in [('disease_match','C2'),('disease_group','C3')]:
            r=dict(technical_flags='',sv_type='BND',patient_relevance=mode,reviewed_sources='',clinvar_hints='',matched_hpo='',population_af_status='not_assessed',depth_evidence='not_applicable',tier='C2',reason='',review_flags='')
            route(r,('','','not_applicable'))
            self.assertEqual(r['tier'],expected)

class BurdenTests(unittest.TestCase):
    def test_background(self):
        from src.sv_burden import Background
        def grade(kind,offset,n=100,info={}):
            bg=Background([dict(CHROM='1',START=500+offset,END=500+offset+n,SVTYPE=kind,Background_AF=.02)])
            return bg.find(('chr1',500,600,kind,'a'),info)[1]
        self.assertEqual([grade('DEL',x) for x in (0,20,50)],['A','B','U'])
        self.assertEqual([grade('INS',x) for x in (100,101)],['B','U'])
        self.assertEqual(grade('INS',0,69),'U')
        self.assertEqual(grade('INV',0),'B')
        self.assertEqual(grade('BND',0),'U')
    def test_windows(self):
        from src.adaptive_rd import windows
        for n,c in [(200,3),(999,3),(1000,5),(10000,7),(99999,7)]:
            a=50000
            l,i,r=windows('chr1',a,a+n,300000,None)
            self.assertEqual((len(l),len(i),len(r)),(5,c,5))
            self.assertTrue(all(a<=x<y<=a+n for _,x,y in i))
            self.assertFalse(windows('chr1',a,a+n,300000,{'chr1':([a],[a+n])})[1])
    def test_conflict(self):
        from src.sv_burden import rd_state,joint
        self.assertEqual(rd_state(dict(depth_evidence='supports'),'discordant'),'conflict')
        self.assertEqual(joint('DUP','recurrent','supports'),'recurrent_supports')

class Integration17(unittest.TestCase):
    def test_pair(self):
        from src.sv_burden import Background
        k=('chr1',500,700,'DEL','id')
        data=[dict(CHROM='1',START=x,END=x+200,SVTYPE='DEL',Background_AF=af) for x,af in [(500,.001),(550,.05)]]
        for rows in (data,data[::-1]):
            bg=Background(rows)
            self.assertEqual([x[:2] for x in bg.pair(k,{})],[(.001,'A'),(.05,'B')])
            self.assertEqual(bg.find(k,{})[0],.001)
    def test_models(self):
        from src.rd_review import interpret
        def model(n,state='discordant',gt='1/1',ratio=.52,ch='chr1'):
            return interpret((ch,1,n+1,'DEL','x'),gt,ratio,state)
        self.assertEqual(model(2000,'supports'),(0,0,'mismatch','gt_review'))
        self.assertEqual(model(2000,'supports','1|0')[2],'compatible')
        self.assertEqual(model(2000,'supports',ch='chrX')[2],'unassessed')
        self.assertEqual([model(n)[3] for n in (199,200,999,1000,99999,100000)],['breakpoint_only','short_caution','short_caution','recheck_structure','recheck_structure','large_conflict'])
        self.assertEqual(model(2000,'conflict')[3],'source_conflict')
    def test_gap(self):
        from src.rd_review import gap_bed
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'x.fa';b=p.with_suffix('.bed')
            p.write_text('>chr1\nACNN\nnT\n>chr2\nNaa\n')
            gap_bed(p,b)
            self.assertEqual(b.read_text(),'chr1\t2\t5\nchr2\t0\t1\n')

class PairedDepth18(unittest.TestCase):
    def score(self,x,y,gt='0/1',flanks=(40,40),partners=(),kind='DEL'):
        from src.dual_rd import score
        groups=[list(range(i,i+5)) for i in (0,5,10)]
        def cov(v):
            return dict(enumerate([flanks[0]]*5+[v]*5+[flanks[1]]*5))
        return score(('chr1',5000,8000,kind,'a'),gt,groups,cov(x),cov(y),partners)[-3:-1]
    def test_strong(self):
        self.assertEqual(self.score(20,20)[0],'strong')
        self.assertEqual(self.score(60,60,kind='DUP')[0],'strong')
        self.assertEqual(self.score(40,40)[0],'discordant')
    def test_flanks(self):
        self.assertEqual(self.score(0,0,'1/1',(23,30))[0],'limited')
        self.assertEqual(self.score(0,0,'1/1',(8,10))[0],'uncertain')
        self.assertEqual(self.score(0,0,'1/1',(15,30))[0],'uncertain')
    def test_mapq(self):
        self.assertEqual(self.score(40,0,'1/1'),('uncertain','mapq_sensitive'))
        self.assertEqual(self.score(20,20,'1/1')[1],'genotype_model')
    def test_overlap(self):
        from src.dual_rd import overlap
        k=('chr1',1000,5000,'DEL','x')
        self.assertEqual(overlap([k,('chr1',4000,5500,'DEL','y')])[k],{'y'})
        self.assertEqual(self.score(0,0,partners={'y'})[1],'overlap_dosage')

class Calibration19(unittest.TestCase):
    def test_low_retention(self):
        from src.dual_rd import score
        g=[list(range(i,i+5)) for i in (0,5,10)]
        a=dict(enumerate([40]*5+[20]*5+[40]*5))
        b={w:v/4 for w,v in a.items()}
        self.assertEqual(score(('chr1',1,1001,'DEL','a'),'0/1',g,a,b)[-3:-1],('uncertain','low_absolute_retention'))
    def test_zero_inside(self):
        from src.dual_rd import score
        g=[list(range(i,i+5)) for i in (0,5,10)]
        a=dict(enumerate([40]*5+[0]*5+[40]*5))
        self.assertEqual(score(('chr1',1,1001,'DEL','a'),'1/1',g,a,a)[-3],'strong')
    def test_sampling(self):
        from src.rd_sample import controls
        args=({'chr1':20000000,'chrX':20000000},[('chr1',0,2000000,'DEL','k')],{'chr1':([3000000],[4000000])})
        x=controls(*args)
        self.assertEqual(x,controls(*args));self.assertEqual(len(x),2048)
        self.assertTrue(all(c=='chr1' and a>=2000000 and (z<=3000000 or a>=4000000) for c,a,z in x))
    def test_segments(self):
        from src.rd_sample import segments,summarize_segments
        p=segments([('chr1',10000,30000,'DEL','a'),('chr1',20000,40000,'DEL','b')],{'chr1':50000},None)
        dp={w:(d,d) for ws,d in zip(p.values(),(40,20,0,20,40)) for w in ws}
        self.assertEqual([r[-2] for r in summarize_segments(p,dp)],[1,.5,0,.5,1])
    def test_sparse(self):
        from src.rd_sample import fit
        w=('chr1',2000,2100)
        self.assertFalse(fit([w],{w:(40,40)},{w:.5})[0])
    def test_indexed_gc(self):
        from src.rd_sample import gc_index
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'f.fa';p.write_text('>1\nACGT\nGCTN\n')
            Path(str(p)+'.fai').write_text('1\t8\t3\t4\t5\n')
            w=('chr1',2,6)
            self.assertEqual(gc_index(p,[w,('chr1',5,8)]),{w:.75})

class CoreReviewTests(unittest.TestCase):
    def test_grch38_par_edges(self):
        from src.core_review import ploidy_region as f
        self.assertEqual(f('chrX',10000,2781479,'DEL'),'X_PAR1')
        self.assertEqual(f('chrX',2781478,2781480,'DEL'),'X_PAR_boundary')
        self.assertEqual(f('chrX',2781479,2781480,'DEL'),'X_nonPAR')
        self.assertEqual(f('chrY',56887902,57217415,'DUP'),'Y_PAR2')

    def test_coding_half_open(self):
        from src.core_review import overlap
        self.assertFalse(overlap(20,40,'DEL',10,20))
        self.assertTrue(overlap(19,40,'DEL',10,20))
        self.assertFalse(overlap(1,50,'INV',10,20))
        self.assertFalse(overlap(1,50,'INS',10,20))
        self.assertTrue(overlap(10,50,'INS',10,20))

    def test_coding_model(self):
        from src.core_review import load_regions
        table=load_regions({('chr1','ENSG00000186092')})
        self.assertTrue(any((69090,70005) in intervals for intervals in table['chr1','ENSG00000186092'].values()))

    def test_review_not_promoted(self):
        from src.core_review import lane,priority
        r=dict(hold='low_absolute_retention',focus='review',review='',baseline_pass='1')
        g=lane(r,'concordant','core_DEL','C2')
        self.assertEqual(g,'conflict_review')
        self.assertEqual(priority(g,'C2','core_DEL','concordant','dual',False)[0],'conflict_review')
        self.assertEqual(priority('core_AF_pending','C3','core_DEL','concordant','dual',False)[0],'appendix_review')
        self.assertEqual(priority('core_AF_pending','C2','core_DEL','concordant','dual',True)[0],'sample_QC')

    def test_missing_af_and_gc(self):
        from src.core_review import frequency,depth_band
        r=dict(af_conflict='0',baseline_pass='1',match_af='',raw_status='below_screen',grade='U',
               strict_count='0',size='3000',SVTYPE='DEL',gc_status='sparse')
        self.assertEqual(frequency(r),'frequency_unresolved')
        self.assertEqual(depth_band(r,{})[-1],'unavailable')

    def test_support(self):
        from src.core_review import support
        r=dict(PR='4',SR='4',flags='',SVTYPE='DEL',size='14000',CHROM='chr7',overlapping_ids='',
               dual_class='strong',rd_state='supports',genotype_fit='compatible',technical='high_confidence',mask='clear',imprecise='0')
        self.assertEqual(support(r,'below')[0],'concordant')
        self.assertEqual(support(r,'within')[0],'background_review')
        self.assertEqual(support(dict(r,SR=''),'below')[0],'junction_review')
        self.assertEqual(support(dict(r,CHROM='chrX'),'below')[0],'ploidy_review')
        self.assertEqual(support(dict(r,overlapping_ids='a'),'below')[0],'segment_review')
        self.assertEqual(support(dict(r,SVTYPE='DUP'),'below')[0],'background_review')

    def test_group_edges(self):
        from src.core_review import stratify
        self.assertEqual([stratify({'size':str(n)}) for n in [199,200,999,1000,10000,100000]],
                         ['50_199','200_999','200_999','1_10kb','10_100kb','ge100kb'])

class RC21Review(unittest.TestCase):
    def test_mask_interval_boundaries(self):
        from src.locus import overlap
        v=[3,6,9,12,15,17]
        for start in range(21):
            for end in range(start,21):
                truth=sum(any(x<=p<y for x,y in zip(v[::2],v[1::2])) for p in range(start,end))
                self.assertEqual(overlap(v,start,end),truth)

    def test_verified_mask_and_gap(self):
        from src import locus
        self.assertTrue(locus.verify())
        self.assertIn('gap',locus.context(('chrY',30000000,30100000,'DEL','a'))[1])
        self.assertEqual(locus.context(('chr99',10,90,'DEL','a'))[0],'not_assessed')

    def test_ploidy_no_fallback(self):
        from src.locus import fit_ploidy,expected
        def model(x,y):
            return fit_ploidy(dict(auto=[40]*80,chrX=[x]*60,chrY=[y]*30))['model']
        self.assertEqual(model(20,20),'X1Y1_like')
        self.assertEqual(model(40,0),'X2Y0_like')
        self.assertEqual(model(20,0),'unresolved')
        self.assertEqual(expected(('chrX',10000000,10020000,'DEL','a'),model(20,20)),'1')
        self.assertEqual(expected(('chrX',20000,40000,'DEL','a'),model(20,20)),'PAR_review')
        self.assertEqual(expected(('chrY',10000000,10020000,'DEL','a'),model(40,0)),'absent_review')

    def test_gate_new_core(self):
        from src.locus import gate
        row=dict(dual_class='strong',rd_state='supports',genotype_fit='compatible',mask='clear',
                 hold='',focus='low_AF',strict_af='0.002',af_A='0.001',af_conflict='0')
        def call(r=row,area='outside_mask',e='concordant',g='reference_gaps'):
            return gate(r,area,e,g)
        self.assertEqual(call(),'supported')
        self.assertEqual(call(g='missing'),'mask_pending')
        self.assertEqual(call(area='difficult'),'difficult_region')
        self.assertEqual(call(dict(row,dual_class='discordant')),'conflict')
        self.assertEqual(call(dict(row,focus='unresolved')),'frequency_pending')
        self.assertEqual(call(e='rd_missing'),'rd_missing')

    def test_priority_link(self):
        ctx=ct.empty_context();ctx.update(disease='D',sample_qc='pass')
        ctx['panel']=[dict(gene='G',disease='D',source='review',inheritance='AD',mechanism='HI',
                           gene_disease_evidence='strong',hpo=[])]
        key=('chr1',500,10500,'DEL','demo')
        r=dict(gt='0/1',breakpoint_context='clear',technical_tier='high_confidence',depth_evidence='not_assessed')
        for state,tier in [('supported','C1b'),('conflict','C3'),('rd_missing','C2'),('rd_limited','C2'),
                           ('difficult_region','C2'),('mask_pending','C2'),('frequency_pending','C2')]:
            ctx['_loci']={key:{'case_evidence':state}}
            actual=ct.classify(key,r,[('G',1000,9000)],(),[],[],ctx,ct.group_context(ctx)[0],.001,
                               {'G':{'tdr':.9}},'matched')
            self.assertEqual(actual[0],tier)

class NoRecurrenceTests(unittest.TestCase):
    def test_topology_review_protects_specific_evidence(self):
        from src.recurrence import route
        base=dict(technical_flags='',sv_type='DUP',start_1based=500,end_1based=670,depth_evidence='not_assessed',tier='C2',reason='',review_flags='',patient_relevance='disease_group',mechanism_fit='duplication_topology_review',population_af_status='no_match')
        def apply(**updates):
            r=dict(base,**updates)
            route(r,('','','not_assessed'))
            return r
        self.assertEqual(apply()['tier'],'C3')
        self.assertIn('topology_pending',apply()['review_flags'])
        for update in [dict(matched_hpo='HP:1'),dict(reviewed_sources='reviewed'),dict(phase_source='family'),dict(patient_relevance='disease_match'),dict(sv_type='DEL'),dict(end_1based=700),dict(clinvar_hints='hit'),dict(population_af_status='matched')]:
            self.assertEqual(apply(**update)['tier'],'C2')
