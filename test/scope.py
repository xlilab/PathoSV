import json,tempfile,sys
from pathlib import Path
from src import clinical_triage as ct
def verify(k):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)
        case=p/"case.json"
        for disease,hpo,state,gene in [
          ("",[],"no_context",None),("Unknown-disease-XYZ",[],"unmatched",None),
          ("Hereditary ataxia",[],"disease_group","ITPR1"),("MONDO:0100309",[],"disease_group","ITPR1"),
          ("Inherited retinal disease",[],"disease_group",None),
          ("SCA15/16",[],"disease_match","ITPR1"),("SCA29",[],"disease_match","ITPR1"),
          ("",["HP:0001251"],"hpo_only","ITPR1"),
          ("Unknown-disease-XYZ",["HP:0001251","HP:0000510"],"secondary_only","ABHD12"),
          ("MONDO:0012984",[],"disease_match","ABHD12"),("MONDO:0012984",["HP:9999999"],"partial","ABHD12")]:
            case.write_text(json.dumps(dict(assembly="GRCh38",disease=disease,hpo=hpo,sample_qc="pass")))
            ctx=ct.read_case(case,k)
            out=ct.report(p,[],ctx,dict(sample_alias="test",assembly="GRCh38",tissue="Retina",release="0.9.1"),"test",0)
            print(disease,hpo,out["coverage"]["state"],out["coverage"]["matched_genes"],flush=True)
            assert out["coverage"]["state"]==state
            assert out["conclusion"] in (p/ct.REPORT).read_text()
            if gene:
                subset=[e for e in ctx["panel"] if e["gene"]==gene]
                assert subset
                if gene=="ITPR1":
                    assert all(e["mechanism"]=="unknown" and e["dosage_review"]["HI"][0]=="1" for e in subset)
                if len(hpo)==2: assert any(set(hpo)<=set(e["hpo"]) for e in subset)
    print("SCOPE_OK")
if __name__=="__main__": verify(Path(sys.argv[1]))
