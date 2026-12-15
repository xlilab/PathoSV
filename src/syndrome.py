"""Offline, exploratory retrieval. Group features never become observed patient HPO terms."""
from collections import Counter,defaultdict

TABLE="syndrome_review.tsv"
FIELDS=("caller_id","sv_id","gene","disease_id","disease","inheritance","genotype","group_features",
        "group_support","tdr","mods","functional_basis","technical_tier","af_status","review","source","queue")

def index(panel,descendants,case):
    terms={}
    for e in panel:
        ids=e.get("disease_aliases",[])
        if ids and ids[0].startswith("MONDO:") and e["hpo"]:
            terms.setdefault(ids[0],set()).update(e["hpo"])
    keys=set(descendants)&terms.keys()
    n=len(keys)
    if n<20:
        return {},{}
    totals=Counter(h for hs in terms.values() for h in hs)
    counts=Counter(h for m in keys for h in terms[m])
    signals={h:(k,n,round(k*len(terms)/(n*totals[h]),2)) for h,k in sorted(counts.items())
             if k>=10 and k/n>=0.1 and k*len(terms)>=10*n*totals[h] and h not in case["excluded_hpo"]}
    broad={h:(k,n,round(k*len(terms)/(n*totals[h]),2)) for h,k in sorted(counts.items())
           if k>=10 and k/n>=0.15 and k*len(terms)>=4*n*totals[h] and h not in case['excluded_hpo']}
    candidates=defaultdict(list)
    for e in panel:
        ids=e.get("disease_aliases",[])
        if not ids or ids[0] not in terms or ids[0] in descendants:continue
        if case["inheritance"] not in ("unknown",e["inheritance"]) and e["inheritance"]!="unknown":continue
        if set(e["hpo"]) & set(case["excluded_hpo"]): continue
        shared=sorted(signals.keys() & set(e["hpo"]))
        if not shared:
            shared=sorted(broad.keys() & set(e['hpo']))
            if len(shared)<2:continue
            e=dict(e,_spectrum=True)
        if shared:candidates[e["gene"].upper()].append((e,shared))
    return {**broad,**signals},dict(candidates)

def screen(context,evidence,merged,counts,background,rows,af_limit,tdr_limit):
    from math import isfinite
    out=[]
    genes=context.get("_extra",{})
    if not genes or context["sample_qc"]=="fail":return out
    spans=defaultdict(list)
    for r in rows:
        if r["SYMBOL"].upper() in genes:
            spans[r["CHROM"],r["SYMBOL"].upper()].append((int(r["START"]),int(r["END"])))
    for key,stats in sorted(merged.items()):
        chrom,start,end,kind,ident=key
        r=evidence.get(key,{})
        if gate(key,r,counts,background,af_limit)!="pass":continue
        count=counts[key[:4]]
        for gene,item in sorted(stats.items()):
            if gene not in genes:continue
            tdr=item.get("tdr")
            if kind in ("INV","INS"):
                if not any(a<point<b for a,b in spans[chrom,gene] for point in ((start,end) if kind=="INV" else (start,))):continue
                basis="intragenic_breakpoint_unconfirmed"
            else:
                if not item["exon_hit"] or tdr is None or tdr<tdr_limit:continue
                basis="exon_overlap_tdr"
            queue="review"
            if kind=="INS" and not item["exon_hit"]:
                queue="appendix_no_exon_evidence"
            if kind in ("DEL","DUP") and end-start>=100000 and r.get("depth_evidence")!="supports":
                queue="appendix_depth_pending"
            for e,shared in genes[gene]:
                if e.get('_spectrum'):
                    if kind not in ('DEL','DUP') or tdr is None or tdr<0.5:continue
                    if kind=='DUP' and r.get('technical_tier')!='high_confidence':continue
                    if e['inheritance']=='XL' or (e['inheritance']=='AR' and r['gt'].replace('|','/')!='1/1'):continue
                review='spectrum_hypothesis' if e.get('_spectrum') else 'group_feature_only'
                if e["inheritance"]=="AR" and r["gt"].replace("|","/") in ("0/1","1/0"):review+=";single_ar_allele"
                support=";".join("%s %d/%d %.2fx"%((h,)+context["_signals"][h]) for h in shared)
                out.append(dict(zip(FIELDS,(ident,f"{chrom}-{start}-{end}-{kind}",gene,e["disease_aliases"][0],
                    e["disease"],e["inheritance"],r["gt"],",".join(shared),support,tdr if tdr is not None else "",
                    item.get("mods") or "",basis,r["technical_tier"],"matched" if count else "no_match",review,e["source"],queue))))
    return sorted(out,key=lambda r:r["queue"]!="review")


def gate(key,r,counts,background,af_limit):
    from math import isfinite
    chrom,start,end,kind,ident=key
    if not 0<end-start<10000000 or kind not in ("DEL","DUP","INV","INS"):return "technical"
    if r.get("filter")!="PASS" or r.get("technical_tier") not in ("high_confidence","exploratory"):return "technical"
    if r.get("sample_filter") not in ("PASS",".","") or r.get("depth_evidence")=="discordant":return "technical"
    if set(r.get("technical_flags","").split(";")) & {"opposing_cnv","opposing_cnv_boundary","depth_sources_conflict","invalid_interval","no_called_alt_genotype"}:return "technical"
    if r.get("breakpoint_context") not in ("clear","not_assessed"):return "technical"
    if r.get("gt","").replace("|","/") not in ("0/1","1/0","1/1","1"):return "technical"
    count=counts.get(key[:4])
    if count is None or count<0:return "frequency"
    if count:
        try:af=float(background.get(key,""))
        except ValueError:return "frequency"
        if not isfinite(af) or not 0<=af<af_limit:return "frequency"
    return "pass"
