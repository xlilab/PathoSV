"""Integrated evidence, preserving legacy input calls and frequency counts."""
from collections import Counter,defaultdict
from bisect import bisect_left,bisect_right
import json,math
from . import rd_sample, dual_rd, background_signal, rd_review, recurrence, adaptive_rd, sv_confidence
from .clinical_triage import rows,eligible_key,technical_key
from .sv_results import read_rows,write_tsv

def interval(value):
    try:
        lo,hi=map(int,value.split(','))
        if lo<=0<=hi:return lo,hi
    except (ValueError,AttributeError):pass
    return 0,0

class Background:
    def __init__(self,source):
        bins=defaultdict(list)
        for r in source:
            a,z=int(r['START']),int(r['END'])
            af=float(r['Background_AF'])
            if not 0<=af<=1:raise ValueError('Invalid population AF')
            if z>a:bins['chr'+r['CHROM'].removeprefix('chr'),r['SVTYPE']].append((a,z,af))
        self.index={}
        for key,b in bins.items():
            b.sort()
            self.index[key]=([r[0] for r in b],b)
    def pair(self,k,info):
        ch,a,z,kind,_=k
        starts,bins=self.index.get((ch,kind),([],[]))
        n=z-a
        left,right=interval(info.get('CIPOS')),interval(info.get('CIEND'))
        pad=100 if kind=='INS' else max(100,n//4,min(n,max(-left[0],left[1])))
        hits=[]
        for x,y,af in bins[bisect_left(starts,a-pad):bisect_right(starts,a+pad)]:
            ratio=min(n,y-x)/max(n,y-x)
            ro=max(0,min(y,z)-max(a,x))/max(n,y-x)
            dx,dy=x-a,y-z
            ci=(left[0]<=dx<=left[1] and right[0]<=dy<=right[1])
            if kind=='INS':
                if abs(dx)>100 or ratio<0.7:continue
                grade='B';method='site_length_only'
            elif kind in ('DEL','DUP','INV'):
                limit=max(50,n//10)
                if not (ro>0.5 and max(abs(dx),abs(dy))<=limit or ro>0.8 or (ci and ro>0.5 and ratio>=0.7)):continue
                grade='A' if kind!='INV' and ro>0.8 and (max(abs(dx),abs(dy))<=limit or ci) else 'B'
                method='orientation_unknown' if kind=='INV' else 'interval_CI' if ci else 'interval_distance'
            else:continue
            hits.append((af,grade,method,x,y,round(ro,5) if kind!='INS' else '',round(ratio,5),dx,dy))
        def best(g):
            return max((h for h in hits if h[1]==g),key=lambda h:(h[0],h[1]=='A',h[5],-abs(h[-2])-abs(h[-1])),default=('', 'U','','','','','','',''))

        return best('A'),best('B')
    def find(self,k,info):
        a,b=self.pair(k,info)
        return a if a[1]=='A' else b

def joint(kind,raw,depth):
    if kind not in ('DEL','DUP'):return 'not_applicable'
    if depth=='conflict':return 'depth_conflict'
    if depth not in ('supports','discordant'):return 'depth_unknown'
    if raw=='not_assessed':return 'recurrence_unavailable_'+depth
    return ('recurrent_' if raw=='recurrent' else 'nonrecurrent_')+depth

def rd_state(tech,local):
    old=tech.get('depth_evidence','not_assessed')
    if 'depth_sources_conflict' in tech.get('technical_flags',''):return 'conflict'
    if local not in ('supports','discordant'):return old if old in ('supports','discordant') else local
    if old in ('supports','discordant') and old!=local:return 'conflict'
    return local

FIELDS=('CHROM START END SVTYPE Call_ID size gt FT technical flags PR SR mask CIPOS CIEND imprecise baseline_pass '
        'strict_count strict_af match_af grade method ref_start ref_end RO size_ratio delta_start delta_end '
        'raw_1kg raw_gtex raw_status protected pc_exon_or_gene whole_gene pc_tdr_gt025 rd_ratio rd_qc rd_state joint review focus').split()

FIELDS.extend('af_A af_B B_method B_start B_end B_RO B_size_ratio B_delta_start B_delta_end af_conflict strict_status original_ratio original_state local_ratio local_state expected_CN expected_RD genotype_fit rd_action integrated_technical'.split())

FIELDS.extend(dual_rd.FIELDS+['background_signal','hold','mechanism_scope'])
FIELDS.extend(rd_sample.FIELDS)
def run(out,vcf,refs,annotation,protected,bam=None,sam=None,lengths=None,mask=None,cached=None,dual_cache=None,fasta=None,cal_cache=None):
    tech={technical_key(r):r for r in read_rows(out/'sv_technical_evidence.tsv')}
    infos={(ch,pos,i,kind):info for ch,pos,i,alt,qual,ft,info,fmt,kind,*_ in sv_confidence.read_vcf(vcf,None)}
    pc,high,whole,targets=adaptive_rd.targets([annotation],protected)
    prot={eligible_key(r) for r in read_rows(protected)}
    old={eligible_key(r):float(r['Background_AF']) for r in read_rows(out/'pathosv_background_af_annotation.txt')}
    counts={(r['CHROM'],int(r['START']),int(r['END']),r['SVTYPE']):int(r['match_count']) for r in read_rows(out/'details/background_match_counts.tsv')}
    raw=recurrence.collect(old,recurrence.DEFAULT)
    # Evaluate all non-recurrent frequency-screened CNVs, plus protected/exonic calls.
    targets.update(k for k,v in old.items() if v<.01 and raw[k][2]!='recurrent' and k[3] in ('DEL','DUP'))
    if cached is None:
        rd,stats=adaptive_rd.measure(out,targets,tech,bam,sam,lengths,mask)
    else:rd,stats=cached
    scores,extras,dual_stats=dual_rd.collect(out,tech,rd,bam,sam,lengths,mask,dual_cache,fasta,cal_cache,old)
    bg=Background(rows(refs['background']))
    records=[];totals=Counter();by_type=defaultdict(Counter)
    for k,value in old.items():
        ch,a,z,kind,i=k
        r=tech.get(k,{})
        info=infos.get((ch,a,i,kind),{})
        exact,fuzzy=bg.pair(k,info)
        match=exact if exact[1]=='A' else fuzzy
        conflict=exact[1]=='A' and fuzzy[1]=='B' and (exact[0]<.01)!=(fuzzy[0]<.01)
        af,grade=match[:2]
        n=counts[k[:4]]
        ratio,qc,local=rd.get(k,(r.get('normalized_depth_ratio',''),r.get('depth_qc','') or 'not_targeted',r.get('depth_evidence','not_assessed')))
        state=rd_state(r,local)
        effective=ratio if local in ('supports','discordant') else r.get('normalized_depth_ratio','')
        model=rd_review.interpret(k,r.get('gt',''),effective,state)
        action=model[-1]
        integrated='review_required' if action in rd_review.HOLD else r.get('technical_tier','')
        dual=scores.get(k,('',)*12+('not_tested' if kind in ('DEL','DUP') else 'not_applicable',qc,''))
        level,why,partners=dual[-3:]
        signal=background_signal.DATA.get(k[:4])
        bg_flag='background_repeated_signal' if signal else ''
        hold=''
        if action in rd_review.HOLD:hold=action
        if level=='uncertain' and state=='supports' and why!='overlap_dosage':hold=hold or 'dual_uncertain'
        if why=='mapq_sensitive':hold=hold or why
        if why in ('gc_disagreement','low_absolute_retention'):hold=why
        if signal:hold=hold or bg_flag
        if conflict:hold=hold or 'af_grade_conflict'
        if hold:integrated='review_required'
        if level=='limited' or why=='overlap_dosage':integrated='limited_evidence' if not hold else integrated
        raw_state=raw[k][2]
        baseline=value<0.01
        quality=r.get('sample_filter') in ('PASS','.','') and r.get('filter')=='PASS' and r.get('technical_tier') in ('high_confidence','exploratory')
        reasons=[]
        if not quality:reasons.append('technical')
        if not baseline:reasons.append('strict_common')
        if af!='' and af>=0.01:reasons.append('possible_common' if grade=='B' else 'similar_common')
        if conflict:reasons.append('af_grade_conflict')
        if action=='gt_review':reasons.append(action)
        if raw_state=='recurrent':reasons.append('recurrent')
        if state in ('discordant','conflict'):reasons.append('depth_review')
        if kind in ('DEL','DUP') and z-a>=100000 and state!='supports':reasons.append('large_depth_unconfirmed')
        if r.get('breakpoint_context')=='masked':reasons.append('mask')
        if set(r.get('technical_flags','').split(';')) & {'opposing_cnv','opposing_cnv_boundary','no_observed_alt_read_support'}:reasons.append('conflict')
        if hold and hold not in reasons:reasons.append(hold)
        scope='topology_only' if kind=='INV' and k in whole else 'breakpoint_review' if kind in ('INV','INS') else 'simple_cnv'
        bucket='review' if reasons else 'low_AF' if grade=='A' and n else 'unresolved'
        vals=(*k,z-a,r.get('gt',''),r.get('sample_filter',''),r.get('technical_tier',''),r.get('technical_flags',''),r.get('pr_alt',''),r.get('sr_alt',''),r.get('breakpoint_context','not_assessed'),info.get('CIPOS',''),info.get('CIEND',''),int('IMPRECISE' in info),int(baseline),n,value if n else '',*match,*raw[k],int(k in prot),int(k in pc),int(k in whole),int(k in high),ratio,qc,state,joint(kind,raw_state,state),';'.join(reasons),bucket)
        vals+= (exact[0],fuzzy[0],*fuzzy[2:],int(conflict),'matched' if n else 'unknown',r.get('normalized_depth_ratio',''),r.get('depth_evidence',''),ratio if k in rd else r.get('local_depth_ratio',''),local if k in rd else r.get('local_depth_evidence',''),*model,integrated)
        vals+=(*dual,bg_flag,hold,scope)
        vals+=extras.get(k,('',)*len(rd_sample.FIELDS))
        records.append(dict(zip(FIELDS,vals,strict=True)))
        for counter in (totals,by_type[kind]):
            counter['af_conflict']+=int(conflict)
            counter['hold']+=int(bool(hold))
            counter['eligible']+=1
            counter['protected']+=int(k in prot)
            counter['sample_filter_failed']+=int(not quality and r.get('sample_filter') not in ('PASS','.',''))
            if not baseline:continue
            counter['screen']+=1
            counter['unmatched']+=int(n==0)
            counter['matched_zero']+=int(n>0 and value==0)
            counter['pc']+=int(k in pc)
            counter['high_tdr']+=int(k in high)
            counter['recurrent']+=int(raw_state=='recurrent')
            counter['possible_common']+=int(af!='' and af>=.01)
            counter[bucket]+=1
            counter['high_tdr_'+bucket]+=int(k in high)
    write_tsv(out/'sv_burden_audit.tsv',FIELDS,records)
    write_tsv(out/'sv_burden_focus.tsv',FIELDS,(r for r in records if r['baseline_pass'] and r['pc_tdr_gt025'] and r['focus']!='review'))
    write_tsv(out/'integrated_candidates.tsv',FIELDS,(r for r in records if r['baseline_pass'] and r['focus']!='review'))
    write_tsv(out/'recurrent_review.tsv',FIELDS,(r for r in records if r['baseline_pass'] and r['review']=='recurrent'))
    stats=dict(dual=dual_stats,background_version=background_signal.VERSION,rd=stats,counts=totals,by_type=by_type,source=refs['background'].name,raw_version=recurrence.VERSION,clinical_effect='review_only_no_promotion',ancestry='not_available_per_record',mask_supplied=bool(mask),gc_corrected=bool(dual_stats['calibration']['bins']),match_policy='max AF per grade, A primary, interval or site proxy only, no allele identity or orientation confirmation')
    (out/'sv_burden.json').write_text(json.dumps(stats,indent=2))
    return stats
