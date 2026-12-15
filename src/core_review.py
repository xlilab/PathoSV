"""Functional prioritization for review. Never modifies AF, genotype or clinical tiers."""
import gzip
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median, quantiles
from .sv_results import read_rows, write_tsv
from .rd_sample import band, mad
from .sv_depth import AUTOSOMES

FILE='coding_review.tsv'
EXT='difficulty hit_classes difficult_fraction case_evidence model baseline_CN nonpar_q0 nonpar_q20 nonpar_qc'.split()
HEADER=('priority next_check ploidy_region review_lane sv_id caller_id region length_group coding_genes whole_genes mane_cds mane_splice '
        'other_cds other_splice top_affected_genes missing_model pattern clinical_route '
        'joint_support junction gt PR SR expected_CN q0_ratio q20_ratio corrected_q20 global_rd_q20 '
        'bg_width bg_n bg_p025 bg_p975 bg_mad bg_direction dual_class dual_reason gc_status '
        'population strict_af af_A af_B raw_status raw_1kg raw_gtex mask focus hold review protected').split()

def key(r):
    return r['CHROM'],int(r['START']),int(r['END']),r['SVTYPE'],r['Call_ID']

def load_regions(wanted):
    table=defaultdict(dict)
    if not wanted:return table
    with gzip.open(Path(__file__).with_name('coding26.tsv.gz'),'rt') as handle:
        for line in handle:
            ch,g,tag,data=line.split('\t')
            if (ch,g) not in wanted:continue
            xs=iter(map(int,data.split(',')))
            start=0; spans=[]
            for delta in xs:
                start+=delta
                spans.append((start,start+next(xs)))
            table[ch,g][tag]=spans
    return table

def overlap(a,z,kind,x,y):
    # Manta POS anchors the first changed base to its right. INS is a site.
    if kind=='INS':return x<=a<y
    if kind in ('INV','BND'):return x<=a<y or x<=z<y
    return a<y and x<z

def annotations(paths, selected):
    genes=defaultdict(set)
    for p in paths:
        if not p.is_file():continue
        for r in read_rows(p):
            k=key(r)
            if k not in selected or r.get('GENE_TYPE')!='protein_coding':continue
            genes[k].add((r['ENSG'],r['SYMBOL'],r['Consequence'],r.get('Top_truncated_trascript_TPM_rank','')))
    table=load_regions({(k[0],g) for k,v in genes.items() for g,*_ in v})
    features={}
    for k,items in genes.items():
        ch,a,z,kind,_=k
        hits=defaultdict(set)
        for g,s,consequence,rank in items:
            model=table.get((ch,g))
            if not model:hits['missing'].add(s)
            for tag,spans in (model or {}).items():
                if any(overlap(a,z,kind,x,y) for x,y in spans):hits[tag].add(s)
            if consequence in ('Overlap exon','Overlap all gene'):
                hits['exon'].add(s)
                if rank in ('1','1.0'):hits['top'].add(s)
                if consequence=='Overlap all gene' and kind in ('DEL','DUP'):hits['whole'].add(s)
        features[k]=hits
    return features

def background(out):
    # Reference spread of individual GC-normalized control windows, not an event CI.
    models={(int(r['width']),int(r['gc_decile'])):float(r['median20'])
            for r in read_rows(out/'rd_calibration.tsv') if r['model_available']=='1'}
    groups=defaultdict(list)
    for r in read_rows(out/'rd_controls.tsv'):
        if not r['gc']:continue
        q0,q20=float(r['q0']),float(r['q20'])
        if q20<10 or q20<.8*q0:continue
        w=band((r['chrom'],int(r['start']),int(r['end'])))
        base=models.get((w,int(10*float(r['gc']))))
        if base:groups[w].append(q20/base)
    return {w:(len(v),*quantiles(v,n=40,method='inclusive')[::38],mad(v)) for w,v in groups.items() if len(v)>=60}

def depth_band(r,ranges):
    n=int(r['size'])
    if r['SVTYPE'] not in ('DEL','DUP') or not 200<=n<100000:return ('',)*5+('outside_scope',)
    width=max(50,n//5) if n<1000 else min(500,n//7) if n<10000 else min(2000,n//10)
    w=band(('',0,width))
    if r['gc_status']!='calibrated' or not r['global_rd_q20'] or w not in ranges:
        return (w,'','','','','unavailable')
    count,lo,hi,spread=ranges[w]
    v=float(r['global_rd_q20'])
    direction='below' if v<lo else 'above' if v>hi else 'within'
    return (w,count,round(lo,5),round(hi,5),round(spread,5),direction)

def support(r,direction):
    flags=set(r['flags'].split(';'))
    reads='missing' if not r['PR'] or not r['SR'] else (
        'dual' if min(int(r['PR']),int(r['SR']))>=3 else 'limited')
    if r['SVTYPE'] not in ('DEL','DUP') or int(r['size'])<200:return 'breakpoint_review',reads
    if r['CHROM'].removeprefix('chr') not in AUTOSOMES:return 'ploidy_review',reads
    if r['overlapping_ids']:return 'segment_review',reads
    if r['dual_class']=='discordant' or r['rd_state'] in ('discordant','conflict') or r['genotype_fit'] in ('boundary','mismatch'):
        return 'discordant',reads
    if r['dual_class']=='not_tested':return 'rd_missing',reads
    if r['dual_class']!='strong':return 'rd_'+r['dual_class'],reads
    if (reads!='dual' or r['technical']!='high_confidence' or r['mask']=='masked'
        or r['imprecise']=='1' or 'low_or_missing_qual_gq' in flags):return 'junction_review',reads
    if r['genotype_fit']!='compatible':return 'gt_review',reads
    if direction in ('outside_scope','unavailable'):return 'background_pending',reads
    return ('concordant' if direction==('below' if r['SVTYPE']=='DEL' else 'above') else 'background_review'),reads

def stratify(r):
    n=int(r['size'])
    return ('lt50' if n<50 else '50_199' if n<200 else '200_999' if n<1000 else
            '1_10kb' if n<10000 else '10_100kb' if n<100000 else 'ge100kb')

def mode(r,whole):
    kind=r['SVTYPE']; gt=r['gt'].replace('|','/')
    if kind not in ('DEL','DUP'):return 'junction_only'
    tags=[]
    if whole:tags.append('whole_gene')
    if r['overlapping_ids']:tags.append('overlap_phase_pending')
    if r['CHROM'].removeprefix('chr') not in AUTOSOMES:tags.append('check_ploidy_PAR')
    elif kind=='DEL':
        tags.append({'1/1':'biallelic_check_CN0','0/1':'het_check_LoF_second_allele_phase',
                     '1/0':'het_check_LoF_second_allele_phase'}.get(gt,'check_GT'))
    if kind=='DUP':tags.append('check_orientation_insertion_site')
    return ';'.join(tags)

def frequency(r):
    if r['af_conflict']=='1':return 'AF_conflict'
    if r['baseline_pass']!='1':return 'strict_common'
    if r['match_af'] and float(r['match_af'])>=.01:return 'similar_common_'+r['grade']
    if r['raw_status']=='recurrent':return 'raw_recurrence'
    if r['grade']=='A' and int(r['strict_count']):return 'low_AF_match'
    return 'frequency_unresolved'

# GRC GRCh38 PAR boundaries converted from 1-based inclusive to BED.
PAR={'X':((10000,2781479),(155701382,156030895)),
     'Y':((10000,2781479),(56887902,57217415))}
def ploidy_region(ch,a,z,kind):
    chrom=ch.removeprefix('chr')
    if chrom in AUTOSOMES:return 'autosome'
    if chrom not in PAR:return 'unknown'
    if kind=='INS':z=a+1
    for i,(x,y) in enumerate(PAR[chrom],1):
        if x<=a<z<=y:return f'{chrom}_PAR{i}'
        if a<y and x<z:return chrom+'_PAR_boundary'
    return chrom+'_nonPAR'

def priority(group,route,region,joint,reads,failed):
    if failed:return 'sample_QC', '先核实样本质控'
    if group=='conflict_review':return 'conflict_review','核查复现、频率和技术冲突，保留原始记录'
    tasks={'segment_review':'查看分段深度及相位',
           'ploidy_review':'核实性染色体倍性、PAR及合子状态',
           'background_pending':'复核背景窗数量及GC可比性',
           'background_review':'复核局部和全样本深度差异',
           'rd_missing':'补充可用比对或核对未测原因',
           'rd_limited':'核查双侧覆盖与基因型',
           'rd_uncertain':'核查覆盖异质性及可比对性',
           'discordant':'复核深度反证与基因型',
           'junction_review':'核对接头和支持读段',
           'gt_review':'核对基因型和拷贝数',
           'breakpoint_review':'复核真实断点及序列',
           'concordant':'核实频率、功能机制及家系证据'}
    task=tasks.get(joint,'逐项核实证据')
    if reads!='dual':task+='，补查PR或SR'
    if route in ('C1a','C1b','C2','syndrome'):return 'clinical_review',task
    if route in ('C3','C4'):return 'appendix_review',task
    if region=='core_DEL':
        if group in ('core_low_AF','core_AF_pending'):return 'joint_review',task
        if joint in ('segment_review','ploidy_review'):return 'special_review',task
        if reads=='dual' and joint in ('rd_missing','background_pending','rd_limited'):
            return 'junction_supported',task
    return 'additional_review',task

def lane(r,joint,region,route,failed=False):
    if failed or r['hold'] or r['focus']=='review' or r['review'] or r['baseline_pass']!='1':
        return 'conflict_review'
    if region=='junction':return 'junction_review'
    if joint!='concordant':return 'evidence_pending'
    if region=='core_DEL':
        return 'core_low_AF' if frequency(r)=='low_AF_match' else 'core_AF_pending'
    return 'mechanism_review'

def build(out,paths,findings=(),extra=(),failed=False,loci=None):
    clinical={(r['sv_id'],r['caller_id']):r['tier'] for r in findings}
    for r in extra:
        if r['queue']=='review':clinical[r['sv_id'],r['caller_id']]='syndrome'
    rows=[]
    for r in read_rows(out/'sv_burden_audit.tsv'):
        k=key(r); sv='-'.join(map(str,k[:4]))
        route=clinical.get((sv,k[4]),'')
        if r['baseline_pass']=='1' or r['protected']=='1' or route:
            rows.append((k,sv,r,route))
    features=annotations(paths,{k for k,*_ in rows})
    ref=background(out)
    counts=Counter(); ordered=[]
    for k,sv,r,route in rows:
        f=features.get(k,defaultdict(set))
        coding=f['MC']|f['MS']|f['AC']|f['AS']
        is_exon=bool(f['exon']) or r['pc_exon_or_gene']=='1'
        protected=r['protected']=='1' or route in ('C1a','C1b','C2','syndrome')
        if not (coding or is_exon or protected):continue
        n=int(r['size']); kind=k[3]
        region=('junction' if kind not in ('DEL','DUP') else
                'core_DEL' if kind=='DEL' and 200<=n<100000 and (is_exon or coding) else
                'coding_DUP' if kind=='DUP' and (is_exon or coding) else
                'large_dosage' if n>=100000 else 'short_event' if n<200 else 'protected_other')
        depth=depth_band(r,ref)
        joint,reads=support(r,depth[-1])
        group=lane(r,joint,region,route,failed)
        genes=[','.join(sorted(s)) for s in (f['exon']|coding,f['whole'],f['MC'],f['MS'],f['AC'],f['AS'],f['top'],f['missing'])]
        order,task=priority(group,route,region,joint,reads,failed)
        local=(loci or {}).get(k,{})
        if local.get('difficulty')=='difficult':
            if order=='joint_review':order='special_review'
            task+='，核实困难区域断点'
        data=[order,task,ploidy_region(*k[:4]),group,sv,k[4],region,stratify(r),*genes,mode(r,f['whole']),route,joint,reads]
        data+=[r[col] for col in HEADER[HEADER.index('gt'):HEADER.index('bg_width')]]
        data+=[*depth,r['dual_class'],r['dual_reason'],r['gc_status'],frequency(r)]
        data+=[r[col] for col in HEADER[HEADER.index('strict_af'):]]
        counts[group]+=1
        rank=(('clinical_review','joint_review','special_review','junction_supported','additional_review','appendix_review','conflict_review','sample_QC').index(order),
              region!='core_DEL',not protected,reads!='dual',
              not (f['MC'] or f['MS']),not coding,not f['top'],k)
        row=dict(zip(HEADER,data,strict=True))
        row.update({k:local.get(k,'') for k in EXT})
        ordered.append((rank,row))
    result=[row for _,row in sorted(ordered,key=lambda q:q[0])]
    write_tsv(out/FILE,HEADER+EXT,result)
    front=[r for r in result if r['region']=='core_DEL']
    write_tsv(out/'core_del_review.tsv',HEADER+EXT,front)
    return dict(priorities=dict(Counter(r['priority'] for r in front)),
                core_retained=sum(r['focus']!='review' for r in front),
                core_dual=sum(r['focus']!='review' and r['junction']=='dual' for r in front),
                events=len(result),core=len(front),lanes=dict(counts),
                core_joint=sum(r['review_lane'].startswith('core_') for r in front),
                core_pending_af=counts['core_AF_pending'],sample_failed=failed)
