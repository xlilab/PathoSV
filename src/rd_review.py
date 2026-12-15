"""Conservative internal review of simple diploid copy-number models."""
def interpret(key,gt,ratio,state):
    ch,a,z,kind,_=key
    if kind not in ('DEL','DUP'):return ('','','not_applicable','')
    gt=gt.replace('|','/')
    cn=expected=''
    fit='unassessed'
    if ch.removeprefix('chr') in {str(i) for i in range(1,23)} and gt in ('0/1','1/0','1/1'):
        cn=2+(-1 if kind=='DEL' else 1)*gt.count('1')
        expected=cn/2
        if state in ('supports','discordant') and ratio not in (None,''):
            # Nearest integer CN under a simple diploid model, no calibrated probability.
            d=abs(float(ratio)-expected)
            fit='compatible' if d<.25 else 'boundary' if d==.25 else 'mismatch'
    size=z-a
    if state=='conflict':action='source_conflict'
    elif size<200:action='breakpoint_only'
    elif state=='discordant':
        action='large_conflict' if size>=100000 else 'recheck_structure' if size>=1000 else 'short_caution'
    elif state=='supports' and fit in ('mismatch','boundary'):action='gt_review'
    elif size>=100000 and state!='supports':action='pending_large'
    else:action=''
    return cn,expected,fit,action

HOLD={'large_conflict','source_conflict','recheck_structure','gt_review','pending_large'}
def apply(r,q):
    action=q['rd_action']
    if q['rd_state'] in ('supports','discordant','conflict'):
        r['depth_evidence']=q['rd_state']
        if q['rd_qc']=='measured' and q['rd_state']!='conflict':r['normalized_depth_ratio']=q['rd_ratio']
    if q['af_conflict']=='1':
        r['review_flags']=','.join(filter(None,[r['review_flags'],'af_grade_conflict']))
        r['reason']+='；精确与模糊背景频率分层不一致，核对等位结构'
    if not action:return
    r['review_flags']=','.join(filter(None,[r['review_flags'],action]))
    r['routing']=action if r['routing']=='unchanged' else r['routing']+','+action
    r['reason']+='；'+dict(source_conflict='深度来源冲突',large_conflict='大型简单拷贝数模型与深度矛盾',recheck_structure='局部深度反证，核实断点与复杂结构',short_caution='短片段深度仅辅助，核对断点',gt_review='深度方向支持，基因型剂量需核实',pending_large='大型区间深度待核',breakpoint_only='以断点证据为主')[action]
    if action in HOLD:
        r['technical_tier']=q['integrated_technical']
        if r['tier'] in ('C1a','C1b','C2'):
            r['tier']='C4' if action=='large_conflict' else 'C3'

def gaps(fasta):
    """Non-ACGT sequence in primary contigs, BED coordinates. Prepare once."""
    import re
    other=re.compile(b'[^ACGTacgt]+')
    chrom=None
    with fasta.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                chrom=line[1:].split()[0].decode()
                pos=0
                if chrom not in {'chr'+str(i) for i in range(1,23)}|{'chrX','chrY'}:chrom=None
            elif chrom:
                seq=line.strip()
                for m in other.finditer(seq):yield chrom,pos+m.start(),pos+m.end()
                pos+=len(seq)

def gap_bed(fasta,path):
    last=None
    with path.open('x') as f:
        for ch,a,b in gaps(fasta):
            if last and last[:1]==(ch,) and last[2]==a:last=(ch,last[1],b)
            else:
                if last:print(*last,sep='\t',file=f)
                last=(ch,a,b)
        if last:print(*last,sep='\t',file=f)
