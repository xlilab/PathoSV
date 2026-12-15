from pathlib import Path
import csv,re,gzip,hashlib,math
from html import escape as e
from collections import Counter,defaultdict
def table(p,name):
 limit=csv.field_size_limit()
 try:
  csv.field_size_limit(max(limit,32*1024*1024))
  with (p/(name+'.tsv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
 finally:csv.field_size_limit(limit)
def load(ref,genes):
 ex=defaultdict(dict); ids={}; mane={}; expr=defaultdict(dict)
 def resource(pattern,h):
  p=next(ref.glob(pattern))
  if hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError(pattern+' 校验失败')
  return gzip.open(p,'rt',encoding='utf8')
 with resource('gencode.v26.annotation_exon_info_with_mane.txt.gz','e935b70f38f58f999b4975585d6489324055b2c3e6348cbe0fecc98ba8930aaa') as f:
  next(f)
  for line in f:
   c,cl,x,y,g,i,ty,s,tt,m=line.strip().split('\t')
   if s not in genes:continue
   ids[(s,c)]=g if ids.get((s,c),g)==g else None
   ex[g].setdefault(i,[]).append((int(x),int(y)))
   mane[i]=m
 with resource('55tissues_p10_v26_transcript_tpm_mean.txt.gz','185cfc041dab3ead0aadc6faef99e5cf58dc8743e02c99c0337a0ac60ebce605') as f:
  tissues=next(f).strip().split('\t')[2:]
  for line in f:
   i,g,vals=line.rstrip('\n').split('\t',2)
   if g in ex:expr[g][i]=[float(v) for v in vals.split('\t')]
 return ids,ex,mane,expr,tissues
def model(db,r,tissue):
 ids,ex,mane,expr,ts=db
 s=r['disease_genes'];g=ids[s,r['chromosome']]
 x,y=int(r['start_1based']),int(r['end_1based'])
 a=ex[g];v=expr[g];j=ts.index(tissue)
 if not a or set(a)!=set(v) or not all(math.isfinite(u) and u>=0 for vals in v.values() for u in vals):raise ValueError('transcripts')
 hit={i for i in a if any(b>x and l<y for l,b in a[i])}
 def val(k):
  total=sum(row[k] for row in v.values());num=sum(row[k] for i,row in v.items() if i in hit)
  return num,total,num/total if total else None
 tv={z:val(k) for k,z in enumerate(ts)}
 raw=float(re.search(re.escape(s)+r' TDR ([\d.]+)',r['disease_gene_evidence'])[1])
 if abs(tv[tissue][2]-raw)>0.00000051:raise ValueError('TDR 与源表不一致 '+s)
 order=sorted(v,key=lambda i:-v[i][j])
 return dict(a=a,v={i:v[i][j] for i in v},hit=hit,tv={k:z[:2] for k,z in tv.items()},order=order,mane=mane,r=r)
import json
css="""*{box-sizing:border-box}body{margin:0;background:#eaf0f3;color:#172f46;font:14px/1.55 Arial,'PingFang SC','Noto Sans CJK SC',sans-serif;font-variant-numeric:tabular-nums}header,footer,.row,nav,.cols,.flow,.blocks{display:flex;align-items:center;justify-content:space-between;gap:12px}nav{position:sticky;top:0;background:#112e45;color:white;padding:14px max(12px,calc(50% - 426px));z-index:10;flex-wrap:wrap}a,button{font:inherit;color:inherit;text-decoration:none;cursor:pointer}nav a,button{padding:6px 12px;border:1px solid #8ca3ae;border-radius:6px;background:none}nav a:hover,nav a.active,button:hover{background:#d7f3ec;color:#123749}article{background:white;margin:22px auto;max-width:888px;padding:32px 40px;scroll-margin-top:92px;box-shadow:0 2px 18px #243c5110}header{font-size:13px;border-bottom:2px solid #17374c;padding-bottom:8px}header b{font:bold 22px Arial;letter-spacing:-1px}header b i{color:#00776f;font-style:normal}small,.muted,footer{color:#53697b;font-size:12px}h1,h2,h3,p{margin:0}h1{font-size:26px;line-height:1.35;margin:14px 0 4px}h2{font-size:16px;margin:14px 0 6px;border-top:1px solid #ccd9dd;padding-top:10px}h2 span{color:#00776f;font:700 13px Arial;margin-right:10px}h3{font-size:14px}p{margin:4px 0}strong,.teal{color:#006e68}.tag{font-size:12px;color:#805015;background:#fff3dd;border-radius:4px;padding:4px 8px;vertical-align:middle}.call{margin:10px 0;background:#eaf6f4;padding:10px 14px;border-left:4px solid #008078}.call.warn{background:#fff5e7;border-color:#bb622d}.blocks{align-items:stretch;gap:1px;background:#d6e2e4;margin:10px 0}.blocks>div{background:#f2f6f8;padding:9px 12px;flex:1}.blocks b{font:700 21px Arial;display:block}.blocks small{display:block}.cols>div{flex:1;min-width:0}.flow{justify-content:flex-start;flex-wrap:wrap;gap:6px}.flow b{background:#eef3f7;padding:4px 10px;border-radius:4px;font-size:13px}.flow b:first-child{background:#d8f1ed;color:#00695f}svg{width:100%;display:block;font-family:Arial,sans-serif}details{padding-top:5px}summary{cursor:pointer;font-size:13px;color:#006c69}table{width:100%;border-collapse:collapse;font-size:13px}td,th{padding:5px 8px;text-align:right;border-bottom:1px solid #dbe4ea}td:first-child,th:first-child{text-align:left}th{background:#f0f5f7}tr.sel{background:#e3f6f1}footer{margin-top:14px;padding-top:8px;border-top:1px solid #c9d6dd}.bar{height:9px;background:#e1ebef;margin:4px 0}.bar i{height:100%;display:block;background:#0b8379}.accent{color:#9f471e}.sc{overflow:auto}.sc svg{min-width:590px}.fine{font-size:13px}.segment{display:flex;height:12px;margin:9px 0}.segment i{display:block}.dot{width:10px;height:10px;display:inline-block;margin-right:5px}input{width:100%;padding:8px;margin:5px 0}#controls{display:flex;gap:5px;flex-wrap:wrap}.highlight{color:#006b63;font-weight:bold}.safety{margin-top:10px;background:#f2f5f7;padding:9px 12px;font-size:12px}.num{font:700 22px Arial;color:#006f69}.empty h2{margin-top:25px}.empty p{margin:9px 0}.empty .blocks>div{padding:14px} @media screen and (max-width:680px){article{margin:8px auto;padding:14px}nav{position:static}nav a,button{font-size:12px;padding:5px}h1{font-size:21px}.cols{display:block}.blocks{display:grid;grid-template-columns:1fr 1fr}header{flex-wrap:wrap}.row{flex-wrap:wrap}footer{align-items:flex-start}article{scroll-margin-top:0}}
@page{size:A4;margin:11mm 13mm} @media print{*{print-color-adjust:exact}body{background:white;font-size:12px}article{margin:0;padding:0;box-shadow:none;break-after:page}article:last-child{break-after:auto}nav,details,.screen{display:none!important}.sc{overflow:visible}h1{font-size:23px;margin-top:10px}h2{margin:10px 0 5px;padding-top:7px;font-size:15px}.blocks b{font-size:19px}.call{margin:8px 0}.fine{font-size:12px}small,.muted,.safety,footer{font-size:11px}.flow b{font-size:12px}footer{margin-top:10px}.empty h2{margin-top:17px}}"""
def svg(h,content,w=760):
 return f'<svg viewBox="0 0 {w} {h}" role="img">{content}</svg>'
def tx(x,y,v,col='#29475c',anchor='start',size=12):
 return f'<text x="{x}" y="{y}" fill="{col}" text-anchor="{anchor}" font-size="{size}">{e(str(v))}</text>'
def rect(x,y,w,h,fill):
 return f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h}" fill="{fill}"/>'
def track(c,full=False):
 r,a,v,hit=c['r'],c['a'],c['v'],c['hit']
 x,y=map(int,(r['start_1based'],r['end_1based']))
 l=min(p for i in a.values() for p,q in i);u=max(q for i in a.values() for p,q in i)
 l,u=min(l,x),max(u,y)
 def xx(p):return 155+510*(p-l)/(u-l)
 ids=c['order'] if full else c['order'][:4]
 z=tx(0,13,'ENST   /   * MANE')+tx(155,13,f'{l:,}')+tx(665,13,f'{u:,}',anchor='end')+tx(753,13,'TPM',anchor='end')
 dx=max(1.5,xx(y)-xx(x))
 z+=rect(xx(x),19,dx,19*len(ids)+9,'#fce2d3')+rect(xx(x),19,dx,4,'#b04b20')
 for n,i in enumerate(ids):
  yy=35+n*19;coords=sorted(a[i]);co='#08776e' if i in hit else '#72899c'
  z+=tx(0,yy+4,i+(' *' if c['mane'][i].startswith('MANE') else ''),co)+tx(753,yy+4,'%.3f'%v[i],co,'end')
  z+=rect(xx(coords[0][0]),yy,xx(coords[-1][1])-xx(coords[0][0]),1,co)
  for b,d in coords:
   z+=f'<g><title>{i} · {b:,}–{d:,}</title>'+rect(xx(b),yy-5,max(1.6,xx(d)-xx(b)),10,'#b04b20' if d>x and b<y else co)+'</g>'
 return '<div class="sc">'+svg(28+19*len(ids),z)+'</div>'
def tissues(c,target):
 data=[(k,x,y,x/y if y else None) for k,(x,y) in c['tv'].items()]
 data.sort(key=lambda u:-(u[3] if u[3]!=None else -1))
 j=next(i for i,z in enumerate(data) if z[0]==target)
 z=tx(0,13,'1.0')+tx(0,55,'0.5')+tx(0,98,'0.0')
 for y in [9,51,93]:z+=rect(27,y,727,1,'#cbdce2')
 tr=''
 for i,(k,x,y,v) in enumerate(data):
  sel=k==target;xx=30+i*13.15
  value='%.6f'%v if v!=None else '未评估'
  color='#af4b1f' if sel else '#147d78' if y>=1 else '#a4b7c4'
  z+=f'<g><title>{e(k)} · TDR {value} · TPM {y:.3f}</title>'+rect(xx,93-84*(v or 0),10,84*(v or 0),color)+'</g>'
  tr+=('<tr class="sel">' if sel else '<tr>')+f'<td>{e(k)}</td><td>{x:.3f}</td><td>{y:.3f}</td><td>{value}</td></tr>'
 z+=tx(30+j*13.15+5,107,'▲','#af4b1f','middle',11)
 return '<div class="sc">'+svg(111,z)+'</div><small>55 个组织按 TDR 降序排列。橙色标出当前组织，灰蓝色提示总 TPM &lt; 1，低表达时比值应谨慎解读。</small><details><summary>查询全部组织的分子、分母及 TDR</summary><input placeholder="按组织名筛选，例如 Brain" oninput="for(let r of this.nextElementSibling.querySelectorAll(\'tbody tr\'))r.hidden=!r.cells[0].textContent.toLowerCase().includes(this.value.toLowerCase())"><div class="sc"><table><thead><tr><th>组织</th><th>受影响 TPM</th><th>总 TPM</th><th>TDR</th></tr></thead><tbody>'+tr+'</tbody></table></div></details>'
def blocks(pairs):
 return '<div class="blocks">'+''.join(f'<div><small>{e(k)}</small><b>{e(str(v))}</b></div>' for k,v in pairs)+'</div>'
def title(n,t):return f'<h2><span>0{n}</span>{t}</h2>'
def depth(t):
 keys=['q0','q20']
 if not all(t[q+'_'+p] for q in keys for p in ['left','inside','right']):
  return '<div class="call warn">未提供完整的双口径分段深度。RD 以原始评估状态为准。</div>'
 vals=[[float(t[q+'_'+p]) for p in ['left','inside','right']] for q in keys]
 vmax=max(map(max,vals)) or 1
 z=''
 for i,vs in enumerate(vals):
  z+=tx(0,20+i*31,keys[i].upper())
  for j,v in enumerate(vs):
   pos=34+j*99;h=v*25/vmax
   z+=rect(pos,29+i*31-h,41,h,'#087e73' if j==1 else '#7792a6')+tx(pos+45,20+i*31,f'{v:.2f}')
 return '<div><small>平均深度　　 左侧　　　　　 区间内　　　　 右侧</small>'+svg(63,z,332)+'</div>'

REPORT='PathoSV_clinical_review.html'
LABELS={'high_confidence':'高技术支持','exploratory':'探索性','review_required':'待复核','retain_for_recall':'保留备查','not_assessed':'未评估','not_applicable':'不适用','supports':'支持','limited':'有限支持','discordant':'不一致','uncertain':'不确定','unknown':'未知','no_match':'未匹配','DEL':'缺失','DUP':'重复','INV':'倒位','INS':'插入','BND':'断点','pass':'通过','fail':'未通过'}
def label(v):return LABELS.get(v,v or '未提供')
def number(v):
 try:
  x=float(v)
  if math.isfinite(x):return f'{x:.4f}'
 except (ValueError,TypeError):pass
 return label(v)
def eligible(r):
 return r['sv_type']=='DEL' and bool(re.fullmatch(r'[\w.-]+',r['disease_genes'])) and re.match(re.escape(r['disease_genes'])+r' TDR [0-9]',r['disease_gene_evidence'])
def draw(r,t,target,db,stats):
 g=e(r['disease_genes'] or '未指定疾病基因')
 sv=e(label(r['sv_type']))
 s=f'<h1>{g}　{sv}　<span class="tag">{e(r["tier"])}</span></h1>'
 s+='<div class="muted">'+e(r['sv_id'])+'　·　GT '+e(label(r['gt']))+'　·　'+e(r['caller_id'])+'</div>'
 s+='<div class="call"><b>'+e(label(r['technical_tier']))+'　·　RD '+e(label(r['depth_evidence']))+'</b>　'+e(r['reason'])+'</div>'
 s+=title(1,'断点与测序深度')
 s+='<div class="cols"><div>'+blocks([('成对读段 PR',label(t.get('PR'))),('分裂读段 SR',label(t.get('SR'))),('归一化 RD',number(r['normalized_depth_ratio']))])
 s+='<small>预期 RD '+e(label(t.get('expected_RD')))+'　·　人群频率 '+e(label(r['population_af'] or r['population_af_status']))+'。未匹配不能据此认定罕见。</small></div>'
 if not t:s+='<small>技术表未唯一匹配，未合并附加读段证据。</small>'
 elif r['depth_evidence']=='not_applicable':s+='<small>本事件不适用深度判定。</small>'
 else:
  try:s+=depth(t)
  except (ValueError,KeyError,TypeError):s+='<small>分段深度不完整。</small>'
 s+='</div>'
 c=None
 if eligible(r):
  try:
   c=model(db,r,target)
   chart=track(c)
   extra=track(c,True)
   panel=tissues(c,target)
  except (ValueError,KeyError,IndexError,TypeError,ArithmeticError):
   c=None
   stats['unverified']+=1
 if c:
  stats['verified']+=1
  x,y=c['tv'][target]
  s+=title(2,'缺失与转录本结构')+chart
  s+='<small>依当前组织 TPM 展示前 4 条。橙色带为缺失，橙色方块为重叠外显子。窄外显子设最小显示宽度。</small>'
  s+=f'<details><summary>展开全部 {len(c["order"])} 条转录本</summary>'+extra+'</details>'
  s+=title(3,'组织特异性剂量扰动　·　'+e(target))
  s+=f'<div class="row"><div><strong>{g} TDR　</strong><span class="num">{x/y:.6f}</span></div><div>受影响 TPM {x:.3f} / 总 TPM {y:.3f}</div><small>事件最高 TDR　{e(label(r["max_tdr"]))}</small></div>'
  s+=f'<p class="fine">{len(c["hit"])} / {len(c["a"])} 条转录本与缺失有外显子重叠。参考组织表达加权比例不能直接推断患者表达下降幅度。</p>'+panel
 else:
  s+=title(2,'功能证据')
  s+='<p>'+e(label(r['disease_gene_evidence']))+'</p><p class="muted">事件最高 TDR　'+e(label(r['max_tdr']))+'。该值不代表指定疾病基因的分值。</p>'
  s+='<p>'+('参考信息不足或复算未通过，未绘制跨组织图。' if eligible(r) else '仅对可复核的单疾病基因缺失展示表达加权图。其他类型需结合断点及结构评估。')+'</p>'
 s+=title(4 if c else 3,'疾病关联与复核顺序')
 s+='<div class="flow"><b>'+g+' '+sv+'</b> → <b>遗传方式 '+e(label(r['inheritance']))+'</b> → <b>相位 '+e(label(r['phase']))+'</b></div>'
 diseases=re.findall(re.escape(r['disease_genes'])+r' ([^;]*?) \[disease_group\]',r['disease_gene_sources'])
 if diseases:s+='<p class="fine">疾病组关联示例　'+e(diseases[0])+'（未确认亚型）</p>'
 s+='<p><strong>建议复核　</strong>'+e(label(r['verification']))+'</p>'
 if c:s+='<small>'+e(r['disease_gene_evidence'])+'</small>'
 return s+'<details><summary>原始疾病关联与复核标记</summary>'+e(r['disease_gene_sources'])+'<br>'+e(r['review_flags'])+'</details>'
def render(p,status,review,ref,db=None):
 old=(p/REPORT).read_text(encoding='utf8')
 if '<main id="review091">' in old:raise ValueError('Already rendered')
 rows=table(p,'clinical_sv_review')
 main=[r for r in rows if r['tier'] in ('C1a','C1b','C2')]
 tech=defaultdict(list)
 for item in table(p,'integrated_candidates'):
  tech[tuple(item[k] for k in ('Call_ID','CHROM','START','END','SVTYPE'))].append(item)
 genes={r['disease_genes'] for r in main if eligible(r)}
 if genes and db is None:
  try:db=load(ref,genes)
  except (OSError,ValueError,StopIteration):db=None
 stats=dict(primary=len(main),verified=0,unverified=0)
 pages=[];links=[]
 target=status['tissue']; tiers=Counter(r['tier'] for r in rows)
 for n,r in enumerate(main or [None]):
  heading=e(r['disease_genes'] or r['sv_type']) if r else '复核范围'
  links.append(f'<a href="#item{n}">{n+1}　{heading}</a>')
  meta=' · '.join(e(str(status[k])) for k in ('sample_alias','assembly','tissue','release'))
  h=f'<article id="item{n}"><header><b>Patho<i>SV</i></b><span>结构变异复核　/　{meta}</span></header>'
  h+=f'<p class="muted">复核表 {len(rows)} 项　/　主表 {len(main)} 项　/　附录 C3　{tiers["C3"]} 项　·　C4　{tiers["C4"]} 项　/　实验室质控 {e(label(review.get("sample_qc")))}</p>'
  if review.get('sample_qc')=='fail':h+='<div class="call warn">样本临床质控未通过，请先核实质控问题。</div>'
  if r:
   matched=tech[tuple(r[k] for k in ('caller_id','chromosome','start_1based','end_1based','sv_type'))]
   h+=draw(r,matched[0] if len(matched)==1 else {},target,db,stats)
  else:
   h+='<h1>本次无主表候选</h1><div class="call warn">不能据此排除遗传病因。请结合病例资料与可检测性复查。</div>'
   raw=review.get('raw_recurrence',{})
   h+=title(1,'待复核记录')+blocks([('转出主表',raw.get('recheck','未提供')),('其中背景复现',raw.get('recurrent','未提供')),('隐性单等位附录',review.get('single_ar_appendix','未提供'))])
   h+='<p>不同维度可重叠，计数不可相加。原始背景复现不能单独判定良性或伪影。</p>'
   if '<h2>独立补证' in old:
    section=old.split('<h2>独立补证',1)[1].split('<h2>综合征',1)[0]
    pending=re.findall(r'<b>([^<]+)</b><br>(chr\w+-\d+-\d+-BND)',section)
    if pending:
     h+='<p><strong>疾病组断点待核</strong>　'+'　·　'.join(e(g)+' '+e(sv) for g,sv in pending)+'</p>'
   for ix,(key,caption) in enumerate([('depth_evidence','深度评估范围'),('technical_tier','技术分级分布')],2):
    vals=Counter(v[key] for v in rows)
    h+=title(ix,caption)
    if not vals:h+='<p>复核表无记录。</p>'
    for k,v in vals.items():h+=f'<div class="row"><span>{e(label(k))}</span><b>{v} 项</b></div><div class="bar"><i style="width:{100*v/len(rows):.2f}%"></i></div>'
   h+='<p>未评估和不适用均不代表深度正常。请在完整明细中核对断点、综合征及冲突记录。</p>'
  h+='<div class="safety">'+e(review['conclusion'])+'</div><footer><span>仅供科研辅助复核　·　分流等级不等同于致病分级</span><span>'+str(n+1)+' / '+str(max(len(main),1))+'</span></footer></article>'
  pages.append(h)
 appendix=old[old.index('<h1>'):old.rindex('</html>')]
 style=css+'article{overflow-wrap:anywhere}#full{background:white;max-width:1180px;margin:auto;padding:20px;overflow-wrap:anywhere;scroll-margin-top:95px}#full td,#full th{text-align:left;vertical-align:top}#full .scroll{overflow:auto}#full a{color:#006e68;text-decoration:underline}#full details{margin:10px 0}nav{max-height:20vh;overflow:auto}nav a{overflow-wrap:anywhere} @media print{#full{display:none}article{break-after:auto}article+article{break-before:page}}'
 page=old.split('<style>')[0]+'<style>'+style+'</style><body><nav>'+''.join(links)+'<a href="#full">完整明细与附录</a><button onclick="print()">打印复核摘要</button></nav><main id="review091">'+''.join(pages)+'</main><section id="full">'+appendix+'</section></body></html>'
 temp=p/(REPORT+'.tmp')
 temp.write_text(page,encoding='utf8')
 temp.replace(p/REPORT)
 return stats

