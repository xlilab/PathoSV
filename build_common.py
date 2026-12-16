"""Build the compact aggregate-only GRCh38 research screen."""
from pathlib import Path
import gzip,hashlib,sys,csv,collections,json
root=Path(__file__).resolve().parent
def digest(p):
 return hashlib.sha256(p.read_bytes()).hexdigest()
d={};stats={};label=['gnomAD_SV_2.1_lift38','PathoSV_paper_gnomAD_annotation']
for i,p in enumerate(map(Path,sys.argv[1:])):
 n=bad=0
 with p.open() as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['SVTYPE'] not in ('DEL','DUP'):continue
   a=float(r['Gnomad_AF' if i else 'Background_AF'])
   if not 0<=a<=1:bad+=1;continue
   if a<.01:continue
   key=(r['CHROM'],int(r['START']),int(r['END']),r['SVTYPE'])
   if not key[2]>key[1]>=0:bad+=1;continue
   pair=d.setdefault(key,[0,0])
   pair[i]=max(pair[i],a);n+=1
 stats[label[i]]=dict(input=p.name,sha256=digest(p),rows=n,excluded_invalid=bad)
assert len(stats)==2
p=root/'src/common38.tsv.gz'
with p.open('wb') as h,gzip.GzipFile(fileobj=h,filename='',mode='wb',mtime=0) as out:
 for k,v in sorted(d.items()):
  out.write(('\t'.join(map(str,(*k,*[str(x) if x else '.' for x in v])))+'\n').encode())
stats.update(records=len(d),bytes=p.stat().st_size,sha256=digest(p),columns='chrom start end type gnomAD_v2.1_lifted_AF paper_annotated_AF',assembly='GRCh38',cutoff=0.01)
p.with_name('common38.json').write_text(json.dumps(stats,indent=2)+'\n')
print(stats)
