"""Resolve only audited source columns. No fuzzy matching or organ substitution."""
import csv,hashlib
from pathlib import Path
from functools import lru_cache
SHA="34c9aa14e000712641f9afb90b466113ba648115705d9a5fe349000dcd3af4a8"

@lru_cache(None)
def mapping():
    path=Path(__file__).with_name('tissue_mapping.tsv')
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:
        raise ValueError('Tissue manifest mismatch')
    with path.open(encoding='utf8') as f:
        return {r['expression']:r for r in csv.DictReader(f,delimiter='\t')}

def resolve(tissue,columns):
    row=dict(mapping().get(tissue,dict(expression=tissue,match='unverified',mods='')))
    if row['match'] in ('alias','exact') and columns.count(row['mods'])!=1:
        raise ValueError('Missing or ambiguous audited MoDs column for '+tissue)
    if row['match'] not in ('alias','exact'):
        row['mods']=''
    return row
