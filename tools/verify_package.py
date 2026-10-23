from pathlib import Path
import hashlib,json,re,urllib.parse,ast,sys,csv
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 manifest=json.loads((ROOT/'validation/PACKAGE_SHA256.json').read_text());errors=[]
 for x in manifest['files']:
  p=ROOT/x['path']
  if not p.is_file() or sha(p)!=x['sha256']:errors.append('payload: '+x['path'])
 raw=json.loads((ROOT/'data/raw_manifest.json').read_text())
 for x in raw:
  if sha(ROOT/x['path'])!=x['sha256']:errors.append('raw: '+x['path'])
 for x in ['README.md','docs/reproduction.md','docs/scope_and_limits.md','materials/README.md','data/README.md']:
  p=ROOT/x
  for dst in re.findall(r'\]\(([^)]+)\)',p.read_text()):
   if '://' in dst or dst.startswith('#'):continue
   dst=urllib.parse.unquote(dst.strip('<>').split('#',1)[0])
   if not (p.parent/dst).exists():errors.append('link: '+x+' -> '+dst)
 for base in ['tools','src/python']:
  for p in (ROOT/base).glob('*.py'):ast.parse(p.read_text(),filename=str(p))
 model=json.loads((ROOT/'config/model.json').read_text());assert abs(sum(model['thickness_m'])-.0066)<1e-12 and model['p0_Pa']==1e7 and model['free_volume_target']==.3
 for n in ['TBBA','PIB']:
  with (ROOT/'reference/cycle1'/f'{n}_peak_incremental_stress.csv').open() as f:
   for row in csv.DictReader(f):
    a,b,c,d=[float(row[x]) for x in ['delta_rr_Pa','delta_phi_Pa','delta_zz_Pa','delta_rz_Pa']];vm=(.5*((a-b)**2+(b-c)**2+(c-a)**2)+3*d*d)**.5
    if abs(vm-float(row['incremental_mises_Pa']))>1e-3:errors.append('tensor subtraction reference: '+n);break
 status=json.loads((ROOT/'validation/reproduction_status.json').read_text());assert status['new_full_macro_cycles_run']==0 and status['physical_validation'] is False
 result={'pass':not errors,'payload_files':len(manifest['files']),'raw_files_checked':len(raw),'errors':errors,'scope':'package hashes, raw exports, guide links, source syntax and reference stress arithmetic; no solver started'}
 print(json.dumps(result,ensure_ascii=False));return 0 if not errors else 1
if __name__=='__main__':sys.exit(main())
