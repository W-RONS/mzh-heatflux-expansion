from pathlib import Path
import argparse,json,subprocess,platform,hashlib
ROOT=Path(__file__).resolve().parents[1]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run-dir',type=Path,required=True);ap.add_argument('--compiler',default='clang');args=ap.parse_args();r=args.run_dir.resolve()
 if (platform.system(),platform.machine())!=('Darwin','arm64'):raise SystemExit('Only macOS arm64 build has been validated; implement and verify the COMSOL ABI before using another platform')
 p=json.loads((r/'inputs/incremental_sc_parameters.json').read_text());b=p['binder'];lines=['/* Frozen updated TBBA SC parameters, SI inputs converted to GPa internally. */']
 def arr(name,x):lines.append('static const double '+name+'['+str(len(x))+']={'+','.join(f'{v:.17g}' for v in x)+'};')
 arr('PHI',p['phi']);arr('KR',[k/1e9 for k in p['K_Pa']]);arr('GR',[g/1e9 for g in p['G_elastic_Pa']]);arr('B',[b['G_infinity_Pa']/1e9,b['G_branch_Pa'][0]/1e9,b['tau_s'][0],b['yield_initial_Pa']/1e9,b['isotropic_linear_hardening_Pa']/1e9,b['isotropic_cubic_hardening_Pa']/1e9])
 for kind in ['AK','AG']:
  for key in ['DC','branch','tau_s']:arr(kind+'_'+key,[k[kind][key] for k in p['phase_kernels']])
 out=r/'work/native';out.mkdir(parents=True,exist_ok=True);header='\n'.join(lines)+'\n';(out/'sc_parameters.h').write_text(header);source=(ROOT/'src/native/tbba_sc_thermal.c').read_text();(out/'tbba_sc_thermal.c').write_text(source)
 lib=r/'models/material/libtbba_sc_thermal.dylib';lib.parent.mkdir(parents=True,exist_ok=True)
 cmd=[args.compiler,'-O2','-std=c11','-dynamiclib','-arch','arm64',str(out/'tbba_sc_thermal.c'),'-o',str(lib)]
 cp=subprocess.run(cmd,capture_output=True,text=True);(r/'logs/native_build.log').write_text(cp.stdout+cp.stderr)
 if cp.returncode:raise SystemExit(cp.returncode)
 report={'library_sha256':hashlib.sha256(lib.read_bytes()).hexdigest(),'header_matches_frozen_parameters':header==(ROOT/'src/native/sc_parameters.h').read_text(),'source_sha256':hashlib.sha256(source.encode()).hexdigest(),'compiler':args.compiler,'built_from_run_parameters':True,'native_COMSOL_validation':False}
 (r/'data/native_build.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
if __name__=='__main__':main()
