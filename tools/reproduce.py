#!/usr/bin/env python3
"""Portable, explicit-stage reproduction. Default check never starts a solver."""
from pathlib import Path
import argparse, json, os, shutil, subprocess, sys, uuid, platform, ast
ROOT=Path(__file__).resolve().parents[1]
STAGES=['check','data','fit-pib','check-tbba-fit','fit-tbba','build-library','native-check','build','smoke','preload','cycle','export','figures','sc-pib','fit-pib-electrode','sc-tbba','reduce-tbba']
def prepare_run(path):
    path=path.resolve()
    if path==ROOT or ROOT in path.parents and not path.is_relative_to(ROOT/'work'):
        raise RuntimeError('Generated outputs must be in work/ or an explicit separate output directory')
    for d in ['inputs','data','models/material','plots','logs','work','reports']:(path/d).mkdir(parents=True,exist_ok=True)
    mapping={'model_config.json':ROOT/'config/model.json','PIB_electrode_macro_card.json':ROOT/'materials/PIB/PIB_electrode_macro_card.json','PIB_average_Ogden.json':ROOT/'materials/PIB/PIB_average_Ogden_verified_card.json','PIB_average_Ogden_verified_card.json':ROOT/'materials/PIB/PIB_average_Ogden_verified_card.json','TBBA_joint_candidate.json':ROOT/'materials/TBBA/TBBA_joint_candidate.json','TBBA_updated_linear_SC_card.json':ROOT/'materials/TBBA/TBBA_updated_linear_SC_card.json','incremental_sc_parameters.json':ROOT/'materials/TBBA/incremental_sc_parameters.json','adopted_setup.json':ROOT/'materials/common/adopted_setup.json','parameters.json':ROOT/'materials/PIB/parameters.json'}
    for name,src in mapping.items():
        dst=path/'inputs'/name
        if not dst.exists():shutil.copy2(src,dst)
    for name in ['small_strain_SC.json','updated_SC_receipt.json']:
        dst=path/'data'/name
        if not dst.exists():shutil.copy2(ROOT/'reference/materials'/name,dst)
    return path

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('stage',choices=STAGES,nargs='?',default='check');ap.add_argument('--run-dir',type=Path,default=ROOT/'work/reproduction');ap.add_argument('--config',type=Path,default=ROOT/'config/local.json');ap.add_argument('--execute',action='store_true');ap.add_argument('--reference-figures',action='store_true');ap.add_argument('--material',choices=['both','PIB','TBBA'],default='both');args=ap.parse_args()
    if args.stage=='check':
        for p in (ROOT/'src/python').glob('*.py'):ast.parse(p.read_text(),filename=str(p))
        for p in (ROOT/'tools').glob('*.py'):ast.parse(p.read_text(),filename=str(p))
        for p in (ROOT/'materials').rglob('*.json'):json.loads(p.read_text())
        assert len(list((ROOT/'data/raw').rglob('*.csv')))==10
        forbidden=['/'+'Users/'+'wrs','/'+'Volumes/'+'Data/Matlab-Comsol/calculations']
        bad=[str(p.relative_to(ROOT)) for p in list((ROOT/'src').rglob('*.m'))+list((ROOT/'src').rglob('*.py'))+list((ROOT/'tools').glob('*.py')) if any(x in p.read_text() for x in forbidden)]
        assert not bad, 'Nonportable executable paths: '+str(bad)
        print(json.dumps({'check':'PASS','raw_exports':10,'external_old_project_required':False,'solver_started':False}));return
    if not args.execute:raise SystemExit('Add --execute to run this explicit stage; no work has started')
    run=prepare_run(args.run_dir)
    cfg=json.loads(args.config.read_text()) if args.config.exists() else json.loads((ROOT/'config/environment.example.json').read_text())
    runtime=Path(cfg['runtime_root']);runtime=(ROOT/runtime).resolve() if not runtime.is_absolute() else runtime.resolve();session=runtime/('r'+uuid.uuid4().hex[:10])
    for d in ['tmp','cache','pycache','matplotlib','numba','comsol_tmp','recovery','configuration','workspace','prefs']:(session/d).mkdir(parents=True,exist_ok=False)
    if platform.system()=='Darwin' and len(str(session/'tmp').encode())>75:raise RuntimeError('Configure a shorter runtime_root (on the intended storage volume) before MATLAB startup')
    env=os.environ.copy();env.update(REPRO_ROOT=str(ROOT),REPRO_RUN_DIR=str(run),REPRO_SESSION=str(session),REPRO_COMSOL_ROOT=cfg['comsol_root'],REPRO_THREADS=str(cfg.get('threads',4)),REPRO_PREFS_SOURCE=cfg.get('comsol_preferences_root',''),REPRO_STAGE=args.stage,REPRO_MATERIAL=args.material,REPRO_SERVER_PORT=str(cfg.get('server_port','')))
    for name in ['TMPDIR','TMP','TEMP','TEMPDIR']:env[name]=str(session/'tmp')
    env.update(PYTHONDONTWRITEBYTECODE='1',PYTHONPYCACHEPREFIX=str(session/'pycache'),MPLCONFIGDIR=str(session/'matplotlib'),NUMBA_CACHE_DIR=str(session/'numba'),XDG_CACHE_HOME=str(session/'cache'))
    env['REPRO_REFERENCE_FIGURES']='1' if args.reference_figures else '0'
    env['JAVA_TOOL_OPTIONS']=(env.get('JAVA_TOOL_OPTIONS','')+' -Djava.io.tmpdir='+str(session/'tmp')+' -Dcs.prefsdir='+str(session/'prefs')).strip()
    (session/'OWNER.json').write_text(json.dumps({'run':str(run),'repository':str(ROOT),'stage':args.stage},indent=2)+'\n')
    if args.stage=='fit-pib-electrode':
        for src in (ROOT/'reference/sc_paths/PIB').glob('*.csv'):
            dst=run/'data'/src.name
            if not dst.exists():shutil.copy2(src,dst)
    python={'native-check':'check_native_callback.py','data':'prepare_data.py','fit-pib':'fit_pib_average.py','check-tbba-fit':'check_tbba_fit.py','fit-tbba':'tbba_joint_fit.py','fit-pib-electrode':'pib_energy_fit.py','reduce-tbba':'tbba_reduce_sc.py','figures':'plot_results.py'}
    if args.stage in python:cmd=[sys.executable,str(ROOT/'src/python'/python[args.stage])]
    elif args.stage=='build-library':cmd=[sys.executable,str(ROOT/'tools/build_library.py'),'--run-dir',str(run),'--compiler',cfg['compiler']]
    else:
        prefs_source=Path(cfg.get('comsol_preferences_root') or Path.home()/'Library/Preferences/COMSOL/v64')
        assert (prefs_source/'login.properties').is_file(), 'Configure your COMSOL preference directory'
        shutil.copy2(prefs_source/'login.properties',session/'prefs/login.properties')
        for name in ['comsol.prefs','comsolserver.prefs']:(session/'prefs'/name).write_text('prefs.version=v64\nsecurity.comsol.allowexternallibraries=on\n')
        mq=lambda s:"'"+str(s).replace("'","''")+"'"
        batch='addpath('+mq(ROOT/'src/matlab')+');repro_entry;'
        cmd=[cfg['matlab_executable'],'-sd',str(run),'-logfile',str(run/'logs'/('matlab_'+args.stage+'.log')),'-batch',batch]
    with (run/'logs'/('dispatch_'+args.stage+'.json')).open('w') as f:json.dump({'stage':args.stage,'command':cmd,'run':str(run),'session':str(session),'full_macro_cycle':args.stage=='cycle'},f,indent=2)
    result=subprocess.run(cmd,cwd=run,env=env)
    raise SystemExit(result.returncode)
if __name__=='__main__':main()
