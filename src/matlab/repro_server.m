function cleanup=repro_server(r)
session=getenv('REPRO_SESSION');root=getenv('REPRO_COMSOL_ROOT');assert(isfolder(session)&&isfolder(root));
assert(startsWith(char(tempdir),fullfile(session,'tmp')),'MATLAB tempdir mismatch');
prefs=fullfile(session,'prefs');source=getenv('REPRO_PREFS_SOURCE');
if isempty(source),source=fullfile(char(java.lang.System.getProperty('user.home')),'Library','Preferences','COMSOL','v64');end
login=fullfile(source,'login.properties');assert(isfile(login),'Set comsol_preferences_root to your own COMSOL preferences directory containing login.properties');copyfile(login,fullfile(prefs,'login.properties'));
for name={'comsol.prefs','comsolserver.prefs'},f=fopen(fullfile(prefs,name{1}),'w');fprintf(f,'prefs.version=v64\nsecurity.comsol.allowexternallibraries=on\n');fclose(f);end
java.lang.System.setProperty('cs.prefsdir',prefs);
addpath(fullfile(root,'mli'));import com.comsol.model.util.*
q=@(s)[char(39) strrep(char(s),char(39),[char(39) char(34) char(39) char(34) char(39)]) char(39)];
existing=getenv('REPRO_SERVER_PORT');
if ~isempty(existing)
 mphstart(str2double(existing));policy=char(ModelUtil.getPreference('security.comsol.allowexternallibraries'));
 needNative=strcmp(getenv('REPRO_STAGE'),'smoke')||(any(strcmp(getenv('REPRO_STAGE'),{'preload','cycle'}))&&~strcmp(getenv('REPRO_MATERIAL'),'PIB'));
 assert(~needNative||strcmp(policy,'on'),'Your configured server has not allowed external material libraries');cleanup=onCleanup(@() disconnect_only());return
end
pf=fullfile(session,'server.port');log=fullfile(r,'logs',['server_' getenv('REPRO_STAGE') '.log']);
cmd=[q(fullfile(root,'bin','comsol')) ' -tmpdir ' q(fullfile(session,'comsol_tmp')) ' -recoverydir ' q(fullfile(session,'recovery')) ' -configuration ' q(fullfile(session,'configuration')) ' -data ' q(fullfile(session,'workspace')) ' -prefsdir ' q(prefs) ' -np ' getenv('REPRO_THREADS') ' mphserver -login auto -multi off -silent -port 0 -portfile ' q(pf) ' > ' q(log) ' 2>&1 & echo $!'];
[st,txt]=system(cmd);assert(st==0);pid=str2double(strtrim(txt));cleanup=onCleanup(@() stop_server(pid));
tic;while ~isfile(pf)&&toc<90,pause(.5);end;assert(isfile(pf),'COMSOL did not start; inspect server log');mphstart(str2double(strtrim(fileread(pf))));
% LiveLink may write inherited client defaults while connecting. Reload only
% this disposable preference file after that initialization, never global prefs.
for name={'comsol.prefs','comsolserver.prefs'},f=fopen(fullfile(prefs,name{1}),'w');fprintf(f,'prefs.version=v64\nsecurity.comsol.allowexternallibraries=on\n');fclose(f);end
ModelUtil.loadPreferences();policy=char(ModelUtil.getPreference('security.comsol.allowexternallibraries'));writejson(fullfile(r,'logs',['session_policy_' getenv('REPRO_STAGE') '.json']),struct('external_libraries',policy,'temporary_prefs',prefs,'global_preferences_modified',false));
needNative=strcmp(getenv('REPRO_STAGE'),'smoke')||(any(strcmp(getenv('REPRO_STAGE'),{'preload','cycle'}))&&~strcmp(getenv('REPRO_MATERIAL'),'PIB'));
assert(~needNative||strcmp(policy,'on'),'External material permission unavailable in this session; no global or installation policy is changed. See session_policy log.');ModelUtil.showProgress(false);
end
function stop_server(pid),try,com.comsol.model.util.ModelUtil.disconnect;catch,end;if isfinite(pid),system(sprintf('kill %d',pid));end;end

function disconnect_only(),try,com.comsol.model.util.ModelUtil.disconnect;catch,end;end
