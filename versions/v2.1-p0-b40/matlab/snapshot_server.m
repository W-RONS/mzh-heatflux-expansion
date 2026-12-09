function cleanup=snapshot_server(~,~)
% Connect to a separately launched user COMSOL server.
base=getenv('MZH_COMSOL_ROOT');port=str2double(getenv('MZH_COMSOL_PORT'));
assert(isfolder(fullfile(base,'mli')) && isfinite(port) && port>0 && port<=65535);
addpath(fullfile(base,'mli'));mphstart(port);
cleanup=onCleanup(@() com.comsol.model.util.ModelUtil.disconnect());
end
