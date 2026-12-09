function msg=solver_diagnostic_message(m,sol)
parts={char(m.sol(sol).getWarningMessage()),char(m.sol(sol).getInformationMessage()),char(m.sol(sol).getErrorMessage())};
tags=cell(m.sol(sol).feature.tags);
for k=1:numel(tags)
 parts=[parts,problems(m.sol(sol).feature(tags{k}))]; %#ok<AGROW>
end
msg=strjoin(parts,' | ');
end
function out=problems(f)
out={};
for tag=reshape(cell(f.problem.tags),1,[])
 p=f.problem(tag{1});out{end+1}=char(p.label); %#ok<AGROW>
 for key=reshape(cell(p.properties),1,[])
  try,out{end+1}=char(p.getString(key{1}));catch,end %#ok<AGROW>
 end
end
try
 for tag=reshape(cell(f.feature.tags),1,[]),out=[out,problems(f.feature(tag{1}))];end %#ok<AGROW>
catch
end
end
