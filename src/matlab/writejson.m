function writejson(p,x)
f=fopen(p,'w','n','UTF-8');assert(f>0);cl=onCleanup(@() fclose(f));fprintf(f,'%s',jsonencode(x,PrettyPrint=true));
end
