function hom_extract(raw,data)
% Keep corrected arcs, numerical diagnostics and the period curves.
if ~isfolder(data),mkdir(data);end
source=fullfile(raw,'hom');
fp=fopen(fullfile(data,'refinement.csv'),'w');
fprintf(fp,'kappa,seed_index,mesh,duration,R0,S,E,I,H,unstable,weak_stable,d_start,d_end,proj_start,proj_end,res_inf\n');
for j=[3,5]
 c=load(fullfile(source,sprintf('long%d_60.mat',j)));
 assert(size(c.x,2)==c.N && size(c.f,2)>=c.N)
 a=[(2:c.N)' c.x(end:-1:end-1,2:end)'];
 out=fopen(fullfile(data,sprintf('cycles%d.csv',j)),'w');
 fprintf(out,'index,R0,period\n');fprintf(out,'%d,%.16g,%.16g\n',a');fclose(out);
 for u=1:3
   file=sprintf('hom%d_%d.mat',j,u);
   m=load(fullfile(source,file));copyfile(fullfile(source,file),fullfile(data,file))
   ev=sort(real(m.eigvals),'descend');e=vecnorm(m.orbit(:,[1 end])-m.saddle);
   assert(sum(ev>0)==1 && max(m.orbit(4,:))<100 && min(m.orbit(:))>0);
   row=[m.k m.ix m.nmesh m.duration m.R m.saddle' ev(1:2)' e m.proj m.res];
   fprintf(fp,'%.15g',row(1));fprintf(fp,',%.15g',row(2:end));fprintf(fp,'\n');
 end
end
fclose(fp);
end
