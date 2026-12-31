function hom_run(mc,raw)
% Use an absolute MatCont 7.6 path and the output of the equilibrium runs.
out=fullfile(raw,'hom');
long_cycles(mc,raw,out,3,60,164,75);
long_cycles(mc,raw,out,5,60,205,115);
for j=[3,5]
    if j==3, ids=[135 160 160];else, ids=[185 202 202];end
    meshes=[80 80 140];
    for u=1:3
        hom_correct(mc,raw,out,j,ids(u),meshes(u),sprintf('hom%d_%d',j,u));
    end
end
end
