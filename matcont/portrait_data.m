function portrait_data(raw,data)
% Save S and I nodes of all corrected cycles, excluding Hopf predictors.
for j=4:5
 a=load(fullfile(raw,sprintf('lc%d.mat',j)),'x');
 R=a.x(end,2:end);S=a.x(1:4:end-2,2:end);I=a.x(3:4:end-2,2:end);
 assert(max(abs(S(1,:)-S(end,:)))<1e-6 && max(abs(I(1,:)-I(end,:)))<1e-6)
 save(fullfile(data,sprintf('portrait%d.mat',j)),'R','S','I','-v7')
end
end
