function original_data(raw,data)
% Additional ranges and S-I projections from already computed MatCont branches.
for j=[3,5]
    q=load(fullfile(raw,'hom',sprintf('long%d_60.mat',j)),'x');
    if j==3,ix=61:115;else,ix=54:168;end
    R=q.x(end,ix);S=q.x(1:4:end-2,ix);I=q.x(3:4:end-2,ix);
    assert(max(abs(S(1,:)-S(end,:)))<1e-6 && max(abs(I(1,:)-I(end,:)))<1e-6)
    assert(all(I(:)>0) && all(S(:)>0))
    t=(0:.1:4)';V=zeros(41,5);
    for h=0:4
        other=setdiff(0:4,h); V(:,h+1)=prod((t-other)./(h-other),2);
    end
    low=zeros(size(R));peak=low;
    for u=1:length(R)
        v=I(:,u);z=V*v((1:5)'+4*(0:59));low(u)=min(z(:));peak(u)=max(z(:));
    end
    if j==3
        save(fullfile(data,'range3.mat'),'ix','R','low','peak')
    else
        save(fullfile(data,'range5.mat'),'ix','R','low','peak','S','I')
    end
end
end
