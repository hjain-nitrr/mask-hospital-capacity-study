function out=mask_mc
out={[],@rhs,@jac,@jacp,@hess,[],@third,[],[],@target};
end
function f=rhs(~,x,R,k)
S=x(1); E=x(2); I=x(3); H=x(4);
m=R*.81*(.281+100*k)/1200;
u=m*S*I; v=k*(100-H)*I;
f=[15-u+.021*I+.00251*H-.01*S;u-.81*E;.8*E-.281*I-v;v-.012535*H];
end
function J=jac(~,x,R,k)
m=R*.81*(.281+100*k)/1200; S=x(1);I=x(3);D=k*(100-x(4));
J=[-m*I-.01 0 .021-m*S .00251;m*I -.81 m*S 0;0 .8 -.281-D k*I;0 0 D -.012535-k*I];
end
function J=jacp(~,x,R,k)
g=.81*x(1)*x(3)/1200;d=(100-x(4))*x(3);
J=[-g*(.281+100*k) -g*100*R;g*(.281+100*k) g*100*R;0 -d;0 d];
end
function H=hess(~,~,R,k)
m=R*.81*(.281+100*k)/1200; H=zeros(4,4,4);
H(:,1,3)=[-m;m;0;0];H(:,3,1)=H(:,1,3);
H(:,3,4)=[0;0;k;-k];H(:,4,3)=H(:,3,4);
end
function Q=third(varargin)
Q=zeros(4,4,4,4);
end
function val=target(~,~,R,k)
if k<.005
    val=R-1.07;
else
    val=(R-.6909699440604458)*(R-.8067134454540823);
end
end
