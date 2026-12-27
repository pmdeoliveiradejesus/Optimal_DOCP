% Optimal coordination of directional overcurrent relays with transient configurations.
% Version of main_optimizer_2026.m for GNU Octave. The LP is solved with glpk (lp_solver.m). It should also run in MATLAB.
% Model, data and convergence criterion are those of main_optimizer_2026.m
clear all; clc; warning('off','all'); addpath('data');
global loadsflag Dmin Co upperbound lowerbound nr bdat ldat K Rf Ip Sbase Vbase Zbase Ibase econv itermax tdat nlf reversest linenumber back main dictiolines dictiorelays
%% Select test case
case_eightbus_optimization_data; % Braga Test Case
%case_eightbus_optimization_data_IBR; % 100 % GFM (this file uses the curve EEEI)
%case_eightbus_optimization_data_IBR2; % 100 % GFM + a synchronous condenser at each plant
%case_eightbus_optimization_data_IBR3; % 100 % GFM + one synchronous condenser at bus 8 (2)
nrf=100;       % relevant faults per line
nf=100;        % faults per line in the evaluation
loadsflag=1;   % 1: loads as shunt admittances
reply2='y';    % 'y': prefault load flow, 'n': 1.0 pu
ncase=0; maxit=30; t0=now*86400;
hs=(1:nrf)/(nrf+1); hs(1)=lowerbound; hs(end)=upperbound;
%% Objective function: primary times for near-end faults
xx=[lowerbound upperbound]; f=zeros(1,nr);
for kk=1:2
 index3=run_shortcircuit_optimizer(xx(kk)*ones(1,nlf),reply2);
 for ii=kk:2:nr, jj=find(index3(:,3)==ii); f(ii)=index3(jj(1),13); end
end
%% Iterations: the tripping sequence, and with it the matrix B, depends on the dials D
for i=1:maxit
 B=[];
 for k=1:nrf
  [halfSm2,S,Sx,Mx,Case,nlfx,Cox,Tix,Tq,index,nrx,Iq,Ipback,Ipq,Ipp,Ii,Ij,Iip,Ijp,Ipi,Ipj,CaseType,distance,Bcoord]=run_classification_Bcoord(hs(k),ncase,reply2,nlf,D,Ip,K);
  B=[B;Bcoord];
 end
 [Dsol,FVAL,EXITFLAG]=lp_solver(f,B,ones(size(B,1),1)*Co,ones(nr,1)*Dmin);
 if EXITFLAG<=0, error('The LP has no solution'); end
 Bast2=[];
 for k=1:nrf, Bast2=[Bast2;run_classification_Verifier(hs(k),ncase,reply2,nlf,Dsol,Ip,K)]; end
 econverg=abs(sum(Bast2(:))-sum(B(:)));
 fprintf('iteration %d: OF = %.6f s, %d constraints, change of B = %.3g\n',i,FVAL,size(B,1),econverg); 
 D=Dsol;
 if econverg<1e-9, disp('Converged! Tripping sequence is correct!'); break; end
end
if econverg>=1e-9, disp('NOT CONVERGED'); end
Dsim=Dsol(:)'; Bopt=B;
main_simulator_2026_octave   % evaluation, same report as in MATLAB
%% Results
slack=Bopt*Dsol(:)-Co;
fprintf('Smallest separation time in the constraints: %.6f s. Active constraints: %d\n',min(slack)+Co,sum(slack<1e-7));
fprintf('\nrelay  relay(paper)     D\n'); fprintf('%4d %10d %12.6f\n',[1:nr; dictiorelays(2,:); Dsim]);
fprintf('Objective function %.6f s. Total time %.0f s\n',FVAL,now*86400-t0);
dlmwrite('results_octave_D.csv',[(1:nr)' dictiorelays(2,:)' Dsim'],'delimiter',',','precision','%.10g');
if nlf==7 % short-circuit ratio at the buses of the plants
 [Icc,mIcc,XR,Isources]=run_SCRcalc(nlf,reply2); fprintf('SCR %.4f %.4f, fault current %.4f %.4f kA\n',mIcc*sqrt(3)*Vbase/150,mIcc);
end
