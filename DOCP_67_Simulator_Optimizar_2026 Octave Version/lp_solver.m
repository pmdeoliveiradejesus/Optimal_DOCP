function [x,fval,exitflag] = lp_solver(f,A,b,lb)
% min f*x  subject to  A*x >= b,  x >= lb
% Octave: glpk. MATLAB: linprog (interior-point)
% Rows are divided by their largest coefficient: near the pickup the coefficients grow without limit.
% glpk may then stop with a wrong status, so several forms are tried and every solution is checked:
% it must meet the constraints and, by duality, its cost must not be larger than that of the other forms.
s=max(abs(A),[],2); s(s==0)=1; n=numel(f); m=size(A,1); As=A./repmat(s,1,n); bs=b(:)./s; x=[]; fval=NaN; exitflag=-2;
if exist('OCTAVE_VERSION','builtin')
 As(abs(As)<1e-13)=0; best=Inf;
 for form=1:5
  par=struct('msglev',0);
  if form<=2  % dual problem: 14 rows
   if form==2, par.dual=3; end
   [y,fv,err,extra]=glpk([bs;lb(:)],[As' eye(n)],f(:),zeros(m+n,1),[],repmat('S',1,n),repmat('C',1,m+n),-1,par);
   if err~=0 || ~isfield(extra,'lambda') || numel(extra.lambda)~=n, continue, end
   z=extra.lambda(:);
  else        % primal problem
   par.dual=3; if form==4, par.presol=0; end, if form==5, par.dual=1; end
   [z,fv,err,extra]=glpk(f(:),As,bs,lb(:),[],repmat('L',1,m),repmat('C',1,n),1,par); z=z(:);
  end
  if any(isnan(z)), continue, end
  if all(A*z-b(:)>-1e-6) && all(z-lb(:)>-1e-9) && f(:)'*z<best-1e-9, x=z; best=f(:)'*z; fval=best; exitflag=1; end
 end
else
 op=optimoptions('linprog','Algorithm','interior-point','display','off');
 [x,fval,exitflag]=linprog(f,-As,-bs,[],[],lb,[],op);
end
end
