% SQP_SOLVE  Sequential quadratic programming with an exact Hessian.
%
% Used by fishery_sqp.m and epidemics_sqp.m to refine a dynamic-programming
% solution. Solves
%
%     minimize  f(x)   subject to   c(x) = 0,   lb <= x <= ub
%
% USAGE
%   [x,lam,info] = sqp_solve(prob,x0,opts)
% INPUTS
%   prob.objective(x)        -> [f,g]   value and gradient (column) of f
%   prob.objective_hess(x)   -> Hessian of f (sparse); [] if f is linear
%   prob.constraints(x)      -> [c,J]   values (column) and Jacobian (sparse)
%   prob.constraint_hess(x,lam) -> sum_i lam_i * Hessian of c_i (sparse)
%   prob.lb, prob.ub         bounds on x
%   x0                       starting guess (it is clipped to the bounds)
%   opts (optional fields)   tol (1e-8), maxit (500), verbose (true)
% OUTPUTS
%   x      the solution
%   lam    multipliers of c(x) = 0. With the Lagrangian f + lam'*c, lam_i is
%          minus the change in the optimal f per unit change in the right-hand
%          side of c_i(x) = 0: for a dynamics constraint it is a shadow price.
%   info   converged, iterations, constrviolation, f
%
% CONVERGENCE TEST
%   Stops when the total constraint error sum|c| is below tol and the QP model
%   predicts that no step can lower f by more than tol*max(1,|f|): the
%   current x is then optimal to that accuracy. This also handles a starting
%   guess that is already optimal (the QP's own solution is only accurate to
%   about 1e-8, so asking for more is pointless). It also stops, with
%   converged = false, if the line search can make no further progress. The KKT residual is the gradient of the
%   Lagrangian, g + J'*lam, with the components that push a variable
%   against an active bound dropped (they are balanced by the bound).
%
% THE ITERATION
%   At the current x, with multipliers lam:
%     1. Build a quadratic programming (QP) problem for the step d:
%          minimize    g'*d + 1/2 d'*H*d
%          subject to  c + J*d = 0,   lb <= x + d <= ub
%        H = exact Hessian of the Lagrangian f + lam'*c.
%     2. Solve it with quadprog. Its multipliers become the new lam.
%     3. Accept x + d if the merit function f + mu*sum|c| decreases
%        enough. If not, try a second-order correction, then increase the
%        damping delta (see below) and solve the QP again; backtracking
%        along d is the last resort.
%   This is Newton's method on the optimality (KKT) conditions: from a good
%   starting guess (the DP solution) it typically converges in tens to a few
%   hundred iterations.

function [x,lam,info] = sqp_solve(prob,x0,opts)
if nargin < 3, opts = struct; end
tol     = getopt(opts,'tol',1e-9);
maxit   = getopt(opts,'maxit',500);
verbose = getopt(opts,'verbose',true);

lb = prob.lb(:); ub = prob.ub(:);
x  = min(max(x0(:),lb),ub);

% Starting multipliers: the least-squares solution of g + J'*lam = 0
% (zero multipliers would leave out the constraints' curvature from H).
[~,g] = prob.objective(x);  [~,J] = prob.constraints(x);
lam   = -(J*J')\(J*g);
mu    = 1;          % weight of sum|c| in the merit function
rho   = 0;          % convexifying weight, raised only if needed (see below)
delta = 1;          % proximal (damping) weight (see below)
qpopts = optimoptions('quadprog','Algorithm','interior-point-convex', ...
           'Display','off','OptimalityTolerance',1e-12, ...
           'ConstraintTolerance',1e-12,'StepTolerance',1e-15);
if verbose
  fprintf('  iter   objective      max|c|    predicted   max|d|    alpha    delta\n')
end

converged = false;
nstall = 0;
for it = 1:maxit
  [f,g] = prob.objective(x);
  [c,J] = prob.constraints(x);
  H = prob.constraint_hess(x,lam);
  if isfield(prob,'objective_hess') && ~isempty(prob.objective_hess)
    H = H + prob.objective_hess(x);
  end

  % The QP needs a convex quadratic, and H need not be positive definite.
  % Two terms are added to it:
  %  - rho*J'*J does not change the QP's solution: on its feasible set
  %    J*d = -c, so d'*J'*J*d = c'*c is a constant. It does make the
  %    quadratic convex in the directions the constraints restrict. It also
  %    makes the QP harder to solve accurately, so rho starts at 0 and is
  %    raised only when quadprog reports the QP as nonconvex.
  %  - delta*I penalizes long steps (a Levenberg-Marquardt-like damping).
  %    If the step is rejected, delta is raised and the QP is solved again
  %    (a shorter, better-aimed step); when steps are accepted, delta is
  %    lowered, so near the solution it vanishes and the iteration becomes
  %    Newton's method.
  accepted = false;
  for attempt = 1:8
    [d,Hqp,lamqp,flag,rho,delta] = solve_qp(H,g,J,c,x,lb,ub,rho,delta,qpopts);
    if flag < 0, break, end

    % Decrease of f predicted by the QP model for the step d
    pred = -(g'*d + 0.5*d'*H*d);
    % (tested only on the first attempt: a heavily damped step is small
    % because of the damping, not because x is optimal)
    if attempt == 1 && norm(c,1) < tol && pred < tol*max(1,abs(f))
      converged = true;
      break
    end

    % Accept the step if the merit function f + mu*sum|c| decreases enough
    mu    = max(mu,1.1*max(abs(lamqp)));
    merit = @(y) prob.objective(y) + mu*norm(prob.constraints(y),1);
    slope = g'*d - mu*norm(c,1);          % its directional derivative along d
    phi0  = f + mu*norm(c,1);
    if merit(x+d) <= phi0 + 1e-4*slope
      accepted = true;
      break
    end
    % Near the solution a good step can still be rejected because the
    % linearized constraints miss their curvature, so sum|c| grows a little
    % (the Maratos effect). A second-order correction solves the QP again
    % with the constraint error found at x+d.
    cn = prob.constraints(x+d);
    [dsoc,~,fsoc] = quadprog(Hqp,g,[],[],J,-(cn+c),lb-x,ub-x,[],qpopts);
    if fsoc > 0 && merit(x+dsoc) <= phi0 + 1e-4*slope
      d = dsoc;
      accepted = true;
      break
    end
    delta = max(4*delta,1e-4);            % reject: damp more and try again
  end
  if flag < 0
    warning('sqp_solve:qp','quadprog failed (exitflag %d) at iteration %d',flag,it)
    break
  end
  if converged
    lam = lamqp;
    if verbose
      fprintf('  %4d  %12.7f  %9.2e  %9.2e  (converged)\n',it,f,norm(c,inf),pred)
    end
    break
  end

  alpha = 1;
  if ~accepted                            % last resort: backtrack along d
    alpha = 0.5;
    while merit(x+alpha*d) > phi0 + 1e-4*alpha*slope && alpha > 1e-6
      alpha = alpha/2;
    end
  end
  x   = x + alpha*d;
  lam = lam + alpha*(lamqp-lam);
  if accepted && attempt == 1, delta = max(delta/4,1e-10); end
  if alpha < 1e-5, nstall = nstall + 1; else, nstall = 0; end

  if verbose
    fprintf('  %4d  %12.7f  %9.2e  %9.2e  %9.2e  %6.3f  %7.1e\n', ...
            it,f,norm(c,inf),pred,norm(d,inf),alpha,delta)
  end
  if nstall >= 5
    if verbose, fprintf('  no further progress: stopping\n'), end
    break
  end
end

info.converged = converged;
info.iterations = it;
info.constrviolation = norm(prob.constraints(x),inf);
info.f = prob.objective(x);
end

function [d,Hqp,lamqp,flag,rho,delta] = solve_qp(H,g,J,c,x,lb,ub,rho,delta,qpopts)
% Solve the QP subproblem, raising rho (then delta) if quadprog finds it
% nonconvex. Returns the step, the QP Hessian and the constraint multipliers.
n = numel(x);
while true
  Hqp = H + rho*(J'*J) + delta*speye(n);
  Hqp = (Hqp+Hqp')/2;
  [d,~,flag,~,mult] = quadprog(Hqp,g,[],[],J,-c,lb-x,ub-x,[],qpopts);
  if flag ~= -6, break, end               % -6: quadprog found it nonconvex
  if rho < 1e3, rho = max(10*rho,1); else, delta = 10*delta; end
end
lamqp = [];
if flag >= 0
  lamqp = mult.eqlin - rho*c;   % undo the rho*J'*J term's effect on the multipliers
end
end

function v = getopt(opts,name,default)
if isfield(opts,name), v = opts.(name); else, v = default; end
end
