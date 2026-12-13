% RUNNING_SQP  Refine the dynamic-programming solution of the running problem
% with sequential quadratic programming (SQP).
%
% Companion to running_dp.m. Run running_dp.m first: this script starts from
% the DP solution it leaves in the workspace (xpath, upath and the model
% parameters). If they are missing, it runs running_dp.m itself. The SQP
% iteration is in sqp_solve.m (shared with fishery_sqp.m and epidemics_sqp.m).
%
% WHY REFINE?
%   Dynamic programming finds the GLOBAL optimum, but only on its grids: the
%   velocity and energy grids (VN x EN points) and the discrete set of
%   actions (u = 1:0.5:Pmax). Its control therefore jumps between allowed
%   values, and running_dp.m has to plot a moving average of it.
%   SQP has no state grid and treats the control as continuous, so it is far
%   more precise. But it only finds a LOCAL optimum and needs a good starting
%   guess. The two methods complement each other: DP supplies the global
%   structure of the race, and SQP polishes it.
%
% FORMULATION (the same physics and distance stages as running_fun.m)
%   The race of length L is split into M equal segments of length dL = L/M.
%   In segment j the propulsive acceleration p_j is constant and the runner
%   takes a time h_j. With v_j and E_j the velocity and energy at the end of
%   segment j (v_0 = 0, E_0 = E0), the dynamics are solved exactly:
%
%     v_j = p_j/k + (v_{j-1} - p_j/k) exp(-k h_j)                 (velocity)
%     [p_j h_j + (v_{j-1} - p_j/k)(1 - exp(-k h_j))]/k = dL       (distance)
%     E_j = E_{j-1} + sigma h_j - p_j dL                          (energy)
%
%   The energy update is the one in running_fun.m, simplified: the work done
%   per unit mass in segment j is the integral of p_j v dt = p_j dL.
%
%   Unknowns x = [p; h; v; E]  (4M numbers)
%   minimize    sum(h)        (the race time)
%   subject to  the 3M equations above (equality constraints)
%               0 <= p <= Pmax,  h > 0,  v >= 0,  E >= 0   (bounds)
%
%   This is the "simultaneous" form: the states are unknowns too, so every
%   constraint involves only neighbouring segments, and the first and second
%   derivatives are simple closed forms (coded below).
%
% THE SQP ITERATION (in sqp_solve.m, rather than hidden inside fmincon)
%   At the current guess x, with multipliers lam for the 3M equations c(x)=0:
%     1. Build a quadratic programming (QP) problem for the step d:
%          minimize    g'*d + 1/2 d'*H*d
%          subject to  c(x) + J(x)*d = 0,   lb <= x + d <= ub
%        g = gradient of the race time, J = Jacobian of the constraints,
%        H = Hessian of the Lagrangian sum(h) + lam'*c, which here is exact.
%     2. Solve it with quadprog. Its multipliers become the new lam.
%     3. Accept x + d if the merit function race time + mu*sum|c|
%        decreases enough; otherwise damp the step and solve the QP again.
%   This is Newton's method applied to the optimality (KKT) conditions, so
%   starting from the DP solution it converges in tens of iterations.
%   This file supplies only the problem: the race time, the constraints and
%   their first and second derivatives (the local functions at the end).
%   fmincon's own 'sqp' algorithm does the same thing, but it builds up H
%   by BFGS updates in a dense matrix. That needs thousands of iterations
%   here and becomes far too slow beyond about 50 segments.
%
%   Unlike the DP, SQP may choose any p in [0, Pmax], not just the DP's
%   action grid 1:0.5:Pmax.
%
% THE OPTIONAL SMOOTHING PENALTY (epsreg)
%   On the middle (cruise) arc the race time is almost flat with respect to
%   wiggles in p: it is a "singular arc" of the optimal control problem.
%   Newton's method then has little curvature to work with and needs more
%   iterations. A small penalty epsreg*sum(diff(p).^2) supplies curvature
%   and roughly halves the iteration count. It changes the race time by
%   much less than 1 ms, but because the time is so flat it visibly reshapes
%   p and v just before the final arc. It is off by default (epsreg = 0);
%   try 1e-6 to see both effects.
%
% WHAT TO EXPECT IN THE PLOT
%   Keller's three arcs: p = Pmax at the start, a cruise at constant v, and
%   a final arc with E = 0 on which p*v = sigma (so p rises as v falls).
%   Over the last few metres before the final arc, p zig-zags for 2-3
%   segments. This is the true optimum of the discretized problem (the same
%   from different starting guesses). It is a known artifact of direct
%   methods where a singular arc meets a state constraint (here E = 0), and
%   its effect on the race time is negligible.
%
% CHECK FOR CONVERGENCE
%   The problem is solved with M segments and then again with 2M, starting
%   from the M solution. The race time should change very little between
%   the two. Note that E >= 0 is imposed only at the ends of segments. With
%   very few segments (e.g. M = 50 for the 400 m) the energy dips slightly
%   below zero inside the segments of the final arc, and the race time comes
%   out a few ms too fast.

%% 1. Get the DP solution
if ~exist('xpath','var') || ~exist('upath','var')
  fprintf('\nNo DP solution in the workspace: running running_dp.m first\n')
  running_dp
end

Ldp   = D;          % DP stage length (m)
Ndp   = T;          % number of DP stages
Lrace = Ldp*Ndp;    % race distance (m)
v0    = 0;          % initial velocity (same as xinit in running_dp.m)
Einit = E0;         % initial energy (same as xinit in running_dp.m)

M       = 200;      % number of SQP segments (it is then doubled to 2M)
tol     = 1e-9;     % convergence tolerance (see sqp_solve.m)
maxit   = 200;      % maximum number of SQP iterations
verbose = true;     % print one line per SQP iteration
epsreg  = 0;        % weight of the optional smoothing penalty epsreg*sum(diff(p).^2)

% Time the DP runner takes for each stage along its simulated path
xdp  = squeeze(xpath)';            % (Ndp+1) x 2: [velocity energy]
pdp  = upath(:);                   % Ndp x 1: DP control in each stage
hdp  = -running_fun('f',xdp(1:end-1,:),pdp,0,Ldp,k,sigma);
tdp  = sum(hdp);

% The DP value function sampled at the actual starting state (v=0, E=E0).
% Note: J2(1,end,1) in running_dp.m is the value at E = Emax, not at E0.
Jstart = -interp1(E_space,J2(1,:,1),Einit);

fprintf('\nREFINING THE DP SOLUTION WITH SEQUENTIAL QUADRATIC PROGRAMMING\n')
fprintf('Race distance %g m, DP: %d stages of %g m, %d x %d state grid\n', ...
        Lrace,Ndp,Ldp,VN,EN)
fprintf('DP time from the value function at (v,E)=(0,%g): %.3f s\n',Einit,Jstart)
fprintf('DP time along the simulated path:               %.3f s\n',tdp)

%% 2. Solve with SQP at M segments, then at 2M
pstart = pdp;                      % starting control: the DP's
sol = struct([]);
for n = [M 2*M]
  s = solve_sqp(pstart,n,Lrace,v0,Einit,Pmax,k,sigma,tol,maxit,verbose,epsreg);
  sol = [sol s]; %#ok<AGROW>
  pstart = s.p;                    % warm start for the finer grid
  fprintf(['M = %4d: converged = %d, %3d iterations, time = %.4f s ' ...
           '(%+.3f s vs DP path), min E = %.2g, max constraint error = %.1e\n'], ...
          n,s.converged,s.iterations,s.time,s.time-tdp,min(s.E),s.constrviolation)
  fprintf(['          sprint ends at %.1f m (%.2f s), energy runs out at ' ...
           '%.1f m (%.2f s)\n'],s.x_sprint,s.t_sprint,s.x_empty,s.t_empty)
end

%% 3. Plot the DP and SQP solutions against position
s = sol(end);
xs = linspace(0,Lrace,numel(s.p)+1)';     % SQP segment boundaries
xm = (xs(1:end-1)+xs(2:end))/2;           % SQP segment midpoints
xd = (0:Ndp)'*Ldp;                         % DP stage boundaries
xdm = (xd(1:end-1)+xd(2:end))/2;
figure(3); clf
subplot(3,1,1)
plot(xd,xdp(:,1),'-','Color',[0.6 0.6 0.6]); hold on
plot(xs,[v0; s.v],'r-','LineWidth',2)
ylabel('V'); title('Velocity (m/s)')
legend('dynamic programming','SQP refinement','Location','southeast')
set(gca,'FontSize',15)
subplot(3,1,2)
plot(xd,xdp(:,2),'-','Color',[0.6 0.6 0.6]); hold on
plot(xs,[Einit; s.E],'r-','LineWidth',2)
ylabel('E'); title('Energy (m^{2}s^{-2})')
set(gca,'FontSize',15)
subplot(3,1,3)
plot(xdm,pdp,'-','Color',[0.5 0.5 0.5]); hold on
plot(xdm,movmean(pdp,floor(Ndp/20)),'b-','LineWidth',2)
plot(xm,s.p,'r-','LineWidth',2)
ylabel('P'); title('Propulsive acceleration (ms^{-2})')
xlabel('Position (meters)')
legend('DP (raw)','DP (moving mean)','SQP','Location','northeast')
set(gca,'FontSize',15)


%% ---------------------------------------------------------------------------
function s = solve_sqp(pguess,M,L,v0,E0,Pmax,k,sigma,tol,maxit,verbose,epsreg)
% Solve the M-segment problem by SQP, starting from the control pguess
% (piecewise constant on any number of equal segments).
dL = L/M;
Es = E0;                                  % energy scale, so E/Es is O(1)

% Starting guess: average pguess over the new segments, then simulate the
% runner with it so that v, h and E are consistent with that control.
p0 = min(max(resample_control(pguess,M),0.1),Pmax);
[h0,vv0,EE0] = simulate(p0,v0,E0,dL,k,sigma);
x = [p0; h0; vv0; EE0/Es];

lb = [zeros(M,1); 1e-6*ones(M,1); zeros(M,1); zeros(M,1)];
ub = [Pmax*ones(M,1); inf(3*M,1)];
x  = min(max(x,lb),ub);   % the averaged control can overdraw E slightly: clip to E >= 0

prob.objective       = @(y) objective(y,M,epsreg);
prob.objective_hess  = @(y) objective_hessian(M,epsreg);
prob.constraints     = @(y) constraints(y,M,dL,v0,1,Es,k,sigma);   % E_0/Es = 1
prob.constraint_hess = @(y,lam) hessian_lagrangian(y,lam,M,v0,k);
prob.lb = lb;  prob.ub = ub;
if verbose, fprintf('\n  M = %d segments\n',M), end
[x,~,info] = sqp_solve(prob,x,struct('tol',tol,'maxit',maxit,'verbose',verbose));

s.p = x(1:M); s.h = x(M+1:2*M); s.v = x(2*M+1:3*M); s.E = x(3*M+1:4*M)*Es;
s.time = sum(s.h); s.converged = info.converged;
s.iterations = info.iterations; s.constrviolation = info.constrviolation;

% Read the switches off the solution: where the sprint at p = Pmax ends,
% and where the energy store first empties.
t = cumsum(s.h);
j = find(s.p < 0.98*Pmax,1);  if isempty(j), j = M; end
s.x_sprint = (j-1)*dL;  s.t_sprint = sum(s.h(1:j-1));
j = find(s.E < 1,1);          if isempty(j), j = M; end
s.x_empty = j*dL;       s.t_empty = t(j);
end

function H = hessian_lagrangian(x,lam,M,v0,k)
% sum_i lam_i * Hessian of c_i. The energy equations are linear, so only the
% velocity (lam1) and distance (lam2) equations contribute. Each couples
% p_j, h_j and v_{j-1}.
ip = 1:M; ih = M+ip; iv = 2*M+ip;
p = x(ip); h = x(ih); v = x(iv);
vprev = [v0; v(1:M-1)];
a  = exp(-k*h);
q  = vprev - p/k;
l1 = lam(1:M); l2 = lam(M+1:2*M);
Hph = -l1.*a + l2.*(1-a)/k;               % d2/dp dh
Hhh = -k*q.*a.*(k*l1 + l2);               % d2/dh^2
Hhw = a.*(k*l1 + l2);                     % d2/dh dv_{j-1}
j2 = 2:M; jm = 1:M-1;
I = [ip'; ih'; ih'; ih(j2)'; iv(jm)'];
J = [ih'; ip'; ih'; iv(jm)'; ih(j2)'];
V = [Hph; Hph; Hhh; Hhw(j2); Hhw(j2)];
H = sparse(I,J,V,4*M,4*M);
end

function [f,g] = objective(x,M,epsreg)
% Objective: the race time sum(h) plus the small smoothing penalty
% epsreg*sum(diff(p).^2), and its gradient.
p  = x(1:M);
dp = diff(p);
f  = sum(x(M+1:2*M)) + epsreg*sum(dp.^2);
gp = 2*epsreg*([0; dp] - [dp; 0]);
g  = [gp; ones(M,1); zeros(2*M,1)];
end

function H = objective_hessian(M,epsreg)
% Hessian of the smoothing penalty: 2*epsreg*D'*D, D = difference matrix.
Dm = spdiags([-ones(M,1) ones(M,1)],[0 1],M-1,M);
H  = blkdiag(2*epsreg*(Dm'*Dm), sparse(3*M,3*M));
end

function [ceq,Jeq] = constraints(x,M,dL,v0,En0,Es,k,sigma)
% Equality constraints (velocity, distance, energy for each segment) and
% their Jacobian.
ip = 1:M; ih = M+ip; iv = 2*M+ip; iE = 3*M+ip;
p = x(ip); h = x(ih); v = x(iv); E = x(iE);
vprev = [v0; v(1:M-1)];
Eprev = [En0; E(1:M-1)];
a = exp(-k*h);
q = vprev - p/k;

ceq = [ v - p/k - q.*a;                       % velocity
        (p.*h + q.*(1-a))/k - dL;             % distance
        E - Eprev - (sigma*h - p*dL)/Es ];    % energy (scaled by Es)

if nargout > 1
  r1 = (1:M)'; r2 = M+r1; r3 = 2*M+r1;
  j2 = (2:M)'; jm = (1:M-1)';                 % segment j and segment j-1
  I = [r1; r1; r1; r1(j2); ...
       r2; r2; r2(j2); ...
       r3; r3; r3; r3(j2)];
  J = [ip'; ih'; iv'; iv(jm)'; ...
       ip'; ih'; iv(jm)'; ...
       ip'; ih'; iE'; iE(jm)'];
  V = [-(1-a)/k; k*q.*a; ones(M,1); -a(j2); ...
       (h-(1-a)/k)/k; (p+k*q.*a)/k; (1-a(j2))/k; ...
       dL/Es*ones(M,1); -sigma/Es*ones(M,1); ones(M,1); -ones(M-1,1)];
  Jeq = sparse(I,J,V,3*M,4*M);
end
end

function pnew = resample_control(pold,Mnew)
% Average a piecewise-constant control on equal segments over Mnew new
% equal segments of the same race (exact: interpolates its running integral).
pold = pold(:); Mold = numel(pold);
cum  = [0; cumsum(pold)/Mold];
pnew = diff(interp1((0:Mold)'/Mold,cum,(0:Mnew)'/Mnew))*Mnew;
end

function [h,v,E] = simulate(p,v0,E0,dL,k,sigma)
% Run the runner forward under the control p, segment by segment, exactly
% as running_fun.m does (fzero finds the time to cover each segment).
M = numel(p); h = zeros(M,1); v = h; E = h;
vp = v0; Ep = E0;
for j = 1:M
  fun = @(dt) p(j)*dt-(vp-p(j)/k)*(exp(-k*dt)-1)-k*dL;
  h(j) = fzero(fun,[dL/15 dL/0.01]);
  v(j) = p(j)/k+(vp-p(j)/k)*exp(-k*h(j));
  E(j) = Ep+sigma*h(j)-p(j)*dL;
  vp = v(j); Ep = E(j);
end
end
