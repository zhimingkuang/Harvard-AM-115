% EPIDEMICS_SQP  Refine the dynamic-programming solution of the epidemics
% (social distancing) problem with sequential quadratic programming (SQP).
%
% Companion to epidemics_dp.m. Run epidemics_dp.m first: this script starts
% from the DP solution it leaves in the workspace (xpath, upath and the
% model). If they are missing, it runs epidemics_dp.m itself. The SQP
% iteration is in sqp_solve.m.
%
% WHY REFINE?
%   Dynamic programming finds the GLOBAL optimum, but only on its grids: the
%   (S, I) grid and the five distancing levels u = 0:0.25:1. SQP has no state
%   grid and treats u as continuous. It finds only a LOCAL optimum and needs
%   a good starting guess, which the DP solution supplies.
%
% FORMULATION (the same time steps, dynamics and costs as epidemics_fun.m)
%   With r_k = a(1-u_k) S_{k-1}/N (the infection rate per infected person)
%   and W_k = the number of people infected during step k:
%     minimize    sum( 0.02 dt u_k + W_k )        (economic + human cost)
%     subject to  S_k = S_{k-1} - W_k
%                 I_k = I_{k-1} * G_k,                         k = 1..T
%                 umin <= u_k <= umax,  Smin <= S_k <= Smax,  Imin <= I_k <= Imax
%   with S_0, I_0 given by xinit. epidemics_dp.m's setting Iupdate chooses
%   the time step (see epidemics_fun.m):
%     'euler':  W_k = dt r_k I_{k-1},          G_k = 1 + dt(r_k - b)
%     'exact':  W_k = r_k I_{k-1} (exp(dt(r_k-b)) - 1)/(r_k - b),
%               G_k = exp(dt(r_k - b))
%
%   The infected population falls to 1e-5 and below under distancing, so
%   changes in I that are tiny in absolute terms are large in relative
%   terms, and SQP's linearization of the I equation is poor. The unknowns
%   are therefore u_k, S_k and y_k = ln(I_k), and the I equation becomes
%   y_k = y_{k-1} + ln(G_k): almost linear for 'euler' and exactly linear in
%   r_k for 'exact'. This is the same discrete model, only written in
%   different unknowns. (G_k >= 1 - b dt > 0, so the log is always defined.)
%
% WHAT TO EXPECT
%   The DP's grid of I values has spacing (Imax-Imin)/IN = 0.001, which is
%   far too coarse once distancing has pushed I below 0.001, so the DP
%   solution is rough and SQP improves it substantially. (The DP's own
%   value function and its simulated path disagree for the same reason.)
%
%   With Iupdate = 'euler', the refined u CHATTERS, switching between 0 and
%   1 from one step to the next. This is the true optimum of the discrete
%   model, not a solver failure: over one step, I is multiplied by
%   1 + dt(a(1-u)S/N - b). Its logarithm is concave in u, so alternating
%   u = 0 and u = 1 suppresses the epidemic more than a steady u with the
%   same average (economic) cost (Jensen's inequality). With a*dt = 1.39 the
%   effect is large: the saving over the DP is about 16% with dt = 0.5 and
%   5% with dt = 0.1. In continuous time the growth rate is linear in u and
%   the advantage disappears. The order of the on/off steps hardly matters,
%   so there are many chattering solutions with nearly equal cost; SQP
%   creeps between them and can need several hundred iterations, and tiny
%   changes (even rounding) can change which one it finds (cost 0.640-0.644
%   for the default settings).
%   With Iupdate = 'exact', ln(G) is linear in u, the chattering goes away,
%   SQP converges in a few tens of iterations, and u stays near the level
%   that holds I steady, 1 - b N/(a S) = 0.75, before distancing is lifted
%   towards the end of the horizon.
%
%   The problem is not convex, so SQP's answer is a local optimum near the
%   DP's. The DP is what makes it trustworthy as the global one.

%% 1. Get the DP solution
if ~exist('xpath','var') || ~exist('upath','var')
  fprintf('\nNo DP solution in the workspace: running epidemics_dp.m first\n')
  if ~exist('fundefn','file')        % epidemics_dp.m assumes CompEcon is on the path
    path(['./CompEcon-master/CEtools;' './CompEcon-master/CEdemos'],path);
  end
  epidemics_dp
end

if ~exist('Iupdate','var'), Iupdate = 'euler'; end   % older epidemics_dp.m
umin = min(model.actions);  umax = max(model.actions);
Xdp  = squeeze(xpath)';            % (T+1) x 2: [S I] along the DP path
Udp  = upath(:);                   % T x 1: DP distancing level
S0   = Xdp(1,1);  I0 = Xdp(1,2);
Cdp_path = -sum(epidemics_fun('f',Xdp(1:end-1,:),Udp,0,dt,a,b,N,Smin,Smax,Imin,Imax,Iupdate));
Cdp_J    = -interp2(I_space',S_space,J2(:,:,1),I0,S0);

fprintf('\nREFINING THE DP SOLUTION WITH SEQUENTIAL QUADRATIC PROGRAMMING\n')
fprintf('%d time steps of %g weeks (''%s'' update), %d x %d (S,I) grid, %d distancing levels\n', ...
        T,dt,Iupdate,numel(S_space),numel(I_space),numel(model.actions))
fprintf('DP cost from the value function at (S,I) = (%g,%g): %.6f\n',S0,I0,Cdp_J)
fprintf('DP cost along the simulated path:                  %.6f\n',Cdp_path)

%% 2. Solve with SQP, starting from the DP path
y0 = log(I0);
md = struct('T',T,'dt',dt,'a',a,'b',b,'N',N,'S0',S0,'y0',y0,'Iupdate',Iupdate);
prob.objective       = @(z) epi_objective(z,md);
prob.objective_hess  = @(z) epi_hess(z,ones(T,1),zeros(T,1),md);
prob.constraints     = @(z) epi_constraints(z,md);
prob.constraint_hess = @(z,lam) epi_hess(z,lam(1:T),-lam(T+1:2*T),md);
prob.lb = [umin*ones(T,1); Smin*ones(T,1); log(max(Imin,realmin))*ones(T,1)];
prob.ub = [umax*ones(T,1); Smax*ones(T,1); log(Imax)*ones(T,1)];
zdp = [Udp; Xdp(2:end,1); log(max(Xdp(2:end,2),realmin))];

tic
[z,lam,info] = sqp_solve(prob,zdp,struct('verbose',true,'maxit',1000));
Usqp = z(1:T);  Ssqp = [S0; z(T+1:2*T)];  Isqp = [I0; exp(z(2*T+1:3*T))];
Csqp = info.f;
fprintf(['SQP: converged = %d, %d iterations (%.1f s), cost = %.6f ' ...
         '(%+.6f vs DP path, %+.2f%%), max constraint error = %.1e\n'], ...
        info.converged,info.iterations,toc,Csqp,Csqp-Cdp_path, ...
        100*(Csqp-Cdp_path)/Cdp_path,info.constrviolation)
fprintf(['     peak infected: DP %.4f, SQP %.4f;  ever infected: ' ...
         'DP %.4f, SQP %.4f\n'],max(Xdp(:,2)),max(Isqp), ...
        1-Xdp(end,1),1-Ssqp(end))

%% 3. Plot the DP and SQP solutions
time = (0:T)*dt;  tm = (time(1:end-1)+time(2:end))/2;
figure(2); clf
subplot(3,1,1)
plot(time,Xdp(:,1),'-','Color',[0.6 0.6 0.6]); hold on
plot(time,Ssqp,'r-','LineWidth',2)
ylabel('S'); title('Susceptible population')
legend('dynamic programming','SQP refinement','Location','northeast')
set(gca,'FontSize',15)
subplot(3,1,2)
plot(time,Xdp(:,2),'-','Color',[0.6 0.6 0.6]); hold on
plot(time,Isqp,'r-','LineWidth',2)
ylabel('I'); title('Infected population')
set(gca,'FontSize',15)
subplot(3,1,3)
plot(tm,Udp,'.-','Color',[0.6 0.6 0.6]); hold on
plot(tm,Usqp,'r-','LineWidth',2)
ylabel('u'); title('Social distancing measure')
xlabel('Time (weeks)')
set(gca,'FontSize',15)


%% ---------------------------------------------------------------------------
% Model functions. Each step k depends on u_k and the previous state
% (S_{k-1}, y_{k-1}) through r_k = a(1-u_k) S_{k-1}/N. The people infected in
% the step are W_k = I_{k-1} F(r_k), and ln I grows by ell(r_k):
%   'euler':  F(r) = dt r,                     ell(r) = ln(1 + dt(r - b))
%   'exact':  F(r) = dt r phi(dt(r - b)),      ell(r) = dt(r - b)
% with phi(x) = (exp(x)-1)/x. Derivatives follow by the chain rule from F',
% F'', ell', ell'' and r_u = -a S/N, r_S = a(1-u)/N, r_uS = -a/N.

function P = parts(z,md)
T = md.T; dt = md.dt; a = md.a; b = md.b; N = md.N;
u = z(1:T); S = z(T+1:2*T); y = z(2*T+1:3*T);
P.Sp = [md.S0; S(1:T-1)];  yp = [md.y0; y(1:T-1)];
P.Ip = exp(yp);
r    = a*(1-u).*P.Sp/N;
P.ru = -a*P.Sp/N;  P.rS = a*(1-u)/N;  P.ruS = -a/N;
switch md.Iupdate
case 'euler'
  q    = 1 + dt*(r - b);
  F    = dt*r;      F1 = dt*ones(T,1);  F2 = zeros(T,1);
  P.L  = log(q);    P.L1 = dt./q;       P.L2 = -dt^2./q.^2;
case 'exact'
  [ph,ph1,ph2] = phi(dt*(r - b));
  F    = dt*r.*ph;
  F1   = dt*ph + dt^2*r.*ph1;
  F2   = 2*dt^2*ph1 + dt^3*r.*ph2;
  P.L  = dt*(r - b);  P.L1 = dt*ones(T,1);  P.L2 = zeros(T,1);
end
P.F2 = F2;  P.F1 = F1;
P.W  = P.Ip.*F;                   % people infected in step k  (dW/dy = W)
P.Wu = P.Ip.*F1.*P.ru;            % dW/du_k
P.WS = P.Ip.*F1.*P.rS;            % dW/dS_{k-1}
end

function [ph,ph1,ph2] = phi(x)
% phi(x) = (exp(x)-1)/x and its first two derivatives; a Taylor series
% near x = 0, where the closed forms lose accuracy to cancellation.
ex  = exp(x);
ph  = expm1(x)./x;
ph1 = (x.*ex - expm1(x))./x.^2;
ph2 = (x.^2.*ex - 2*x.*ex + 2*expm1(x))./x.^3;
s = abs(x) < 0.1;  xs = x(s);
ph(s)  = 1 + xs/2 + xs.^2/6 + xs.^3/24 + xs.^4/120 + xs.^5/720;
ph1(s) = 1/2 + xs/3 + xs.^2/8 + xs.^3/30 + xs.^4/144 + xs.^5/840;
ph2(s) = 1/3 + xs/4 + xs.^2/10 + xs.^3/36 + xs.^4/168 + xs.^5/960;
end

function [f,g] = epi_objective(z,md)
% total cost sum(0.02 dt u + W)
T = md.T; P = parts(z,md);
f = sum(0.02*md.dt*z(1:T) + P.W);
k2 = (2:T)';
gS = zeros(T,1); gS(k2-1) = P.WS(k2);       % W_k depends on S_{k-1}
gy = zeros(T,1); gy(k2-1) = P.W(k2);        % and on y_{k-1}
g = [0.02*md.dt + P.Wu; gS; gy];
end

function [c,Jc] = epi_constraints(z,md)
% c_S,k = S_k - S_{k-1} + W_k,   c_y,k = y_k - y_{k-1} - ell(r_k)
T = md.T; P = parts(z,md);
S = z(T+1:2*T); y = z(2*T+1:3*T);
yp = [md.y0; y(1:T-1)];
c = [S - P.Sp + P.W;
     y - yp - P.L];
if nargout > 1
  k = (1:T)'; k2 = (2:T)';
  iu = k; iS = T+k; iy = 2*T+k;              % columns of u_k, S_k, y_k
  rows = [k; k; k2; k2; ...                  % c_S rows
          T+k; T+k; T+k2; T+k2];             % c_y rows
  cols = [iu; iS; iS(k2-1); iy(k2-1); ...
          iy; iu; iy(k2-1); iS(k2-1)];
  vals = [P.Wu; ones(T,1); -1+P.WS(k2); P.W(k2); ...
          ones(T,1); -P.L1.*P.ru; -ones(T-1,1); -P.L1(k2).*P.rS(k2)];
  Jc = sparse(rows,cols,vals,2*T,3*T);
end
end

function H = epi_hess(z,ww,wl,md)
% sum_k ww_k * Hessian of W_k  +  wl_k * Hessian of ell(r_k), in the
% variables u_k, S_{k-1}, y_{k-1}. The objective uses ww = 1, wl = 0; the
% constraints use ww = lam_S, wl = -lam_y. For k = 1, S_0 and y_0 are
% fixed, so only the u_1 entry remains.
T = md.T; P = parts(z,md);
k = (1:T)'; k2 = (2:T)';
iu = k; iS = T+k2-1; iy = 2*T+k2-1;          % u_k; S_{k-1}, y_{k-1} for k >= 2
vuu = ww.*P.Ip.*P.F2.*P.ru.^2 + wl.*P.L2.*P.ru.^2;
A = ww(k2); B = wl(k2);
vuS = A.*P.Ip(k2).*(P.F2(k2).*P.ru(k2).*P.rS(k2) + P.F1(k2)*P.ruS) ...
      + B.*(P.L2(k2).*P.ru(k2).*P.rS(k2) + P.L1(k2)*P.ruS);
vSS = A.*P.Ip(k2).*P.F2(k2).*P.rS(k2).^2 + B.*P.L2(k2).*P.rS(k2).^2;
vuy = A.*P.Wu(k2);
vSy = A.*P.WS(k2);
vyy = A.*P.W(k2);
H = sparse([iu; iu(k2); iS; iu(k2); iy; iS; iy; iy; iS], ...
           [iu; iS; iu(k2); iy; iu(k2); iy; iS; iy; iS], ...
           [vuu; vuS; vuS; vuy; vuy; vSy; vSy; vyy; vSS], 3*T, 3*T);
end
