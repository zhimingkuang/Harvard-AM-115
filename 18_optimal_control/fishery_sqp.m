% FISHERY_SQP  Refine the dynamic-programming solution of the fishery problem
% with sequential quadratic programming (SQP).
%
% Companion to fishery_dp.m. Run fishery_dp.m first: this script starts from
% the DP solution it leaves in the workspace (spath, xpath and the model).
% If they are missing, it runs fishery_dp.m itself. The SQP iteration is in
% sqp_solve.m.
%
% WHY REFINE?
%   Dynamic programming finds the GLOBAL optimum, but only on its grids: the
%   n-point grid of fish stocks and the discrete harvesting rates
%   u = 0:0.5:10. SQP has no state grid and treats u as continuous, so it can
%   hold the stock exactly where it should be. It finds only a LOCAL optimum
%   and needs a good starting guess, which the DP solution supplies.
%
%   For this problem the DP is in fact already optimal to about 1e-6 in value:
%   the optimal rates 0, 5 and 10 are on its action grid. (While holding the
%   stock, the DP harvest alternates 4 and 6 around 5. That alternation is
%   worth less than 1e-6, so SQP leaves it alone.) SQP then stops after one
%   iteration, and its role is to CONFIRM the DP solution and supply the
%   shadow price along the path. To watch it do real work, start it from a
%   poor guess, e.g. a constant harvest of 3: it reaches the same value in
%   about 10 iterations.
%
% FORMULATION (the same time steps and dynamics as fishery_fun.m)
%     maximize    b*dt*sum(u) + a*x_T        (fish caught + fish left in the lake)
%     subject to  x_k = x_{k-1} + (R x_{k-1}(1 - x_{k-1}/K) - u_k) dt,  k = 1..T
%                 0 <= u_k <= umax,   x_k >= 0
%   with a = valueFishInLake and b = valueFishCaught, and x_0 = sinit given.
%   For good numerical scaling the unknowns are measured in units of the
%   carrying capacity: n_k = x_k/K and w_k = u_k*dt/K (the fraction of K
%   caught in step k). Then every derivative is of order 1:
%     minimize    -(b*sum(w) + a*n_T)        (= minus the value, divided by K)
%     subject to  n_k = n_{k-1} + dt R n_{k-1}(1 - n_{k-1}) - w_k
%                 0 <= w_k <= umax*dt/K,   n_k >= 0
%
% WHAT TO EXPECT
%   Harvesting enters linearly, so the optimal u is either at a bound or on
%   a "singular arc": no harvest until the stock reaches K/2 (where the
%   growth R x (1-x/K) is largest), then harvest exactly the growth
%   R K/4 to hold it there, and at the end harvest at umax, because a caught
%   fish (b = 1) is worth more than one left in the lake (a = 0.75).
%
% SHADOW PRICE
%   The multiplier of the dynamics constraint at step k is the value of one
%   extra fish at time k*dt: the same quantity that fishery_dp.m plots as the
%   "Shadow Price Function", here obtained along the optimal path. The two
%   are compared in the third panel.

%% 1. Get the DP solution
if ~exist('spath','var') || ~exist('xpath','var')
  fprintf('\nNo DP solution in the workspace: running fishery_dp.m first\n')
  fishery_dp
end

a     = valueFishInLake;
b     = valueFishCaught;
umax  = max(model.actions);       % largest harvesting rate the DP allowed
x0    = spath(1);                 % initial stock (sinit in fishery_dp.m)
xdp   = spath(:);                 % DP stock, T+1 values
udp   = xpath(:);                 % DP harvesting rate, T values
Vdp_path = b*dt*sum(udp) + a*xdp(end);          % value of the DP path
Vdp_J    = interp1(s,J(:,1),x0);                % DP value function at x0

fprintf('\nREFINING THE DP SOLUTION WITH SEQUENTIAL QUADRATIC PROGRAMMING\n')
fprintf('%d time steps of %g, %d-point stock grid, %d harvesting rates\n', ...
        T,dt,numel(s),numel(model.actions))
fprintf('DP value from the value function at x0 = %g: %.4f\n',x0,Vdp_J)
fprintf('DP value along the simulated path:          %.4f\n',Vdp_path)

%% 2. Solve with SQP, starting from the DP path
prob.objective       = @(z) fishery_objective(z,T,a,b);
prob.constraints     = @(z) fishery_constraints(z,T,dt,R,x0/K);
prob.constraint_hess = @(z,lam) fishery_constraint_hess(z,lam,T,dt,R);
prob.lb = [zeros(T,1); zeros(T,1)];
prob.ub = [umax*dt/K*ones(T,1); inf(T,1)];
zdp = [udp*dt/K; xdp(2:end)/K];

tic
[z,lam,info] = sqp_solve(prob,zdp,struct('verbose',true));
usqp = z(1:T)*K/dt;  xsqp = [x0; z(T+1:2*T)*K];
Vsqp = -info.f*K;
fprintf(['SQP: converged = %d, %d iterations (%.1f s), value = %.4f ' ...
         '(%+.4f vs DP path), max constraint error = %.1e\n'], ...
        info.converged,info.iterations,toc,Vsqp,Vsqp-Vdp_path,info.constrviolation)

% Read the phases off the solution
time = (0:T)*dt;  tm = (time(1:end-1)+time(2:end))/2;
k1 = find(usqp > 0.01*umax,1);
k2 = find(usqp > 0.99*umax & (1:T)' > k1,1);
fprintf(['     no harvest until t = %.1f; stock held at %.1f (K/2 = %g) with ' ...
         'u = %.3f (RK/4 = %g); full harvest from t = %.1f\n'], ...
        time(k1),median(xsqp(k1+1:k2)),K/2,median(usqp(k1:k2-1)),R*K/4,time(k2))

%% 3. Plot the DP and SQP solutions
% DP shadow price along the DP path: the derivative of the value function
% (fishery_dp.m computes it on the whole grid as p)
shadow_dp = zeros(T,1);
for k = 1:T
  shadow_dp(k) = interp1(s,p(:,k+1),xdp(k+1));
end

figure(4); clf
subplot(3,1,1)
plot(time,xdp,'-','Color',[0.6 0.6 0.6]); hold on
plot(time,xsqp,'r-','LineWidth',2)
ylabel('Fish population'); title('State trajectory')
legend('dynamic programming','SQP refinement','Location','southeast')
set(gca,'FontSize',15)
subplot(3,1,2)
plot(tm,udp,'.','Color',[0.6 0.6 0.6]); hold on
plot(tm,usqp,'r-','LineWidth',2)
ylabel('Harvesting rate'); title('Control trajectory')
set(gca,'FontSize',15)
subplot(3,1,3)
plot(time(2:end),shadow_dp,'-','Color',[0.6 0.6 0.6]); hold on
plot(time(2:end),lam,'r-','LineWidth',2)
ylabel('Value per fish'); title('Shadow price along the path')
xlabel('Time')
set(gca,'FontSize',15)


%% ---------------------------------------------------------------------------
function [f,g] = fishery_objective(z,T,a,b)
% minus (fish caught + fish left in the lake), divided by K. z = [w; n]
f = -(b*sum(z(1:T)) + a*z(2*T));
g = [-b*ones(T,1); zeros(T,1)];
g(2*T) = -a;
end

function [c,J] = fishery_constraints(z,T,dt,R,n0)
% c_k = n_k - n_{k-1} - dt R n_{k-1}(1-n_{k-1}) + w_k = 0
w = z(1:T); n = z(T+1:2*T);
nprev = [n0; n(1:T-1)];
c = n - nprev - dt*R*nprev.*(1-nprev) + w;
if nargout > 1
  k  = (1:T)'; k2 = (2:T)';
  J = sparse([k; k; k2], [k; T+k; T+k2-1], ...
             [ones(T,1); ones(T,1); -1-dt*R*(1-2*nprev(k2))], T, 2*T);
end
end

function H = fishery_constraint_hess(~,lam,T,dt,R)
% sum_k lam_k * Hessian of c_k: only d2c_k/dn_{k-1}^2 = 2 dt R is nonzero
% (a constant, so the current point is not needed)
k2 = (2:T)';
H = sparse(T+k2-1, T+k2-1, 2*dt*R*lam(k2), 2*T, 2*T);
end
