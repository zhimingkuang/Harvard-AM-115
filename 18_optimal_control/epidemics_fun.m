% epidemics_fun: Function file for the epidemic model
function [out] = epidemics_fun(flag,x,u,e,dt,a,b,N,Smin,Smax,Imin,Imax,Iupdate)
%x(:,1) is the susceptible population
%x(:,2) is the infected population
%u is the social distancing policy
%e is shock to the system (not present in this case)
%Iupdate (optional) chooses how a time step is taken:
%  'euler' (default): one explicit Euler step of the SIR equations.
%  'exact': with u and S held at their values at the start of the step,
%     dI/dt = (a(1-u)S/N - b) I is solved exactly, so I changes by the
%     factor exp(dt(a(1-u)S/N - b)), and S loses exactly the people
%     infected during the step. With a large dt, Euler makes switching u
%     between 0 and 1 from step to step look better than it is (see
%     epidemics_sqp.m); the exact update does not.
if nargin < 13, Iupdate = 'euler'; end

%describe the effect of social distancing on the spread rate
%you should consider other behaviors.
modified_a=a*(1-u);
NewInfectionRate=modified_a.*x(:,1).*x(:,2)/N;
switch Iupdate
case 'euler'
    NewInfections=dt*NewInfectionRate;           %people infected during the step
    NewS=x(:,1)-NewInfections;
    NewI=x(:,2)+dt*(NewInfectionRate-b*x(:,2));
case 'exact'
    g=modified_a.*x(:,1)/N-b;                    %growth rate of I during the step
    gdt=g*dt;
    phi=expm1(gdt)./gdt; phi(gdt==0)=1;          %(exp(g dt)-1)/(g dt)
    NewInfections=NewInfectionRate*dt.*phi;      %integral of a(1-u)S I/N over the step
    NewS=x(:,1)-NewInfections;
    NewI=x(:,2).*exp(gdt);
otherwise
    error('epidemics_fun: Iupdate must be ''euler'' or ''exact''')
end
switch flag
case 'f'; % REWARD FUNCTION
    %Cost to the economy per unit time. You should consider other behaviors.
    %However, there should be no cost with zero control (no social distancing)
    EconomicCost=0.02*u;
    %Cost to health and human life: the people infected during the step
    HumanCost=NewInfections;
    out = -(EconomicCost*dt+HumanCost);
    %make sure the state variables are within bound
    %by setting the out-of-bound reward to -inf
    negativeIndex=find(NewS<Smin|NewS>Smax|NewI<Imin|NewI>Imax);
    out(negativeIndex)=-Inf;
case 'g'; % STATE TRANSITION FUNCTION
    out(:,1) = NewS;
    out(:,2) = NewI;
end
