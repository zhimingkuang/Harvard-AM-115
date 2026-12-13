%use dde23 to integrate the delay traffic equations
clear all
%close all  %close all windows

%---------------------------------------------------
TMAX=120;  %total integration time in seconds
N=10;      %number of cars
L=100;  %length of the circular track in meters
spacing=L/N;%spacing between neighboring cars
lambda=10; %reaction strength in meters/second
smin=6; % miminum spacing below which traffic stops, in meters
tau=ones(N,1)*0.6;   %driver response delay time in second 
%tau=0.5 gives no jam  
%tau=0.55 gives jam
%insert autonomous vehicles that have shorter reaction time
%tau(2:4)=0.1; %autonomous vehicles

%solve the system using dde23, the delayed ode solver
opts=ddeset('reltol',1.e-4);
sol=dde23(@(t,y,Z) traffic_eq(t,y,Z,N,lambda,smin,L),tau,@(t) traffic_hist(t,N,spacing,lambda,smin),[0,TMAX],opts);

%------------
%plot results.
%-------------
%plot position of the cars as a function of time
figure(1)
clf
hold on
for j=1:N
    plot(sol.x,sol.y(j,:),'k')
end
xlabel('time (s)')
ylabel('car position (m)')
set(gca,'FontSize',18)
grid on

%plot where the cars on the circular track and animate
figure(2)
clf
t=(0:0.2:TMAX);
[x,ia,ic]=unique(sol.x); %To make sure x is unique before interpolating
y=interp1(x,sol.y(:,ia)',t)';%interpolate onto a regular time grid
%y=sol.y;
theta=2*pi*(y(1:N,:)/L-floor(y(1:N,:)/L));
if(1)
for i=1:size(y,2)
    plot(cos(theta(:,i))*L/(2*pi),sin(theta(:,i))*L/(2*pi),'o','MarkerSize',10);
    title(['time=' num2str(t(i)) 's'],'FontSize',18)
    xlabel('m');ylabel('m')
    axis([-1.5 1.5 -1.5 1.5]*L/(2*pi))
    grid on
    set(gca,'FontSize',18)
    pause(0.05)
end
end
%History of car positions
function yhistory=traffic_hist(t, N, spacing, lambda, smin)
%the  N elements are positions, 
speed=lambda*log(spacing/smin); %speed based on the spacing
%history of car locations as a function of time
yhistory = [(N:-1:1)'*spacing+t*speed];
end

%right hand side of the differential equation 
function dydt=traffic_eq(t,y,Z,N,lambda,smin,L)

%the elements of Z are values of y for the different lags. One lag per column:
%Z(:,j) holds the positions of all cars at time t-tau(j).
%Driver j sees both its own car and the car ahead as they were tau(j) seconds ago,
%so both positions come from column j of Z.
yself=diag(Z);     %Z(j,j): car j at its own lag tau(j)
yahead=diag(Z,1);  %Z(j-1,j): the car ahead of car j, also at lag tau(j), for j=2..N
%compute speed based on distance
dydt=zeros(N,1);
%driving in a circle therefore the car in front of car 1 is car N 
%with L added to the location of car N. Both are taken at car 1's lag tau(1).
dydt(1)=max(0,lambda*log((Z(N,1)+L-yself(1))/smin)); 
dydt(2:N)=max(0,lambda*log((yahead-yself(2:N))/smin));
dydt(1)=dydt(1)*(1+randn(1)*0.05);
end