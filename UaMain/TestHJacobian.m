function Results=TestHJacobian(UserVar,CtrlVar,MUA,F0,F1,BCs1,Options)

%% Taylor test of the Jacobian of the thickness (h) equation, as assembled by MassContinuityEquationAssembly.m
%
%   Results=TestHJacobian(UserVar,CtrlVar,MUA,F0,F1,BCs1)
%   Results=TestHJacobian(UserVar,CtrlVar,MUA,F0,F1,BCs1,Options)
%
% (3 Dec 2026) The h equation is solved on its own (for given velocities) in the -uv-h- time stepping, see
% MassContinuityEquationNewtonRaphson.m. For the thickness h at the end of the time step (F1.h), with residual f0(h) and Jacobian
% K(h) as returned by MassContinuityEquationAssembly.m, and a direction d, the remainder
%
%     e(epsilon) = || f0(h+epsilon d) - f0(h) - epsilon K d ||
%
% is calculated for a sequence of epsilon values (decades). If the Jacobian is consistent with the residual, e decreases as epsilon^2
% (by a factor of 100 per decade), until round-off errors dominate. If a term is missing or wrong, e decreases only as epsilon (by a
% factor of 10 per decade). The velocities (F0 and F1) are kept fixed, as in the h solve. This is the h-equation analogue of
% TestuvhJacobian.m, and the observed order and the relative errors are defined in the same way:
%
%   - the observed order is the order between the two smallest epsilon values for which the remainder is still clearly (10 times)
%     above the round-off level (the remainder at the smallest epsilon);
%   - the smallest relative error over all epsilon, e/||epsilon K d||, is the decisive measure: a missing or wrong term of relative
%     size delta gives at least delta, whereas for a consistent Jacobian it decreases with epsilon until round-off dominates.
%
% Directions:
%
%   "h"      : a smooth random perturbation of h, scaled to the local thickness (max(h,ThickMin))
%   "Newton" : a given direction (Options.NewtonDirection), scaled in the same way
%
% Options (all optional):
%   .Directions      directions to test (default "h", plus "Newton" if Options.NewtonDirection is given)
%   .Epsilon         epsilon values, in decades (default 10.^(-1:-1:-9))
%   .CtrlVar         structure with fields of CtrlVar to be changed for the test, eg struct("MassBalanceGeometryFeedback",3)
%   .NewtonDirection the Newton direction dh (Nnodes x 1)
%   .Seed            seed of the random direction (default 1)
%   .Print           print a summary (default true)
%
% Results is a structure with, for each direction, the remainders, the observed order and the relative errors.
%
% Note: a perturbation that crosses a non-smooth point of the residual (eg the switch between grounded and floating in a mass balance
% that is only applied over floating ice) gives first order locally.
%
% See also: TestuvhJacobian.m, TestuvJacobian.m
%%

if nargin<7 || isempty(Options)
    Options=struct() ;
end
if nargin<6
    BCs1=[] ;
end

Directions="h" ;
if isfield(Options,"NewtonDirection") && ~isempty(Options.NewtonDirection)
    Directions=["h","Newton"] ;
end
if isfield(Options,"Directions")
    Directions=string(Options.Directions) ;
end
Epsilon=10.^(-1:-1:-9) ;
if isfield(Options,"Epsilon")
    Epsilon=Options.Epsilon(:)' ;
end
Seed=1 ;
if isfield(Options,"Seed")
    Seed=Options.Seed ;
end
DoPrint=true ;
if isfield(Options,"Print")
    DoPrint=Options.Print ;
end
if isfield(Options,"CtrlVar")
    fn=fieldnames(Options.CtrlVar) ;
    for i=1:numel(fn)
        CtrlVar.(fn{i})=Options.CtrlVar.(fn{i}) ;
    end
end

RunInfo=UaRunInfo ;
[~,R,K]=MassContinuityEquationAssembly(UserVar,RunInfo,CtrlVar,MUA,F0,F1,BCs1) ;
N=MUA.Nnodes ;
hScale=max(F1.h,CtrlVar.ThickMin) ;

% smooth random field: random nodal values, averaged over neighbouring nodes five times, scaled to a maximum of one (as in TestuvhJacobian)
rng(Seed) ;
con=MUA.connectivity ; nod=size(con,2) ;
I=repmat(con,1,nod) ; J=repelem(con,1,nod) ;
A=spones(sparse(I(:),J(:),1,N,N)) ;
Smooth=spdiags(1./full(sum(A,2)),0,N,N)*A ;
xi=randn(N,1) ;
for s=1:5
    xi=Smooth*xi ;
end
xi=xi/max(abs(xi)) ;

Results.Floor=100*eps*(norm(abs(K)*abs(F1.h))+norm(R)) ;
Results.Directions=struct("Name",{},"Epsilon",{},"E",{},"Lin",{},"p",{},"Order",{},"RelError",{},"EpsUsed",{},"FloorObs",{},"MinRelError",{}) ;

nE=numel(Epsilon) ;
for kd=1:numel(Directions)
    switch Directions(kd)
        case "h"
            d=hScale.*xi ;
        case "Newton"
            d=Options.NewtonDirection(:) ;
            sc=max(abs(d)./hScale) ;
            if sc>0
                d=d/sc ;
            end
        otherwise
            error("TestHJacobian:Direction","unknown direction %s",Directions(kd)) ;
    end
    Kd=K*d ;
    E=zeros(1,nE) ; Lin=zeros(1,nE) ;
    for i=1:nE
        F1p=F1 ;
        F1p.h=F1.h+Epsilon(i)*d ;
        [~,Rp]=MassContinuityEquationAssembly(UserVar,RunInfo,CtrlVar,MUA,F0,F1p,BCs1) ;
        E(i)=norm(Rp-R-Epsilon(i)*Kd) ;
        Lin(i)=norm(Epsilon(i)*Kd) ;
    end
    FloorObs=max(E(end),realmin) ;
    p=nan(1,nE-1) ; Order=NaN ; RelError=NaN ; EpsUsed=NaN ;
    MinRelError=min(E./max(Lin,realmin)) ;
    for i=1:nE-1
        if E(i+1)>10*FloorObs && E(i)>0
            p(i)=log(E(i)/E(i+1))/log(Epsilon(i)/Epsilon(i+1)) ;
        end
    end
    iv=find(~isnan(p),1,"last") ;
    if ~isempty(iv)
        Order=p(iv) ; EpsUsed=Epsilon(iv+1) ; RelError=E(iv+1)/max(Lin(iv+1),realmin) ;
    end
    Results.Directions(end+1)=struct("Name",Directions(kd),"Epsilon",Epsilon,"E",E,"Lin",Lin,"p",p,"Order",Order,...
        "RelError",RelError,"EpsUsed",EpsUsed,"FloorObs",FloorObs,"MinRelError",MinRelError) ;
end

if DoPrint
    fprintf("\n TestHJacobian: observed order of the Taylor remainder (2: consistent, 1: missing or wrong term), and the smallest relative error\n") ;
    for kd=1:numel(Results.Directions)
        D=Results.Directions(kd) ;
        Flag="" ;
        if isnan(D.Order)
            Flag="  (remainder at round-off level for all epsilon, ie linear in this direction)" ;
        elseif D.Order<1.5 && D.MinRelError>1e-4
            Flag="  <-- order below 1.5 and relative error above 1e-4" ;
        elseif D.Order<1.5
            Flag="  (low order, smallest relative error below 1e-4)" ;
        end
        fprintf("   %-7s order h %5.2f | smallest rel. error %8.1e%s\n",D.Name,D.Order,D.MinRelError,Flag) ;
    end
end

end
