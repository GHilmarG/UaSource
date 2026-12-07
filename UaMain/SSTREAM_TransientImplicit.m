




function [UserVar,RunInfo,F1,l1,BCs1]=SSTREAM_TransientImplicit(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1,FigNames)

narginchk(8,9)
nargoutchk(4,5)

% (9 Oct 2026) The Lagrange multipliers of the thickness constraints are (integrated) mass fluxes over the time step and scale with the
% time step. If the multipliers used as the initial guess were calculated for a different time step (l1.dth), they are rescaled to
% the current time step. Without this the initial residual is large after a change in dt (although this is linear and removed in
% the first Newton iteration).
if isprop(l1,"dth") && isfinite(l1.dth) && l1.dth>0 && l1.dth~=CtrlVar.dt && ~isempty(l1.h)
    l1.h=l1.h*CtrlVar.dt/l1.dth;
end
if isprop(l1,"dth") ; l1.dth=CtrlVar.dt ; end




if CtrlVar.InfoLevelNonLinIt>=10  ; fprintf(CtrlVar.fidlog,' \n SSTREAM(uvh): Transient implicit with respect to u, v, and h  \n ') ; end


%% Solves for velocities and ice thickness using the SSA approximation. Monolithic approach. 
%
% Momentum balance in $x$ and $y$ directions:
%
% $$ \mathbf{F}^x = \langle \mathcal{F}^x | \phi_i \rangle = \mathbf{0} $$
%
% $$ \mathbf{F}^y  = \langle \mathcal{F}^y | \phi_i \rangle= \mathbf{0} $$
%
% Mass conservation:
%
% $$ \mathbf{F}^h  = \langle \mathcal{F}^h | \phi_i + \tau \mathbf{v} \cdot \nabla \phi \rangle= \mathbf{0} $$
%
% where
%
% $$ \mathcal{F}^h(u,v,h):= \rho \, \frac{\partial h}{\partial t} + \nabla \cdot ( \rho \, \mathbf{v} h )  - \rho \,  a(h)$$
%
%
% Ice thickness must be positive so we enforce
%
% $$h_i > h_{min}$$
%
% at all nodes. These inequities are enforced using the active-set method. 
%
% The Newton-Raphson system is: 
% 
% $$
% \left [ \begin{array}{ccc}
% \mathrm{d}\mathbf{F}^x/\mathrm{d}\mathbf{u} &  \mathrm{d}\mathbf{F}^x/\mathrm{d}\mathbf{v} & \mathrm{d}\mathbf{F}^x/\mathrm{d}\mathbf{h}\\
% \mathrm{d}\mathbf{F}^y/\mathrm{d}\mathbf{u} &  \mathrm{d}\mathbf{F}^y/\mathrm{d}\mathbf{v} & \mathrm{d}\mathbf{F}^y/\mathrm{d}\mathbf{h}\\
% \mathrm{d}\mathbf{F}^h  /\mathrm{d}\mathbf{u} &  \mathrm{d}\mathbf{F}^h/\mathrm{d}\mathbf{v} & \mathrm{d}\mathbf{F}^h/\mathrm{d}\mathbf{h}\\
% \end{array} \right ]
% \left [ \begin{array}{c}
% \Delta \mathbf{u} \\
% \Delta \mathbf{v} \\
% \Delta \mathbf{h} \\
% \end{array} \right ]
% =\left [ \begin{array}{c}
% -\mathbf{F}^x(\mathbf{u},\mathbf{v},\mathbf{h})  \\
% -\mathbf{F}^y(\mathbf{u},\mathbf{v},\mathbf{h})  \\
% -\mathbf{F}^h(\mathbf{u},  \mathbf{v},\mathbf{h})  \\
% \end{array} \right ]
% $$
%
% We can also write this system as
%
% $$\mathbf{K} \, \Delta \mathbf{x} = - \mathbf{F} $$
%
% where 
% 
% $$\Delta \mathbf{x}=(\Delta \mathbf{u},\Delta \mathbf{v},\Delta \mathbf{h}) $$ 
%
%
% The transient problem defined by above equations of momentum and mass are solved using a Newton-Raphson with regard to both u, v and h
% and the solution is advanced by dt
%
% h0, u0, and v0 are values at the start of the time step,
% on input h1,u1,v1 are estimates for h, u, and v at the end of the time step
% on exit  h1, u1, and v1 are calculated values for u,v and h at the end of the time step
%
% Boundary conditions on $u$, $v$ and $h$ 
% 
% $$ \mathbf{A}_{eq} \mathbf{x} = \mathbf{b} $$
% 
% are implemented using Lagrange multipliers. This gives us the KKT system
%
% $$
% \left [ \begin{array}{cc}
% \mathbf{K}      & \mathbf{A}_{eq}^T \\
% \mathbf{A}_{eq} & 0
% \end{array} \right ]
% \left [ \begin{array}{c}
% \Delta x \\
% \Delta \mathbf{\lambda} 
% \end{array} \right ]
%  =
% -\left [ \begin{array}{c}
% \mathbf{F}(\mathbf{x}) + \mathbf{A}_{eq} \lambda \\
% \mathbf{A}_{eq} \mathbf{x}-\mathbf{b}
% \end{array} \right ]
% $$
%
% The positive thickness constraints
%
% $$h_i > h_{min}$$
%
% are solved using the active set method. After having solved the NR system to full convergence, new active constraints are
% added to the constraint matrix $\mathbf{A}_{eq}$ and new inactive constraints taken out. The active-set method therefore
% requires an outer loop around the NR system/. This can add considerably to the run time. 
%
%
%% The problem is not self-adjoint
%
% As the problem is not self-adjoint, it is not equivalent to solving a local quadratic problem
%
% $$ \min_{x} J = f(x) + \nabla f^T \, \cdot  \Delta x + \frac{1}{2} \Delta x^T \, \cdot \, K \, \Delta x $$
%
% with the  Newton system:
%
% $$ K \Delta x = -g $$
%
% $$ g= \nabla f  $$
%
% There is no such scalar function $f$
%
% This would be the case if $K$ where symmetric and positive definite. But here $K$ is not!  So there is no natural
% merit/cost function. The function that I use as a merit function is the normalized square of the right-hand-side of the
% system.
%
%%

if nargin < 9 || isempty(FigNames)
    FigNames="";
end


rVector.gamma=zeros(CtrlVar.NRitmax+1,1)+NaN;
rVector.ruv=zeros(CtrlVar.NRitmax+1,1)+NaN;
rVector.rWork=zeros(CtrlVar.NRitmax+1,1)+NaN;
rVector.rForce=zeros(CtrlVar.NRitmax+1,1)+NaN;
rVector.D2=zeros(CtrlVar.NRitmax+1,1)+NaN;
rVector.D2=zeros(CtrlVar.NRitmax+1,1)+NaN;
rVector.Direction=strings(CtrlVar.NRitmax+1,1);

BackTrackSteps=0;


tStart=tic;


[F1.b,F1.s,F1.h,F1.GF]=Calc_bs_From_hBS(CtrlVar,MUA,F1.h,F1.S,F1.B,F1.rho,F1.rhow);  % make sure that if any extrapolation of fields or interpolation was performed,
% that the geometrical fields are consistent with flotation condition.
% However, since the uvh formulation is with respect to h
% alone, this will not affect the solution since this does not

dub=F1.ub-F0.ub; dvb=F1.vb-F0.vb ; dh=F1.h-F0.h;

u1Start=F1.ub ; v1Start=F1.vb ;  h1Start=F1.h ;





%% assemble global Lagrange constraint matrix
MLC=BCs2MLC(CtrlVar,MUA,BCs1);



if numel(l1.ubvb)~=numel(MLC.ubvbRhs) ; l1.ubvb=zeros(numel(MLC.ubvbRhs),1) ; end
if numel(l1.h)~=numel(MLC.hRhs) ; l1.h=zeros(numel(MLC.hRhs),1) ; end


[L,cuvh,luvh,l1]=AssembleLuvhSSTREAM(CtrlVar,MUA,BCs1,l1);
dl=luvh*0;

nlubvb=numel(l1.ubvb) ; % I need to do this after the Luvh assembly, because l1 might have changed if linearly dependent BCs are discovered and corrected for.

if ~isfield(CtrlVar,"uvhMakeInitialIterateFeasible")
    CtrlVar.uvhMakeInitialIterateFeasible=true; 
end

if CtrlVar.uvhMakeInitialIterateFeasible
    %% Make sure iterate is feasible, at least with respect to direct BCs
    % This is a very simple way of doing this, does not respect ties though. 
    F1.ub(BCs1.ubFixedNode)=BCs1.ubFixedValue;
    F1.vb(BCs1.vbFixedNode)=BCs1.vbFixedValue;
    F1.h(BCs1.hFixedNode)=BCs1.hFixedValue;
end
%%
if ~isempty(L)
    cuvhNorm=norm(cuvh);
    if cuvhNorm< eps(cuvhNorm)
        cuvhNorm=1;
    end
    BCsRelativeError=norm(L*[F1.ub;F1.vb;F1.h]-cuvh)/cuvhNorm;
else
    BCsRelativeError=0;
end

if BCsRelativeError>0.01

    fprintf('WARNING: At the beginning of the uvh iteration F1 is not a feasible point\n')
    % fprintf('         Although the uvh iteration can start at an in-feasible point and still converge successfully, \n')

end



CtrlVar.uvhMatrixAssembly.ZeroFields=true;
CtrlVar.uvhMatrixAssembly.Ronly=true;
[UserVar,RunInfo,R0,~]=uvhAssembly(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1);
Fext0=R0;


if CtrlVar.NRitmin==0

    %% Check if this is already within tolerance

    Func=@(gamma) CalcCostFunctionNRuvh(UserVar,RunInfo,CtrlVar,MUA,F1,F0,l1,BCs1,dub,dvb,dh,dl,L,luvh,cuvh,gamma,Fext0) ;
    gamma=0 ; [r,UserVar,RunInfo,rForce,rWork]=Func(gamma);
    r0=r; 


    if ~isempty(L)
        BCsError=norm(L*[F1.ub;F1.vb;F1.h]-cuvh);
    else
        BCsError=0;
    end
else
    rWork=nan;
    rForce=inf; 
    r=inf;
    r0=inf;
end

iteration=0 ;

RunInfo.Forward.uvhConverged=0;
RunInfo.Forward.uvhStalled=false ;    % true if the iteration exited without having converged because of stagnation, failed backtracking or too many iterations
RunInfo.Forward.uvhrForce=NaN ;        % value of rForce on exit
RunInfo.Forward.uvhExitNegativeThickness=false ;  % (14 Oct 2026) true if the iteration was ended early because free nodes have non-positive thickness
NegativeFreeNodesLastIteration=[] ;
RunInfo.BackTrack.Converged=1 ;

% (15 Oct 2026) Reuse of the Jacobian and its decomposition in the final Newton-Raphson iterations of a solve (modified Newton).
% The Jacobian is only reused if the previous step was a full Newton step (gamma=1) that reduced r by at least the factor
% CtrlVar.ModifiedNRuvhReductionCriterion, ie in the region of quadratic convergence, and at most CtrlVar.ModifiedNRuvhIntervalCriterion-1
% times in a row. A step with the reused Jacobian is only accepted if it reduces r by at least the factor CtrlVar.ModifiedNRuvhAcceptCriterion,
% or meets the convergence criteria. Otherwise it is discarded, and a full Newton step is done at the same point.
ModNRmaxSteps=1 ; ModNRReduction=1e-2 ; ModNRAccept=0.1 ;
if isfield(CtrlVar,"ModifiedNRuvhIntervalCriterion")  ; ModNRmaxSteps=CtrlVar.ModifiedNRuvhIntervalCriterion ; end
if isfield(CtrlVar,"ModifiedNRuvhReductionCriterion") ; ModNRReduction=CtrlVar.ModifiedNRuvhReductionCriterion ; end
if isfield(CtrlVar,"ModifiedNRuvhAcceptCriterion")    ; ModNRAccept=CtrlVar.ModifiedNRuvhAcceptCriterion ; end
ModNROn = ModNRmaxSteps>1 ;
dAstore=[] ; Kstore=[] ; nReuse=0 ; LastStepFull=false ; LastReduction=inf ; ForceFullNewton=false ; ReuseJacobian=false ;
nFactorisations=0 ; nReuseAccepted=0 ; nReuseRejected=0 ;
%r=inf;  rWork=inf ; rForce=inf; r0=inf;
gamma=1 ;

rRatioVector=zeros(3,1);


while true



    % I define two types of exit criteria:
    %  1) if residuals are below a given tolerance, exit and call it a success
    %  2) if step size is below a prescribed fraction of the Newton step in two
    %     consecutive iterations, the minimisation procedure is judged to have
    %     stagnated. There can be good or bad reasons for this: Possibly the
    %     minimisation procedure has converged on the minimum and the norm of the
    %     gradient is small-enough (good) or it is too-large (bad).
    %


    % for some of the minimisation approaches, i.e. calculating the Cauchy point and the minimum descent path, the rWork quantity
    % has no meaning and is returned as nan. In this case, rWork, should not be used to evaluate convergence. A simple way around
    % this is to set rWork=0 here, if rWork has been returned as nan.

    if isnan(rWork) 
        rWork=0;
    end


    % (8 Oct 2026) The convergence test is done in uvhResidualsCriteria, which is also used by the semi-implicit uv-h solver.
    % The acceptable tolerances are used if the last backtracking step was short.
    Acceptable=~(gamma > max(CtrlVar.uvhExitBackTrackingStepLength,CtrlVar.BacktrackingGammaMin)) ;
    rForceFloor=uvhResidualRoundOffFloor(CtrlVar,MUA,F1,Fext0) ;   % (8 Oct 2026) round-off floor of rForce, relevant for small time steps
    ResidualsCriteria=uvhResidualsCriteria(CtrlVar,rForce,rWork,iteration,Acceptable,rForceFloor) ;


    if ResidualsCriteria

        tEnd=toc(tStart);
        if CtrlVar.InfoLevelNonLinIt>=1
            fprintf(' SSTREAM(uvh) (time|dt)=(%g|%g): Converged with rForce=%-g and rWork=%-g in %-i iterations and in %-g  sec \n',...
                CtrlVar.time,CtrlVar.dt,rForce,rWork,iteration,tEnd) ;
            if ModNROn ; fprintf('  Modified Newton: %i factorisations, %i steps with reused Jacobian, %i discarded \n',nFactorisations,nReuseAccepted,nReuseRejected) ; end   % (15 Oct 2026)
        end
        RunInfo.Forward.uvhConverged=1;
        RunInfo.Forward.uvhrForce=rForce ;
        break

    end


    if iteration > CtrlVar.NRitmax

        if CtrlVar.InfoLevelNonLinIt>=1
            fprintf(' SSTREAM(uvh) (time|dt)=(%g|%g): Maximum number of non-linear iterations reached. uvh iteration did not converge! \n',CtrlVar.time,CtrlVar.dt)
            fprintf(' Exiting uvh iteration after %-i iterations with r=%-g \n',iteration,r)
        end

        RunInfo.Forward.uvhConverged=0;
        RunInfo.Forward.uvhStalled=true ;
        RunInfo.Forward.uvhrForce=rForce ;
        break
    end

    if RunInfo.BackTrack.Converged==0 || gamma==0
        if CtrlVar.InfoLevelNonLinIt>=1
            fprintf(' SSTREAM(uvh) (time|dt)=(%g|%g): Backtracting within non-linear iteration stagnated! \n Exiting non-lin iteration with r=%-g  after %-i iterations. \n',...
                CtrlVar.time,CtrlVar.dt,r,iteration) ;
        end

     
        if uvhResidualsCriteria(CtrlVar,rForce,rWork,iteration,true,rForceFloor)   % (8 Oct 2026) accepted if below the acceptable tolerances (incl. round-off floor)
            RunInfo.Forward.uvhConverged=1;
            % (6 Dec 2026) recorded for the adaptive time stepping, which reduces the time step after a solve accepted after stagnating
            % (CtrlVar.ATSReduceTimeStepAfterAcceptedStagnation; AdaptiveTimeSteppingIterationBased.m)
            if CtrlVar.CurrentRunStepNumber>=1
                RunInfo.Forward.uvhStagnatedAccepted(CtrlVar.CurrentRunStepNumber)=rForce ;
            end
            if CtrlVar.InfoLevelNonLinIt>=1
                fprintf(' SSTREAM(uvh) (time|dt)=(%g|%g): Backtracking stagnated, but rForce=%-g is below the acceptable tolerances (round-off floor %-g). Solution accepted. \n',CtrlVar.time,CtrlVar.dt,rForce,rForceFloor)
            end
        else
            RunInfo.Forward.uvhConverged=0;
            RunInfo.Forward.uvhStalled=true ;
        end
        RunInfo.Forward.uvhrForce=rForce ;
        break
    end

    rRatioMin=0.98 ;
    rRatio=r/r0;
    rRatioVector(mod(iteration,3)+1)=rRatio;

    if all(rRatioVector>rRatioMin)

        if CtrlVar.InfoLevelNonLinIt>=1
            fprintf(' SSTREAM(uvh) (time|dt)=(%g|%g): uvh iteration stagnated! r/r0=%-g ratio greater than %g \n Exiting non-lin iteration with r=%-g  after %-i iterations. \n',...
                CtrlVar.time,CtrlVar.dt,r/r0,rRatioMin,r,iteration) ;
        end

        % The solution is judged to have converged only if rForce is below the desired force tolerance. Otherwise the iteration has
        % stalled. Whether the residual is small enough for this to be dealt with by updating the active set, rather than by reducing
        % the time step, is decided by the calling routine (uvhRootFinding), based on RunInfo.Forward.uvhrForce.
        RunInfo.Forward.uvhrForce=rForce ;
        if uvhResidualsCriteria(CtrlVar,rForce,rWork,iteration,true,rForceFloor)   % (8 Oct 2026) accepted if below the acceptable tolerances (incl. round-off floor)
            RunInfo.Forward.uvhConverged=true;
            % (6 Dec 2026) recorded for the adaptive time stepping, which reduces the time step after a solve accepted after stagnating
            % (CtrlVar.ATSReduceTimeStepAfterAcceptedStagnation; AdaptiveTimeSteppingIterationBased.m)
            if CtrlVar.CurrentRunStepNumber>=1
                RunInfo.Forward.uvhStagnatedAccepted(CtrlVar.CurrentRunStepNumber)=rForce ;
            end
            if CtrlVar.InfoLevelNonLinIt>=1
                fprintf(' SSTREAM(uvh) (time|dt)=(%g|%g): Stagnated, but rForce=%-g is below the acceptable tolerances (round-off floor %-g). Solution accepted. \n',CtrlVar.time,CtrlVar.dt,rForce,rForceFloor)
            end
        else
            RunInfo.Forward.uvhConverged=false;
            RunInfo.Forward.uvhStalled=true ;
        end

        break

    end



    iteration=iteration+1;


    %% Newton step
    % If I want to use the Newton Decrement (work) criterion I must calculate the Newton
    % step ahead of the cost function


    % (15 Oct 2026) reuse of the Jacobian (modified Newton), see above
    ReuseJacobian = ModNROn && ~ForceFullNewton && ~isempty(dAstore) && LastStepFull && LastReduction<=ModNRReduction && nReuse<ModNRmaxSteps-1 ;
    ForceFullNewton=false ;
    if ReuseJacobian
        gammaPrev=gamma ; r0Prev=r0 ;   % restored if the step is discarded
        CtrlVar.uvhMatrixAssembly.ZeroFields=false; CtrlVar.uvhMatrixAssembly.Ronly=true;
        [UserVar,RunInfo,Ruvh]=uvhAssembly(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1);
        K=Kstore ;
    else
        CtrlVar.uvhMatrixAssembly.ZeroFields=false; CtrlVar.uvhMatrixAssembly.Ronly=false;
        [UserVar,RunInfo,Ruvh,K]=uvhAssembly(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1);
    end

    if ~isempty(L)
        frhs=-Ruvh-L'*luvh;                    % Lagrangian of the total augmented cost function 
        grhs=cuvh-L*[F1.ub;F1.vb;F1.h];
    else
        frhs=-Ruvh;
        grhs=[];
    end

    %

    % (17 Oct 2026) structural sparsity pattern of the mesh, used by PARDISO (see UaPardisoSolve.m)
    if isfield(MUA,"uvhAssemblyPattern") ; uvhPattern=MUA.uvhAssemblyPattern ; else ; uvhPattern=[] ; end
    tSolve=tic;
    if ModNROn   % (15 Oct 2026) keep, or reuse, the decomposition
        if ReuseJacobian
            [duvh,dl]=solveKApe(K,L,frhs,grhs,[dub;dvb;dh],dl,CtrlVar,dAstore,uvhPattern);
        else
            [duvh,dl,dAstore]=solveKApe(K,L,frhs,grhs,[dub;dvb;dh],dl,CtrlVar,[],uvhPattern);
            Kstore=K ; nReuse=0 ; nFactorisations=nFactorisations+1 ;
        end
    else
        [duvh,dl]=solveKApe(K,L,frhs,grhs,[dub;dvb;dh],dl,CtrlVar,[],uvhPattern);
    end
    RunInfo.CPU.Solution.uvh=RunInfo.CPU.Solution.uvh+toc(tSolve);

    dub=duvh(1:MUA.Nnodes) ;  dvb=duvh(MUA.Nnodes+1:2*MUA.Nnodes); dh=duvh(2*MUA.Nnodes+1:end);


    CtrlVar.TestForPosDefAlongNewtonDirection=false;

    if CtrlVar.TestForPosDefAlongNewtonDirection

        %% Testing for pos definiteness along Newton direction
        % 
        % 
        % General pos. def is here defined as x'H x > 0 for any x
        %
        % This definition does NOT require H to be symmetric, only that the symmetric part of H is pos definite in the
        % sense that all eigenvalues are real and positive.
        %
        % For minimization along a given direction, the condition required is usually only that x'H x >0 in the search
        % direction x. When using trust region methods, this is not required.
        %
        % H is positive definite if and only if its symmetrical part, (H+H')/2, is positive definite.
        %
        % It is possible that while H is not pos. def, that x'Hx>0 for x selected as the Newton direction.
        %
        %%

        O=sparse(size(L,1),size(L,1)) ;
        H=[K L' ; L O];

        PD1=full(duvh'*K*duvh) ;
        PD2=full([duvh;dl]'*H*[duvh;dl]) ;
        % fprintf("Pos def test: %g \t %g \n",PD1,PD2)
        if PD1 <0 || PD2 < 0

            fprintf("Newton direction not pos def! \n")
            fprintf("Saving data for inspection in NewtonDirectionNotPosDef.mat \n")
            save("NewtonDirectionNotPosDef.mat","UserVar","RunInfo","CtrlVar","MUA","F0","F1","l1","BCs1","K","L","duvh","dl","frhs","grhs")

        end
    end

    Func=@(gamma) CalcCostFunctionNRuvh(UserVar,RunInfo,CtrlVar,MUA,F1,F0,l1,BCs1,dub,dvb,dh,dl,L,luvh,cuvh,gamma,Fext0) ;
    % (15 Oct 2026) The residual measures at gamma=0 are calculated from the residual assembled above (frhs, grhs), without a further
    % assembly. (Previously Func(0), ie a further assembly of the same residual.)
    LineSearchMethod="rLineminUa3" ; if isfield(CtrlVar,"NewtonLineSearch") && isfield(CtrlVar.NewtonLineSearch,"Method") ; LineSearchMethod=string(CtrlVar.NewtonLineSearch.Method) ; end
    if LineSearchMethod=="rLineminUa2"   % the previous implementation, including a further assembly of the residual at gamma=0 (for comparison only)
        gamma=0 ; [~,UserVar,RunInfo,rForce0,rWork0,D20]=Func(gamma); rBlocks0=[nan nan nan nan] ;
    else
        gamma=0 ; [rForce0,rWork0,D20,rBlocks0]=uvhResidualMeasures(CtrlVar,MUA,frhs,grhs,cuvh,Fext0,dub,dvb,dh,dl) ;
    end

    % (15 Oct 2026) Optionally, save the state of this iteration (for testing the Jacobian afterwards with TestuvhJacobian.m), or test
    % the Jacobian now. See CtrlVar.uvhSaveNewtonSystem and CtrlVar.uvhTestJacobian in Ua2D_DefaultParameters.m.
    if isfield(CtrlVar,"uvhSaveNewtonSystem") && CtrlVar.uvhSaveNewtonSystem.Save
        SaveuvhNewtonState(UserVar,CtrlVar,MUA,F0,F1,l1,BCs1,[dub;dvb;dh],dl,iteration,rForce0) ;
    end
    if isfield(CtrlVar,"uvhTestJacobian") && uvhNewtonStateSelected(CtrlVar.uvhTestJacobian,CtrlVar,iteration)
        TestuvhJacobian(UserVar,CtrlVar,MUA,F0,F1,l1,BCs1,struct("NewtonDirection",[dub;dvb;dh],"Info",struct("State",1,"RunStep",CtrlVar.CurrentRunStepNumber,"time",CtrlVar.time,"Solve",NaN,"Iteration",iteration,"r0",rForce0))) ;
    end

    if iteration==1  % save the first r value for plotting, etc
        rVector.gamma(1)=gamma;
        rVector.ruv(1)=NaN;
        rVector.rWork(1)=rWork0;
        rVector.rForce(1)=rForce0 ;
        rVector.D2(1)=D20 ;
        rVector.Direction(1)="    ";
    end

    %% line search along the Newton direction

    func=@(gamma,Du,Dv,Dh,Dl) CalcCostFunctionNRuvh(UserVar,RunInfo,CtrlVar,MUA,F1,F0,l1,BCs1,Du,Dv,Dh,Dl,L,luvh,cuvh,gamma,Fext0) ;


    if ReuseJacobian
        % (15 Oct 2026) Step with the reused Jacobian: only the full step is tried. It is accepted if it reduces r by at least the
        % factor ModNRAccept, or if it meets the convergence criteria. Otherwise it is discarded, and a full Newton step is done at the
        % same point (the variables used at the start of the loop are restored).
        [r1,OutLS]=uvhLineSearchMerit(func,1,dub,dvb,dh,dl) ;
        AcceptStep = r1<=ModNRAccept*rForce0 || uvhResidualsCriteria(CtrlVar,OutLS.rForce,OutLS.rWork,iteration,true,uvhResidualRoundOffFloor(CtrlVar,MUA,F1,Fext0)) ;
        if AcceptStep
            r0=rForce0 ; gamma=1 ; r=r1 ;
            rForce=OutLS.rForce ; rWork=OutLS.rWork ; D2=OutLS.D2 ; rBlocks=OutLS.rBlocks ;
            Du=dub ; Dv=dvb ; Dh=dh ; Dl=dl ;
            BackTrackInfo=struct("Converged",1,"iarm",0,"Direction","M ","nFuncEval",1,"Infovector",[0 rForce0 ; 1 r1]) ;
            nReuse=nReuse+1 ; nReuseAccepted=nReuseAccepted+1 ;
        else
            nReuseRejected=nReuseRejected+1 ; ForceFullNewton=true ;
            gamma=gammaPrev ; r0=r0Prev ; iteration=iteration-1 ;
            continue
        end
    else
    % (15 Oct 2026) Line search along the Newton direction, selected by CtrlVar.NewtonLineSearch.Method:
    %   "rLineminUa3"      : the logic of rLineminUa2.m, without the unnecessary evaluations of the residual (default)
    %   "NewtonLineSearch" : backtracking with the Armijo condition (NewtonLineSearch.m)
    %   "rLineminUa2"      : the previous implementation, including the unnecessary evaluations (for comparison only)
    switch LineSearchMethod
        case "NewtonLineSearch"
            r0=rForce0 ;
            Out0=struct("rForce",rForce0,"rWork",rWork0,"D2",D20,"rBlocks",rBlocks0) ;
            FuncLS=@(g) uvhLineSearchMerit(func,g,dub,dvb,dh,dl) ;
            [gamma,r,OutLS,BackTrackInfo]=NewtonLineSearch(FuncLS,r0,Out0,-2*r0,CtrlVar) ;
            rForce=OutLS.rForce ; rWork=OutLS.rWork ; D2=OutLS.D2 ; rBlocks=OutLS.rBlocks ;
            Du=gamma*dub ; Dv=gamma*dvb ; Dh=gamma*dh ; Dl=gamma*dl ;
        case {"rLineminUa3","rLineminUa2"}
            dJdu=frhs(1:MUA.Nnodes); dJdv=frhs(MUA.Nnodes+1:2*MUA.Nnodes); dJdh=frhs(2*MUA.Nnodes+1:3*MUA.Nnodes); dJdl=grhs ;
            Normalisation=Fext0'*Fext0+1000*eps;
            if LineSearchMethod=="rLineminUa2"
                r0=func(0,dub,dvb,dh,dl) ;
                r1=func(1,dub,dvb,dh,dl) ;
                [gamma,r,Du,Dv,Dh,Dl,BackTrackInfo,rForce,rWork,D2,rBlocks] =rLineminUa2(CtrlVar,UserVar,func,r0,r1,K,L,dub,dvb,dh,dl,dJdu,dJdv,dJdh,dJdl,Normalisation,MUA.M);
            else
                r0=rForce0 ;   % from the assembled residual; the residual at gamma=1 is evaluated in rLineminUa3
                [gamma,r,Du,Dv,Dh,Dl,BackTrackInfo,rForce,rWork,D2,rBlocks] =rLineminUa3(CtrlVar,UserVar,func,r0,NaN,K,L,dub,dvb,dh,dl,dJdu,dJdv,dJdh,dJdl,Normalisation,MUA.M);
            end
        otherwise
            error("SSTREAM_TransientImplicit:LineSearchMethod","Unknown CtrlVar.NewtonLineSearch.Method: %s",LineSearchMethod)
    end
    end
    LastStepFull=(gamma==1) ; LastReduction=r/r0 ;   % (15 Oct 2026) used to decide whether the Jacobian is reused in the next iteration


    %%

    % slope0=-2*r0 ;
    % [gamma,r,BackTrackInfo]=BackTracking(slope0,1,r0,r1,Func,CtrlVar);

    RunInfo.BackTrack=BackTrackInfo;
    rVector.gamma(iteration+1)=gamma;
    rVector.ruv(iteration+1)=NaN;
    rVector.rWork(iteration+1)=rWork;
    rVector.rForce(iteration+1)=rForce ;
    rVector.D2(iteration+1)=D2 ;
    rVector.Direction(iteration+1)=RunInfo.BackTrack.Direction;


    %% If desired, plot residual along search direction
    if CtrlVar.InfoLevelNonLinIt>=2 && CtrlVar.doplots==1
        nnn=20;
        gammaTestVector=zeros(nnn,1) ; rForceTestvector=zeros(nnn,1);  rWorkTestvector=zeros(nnn,1); rD2Testvector=zeros(nnn,1);
        Upper=2.2;
        Lower=-1 ;
        if gamma>0.7*Upper ; Upper=2*gamma; end
        for I=1:nnn
            gammaTest=(Upper-Lower)*(I-1)/(nnn-1)+Lower;
            [~,~,~,rForceTest,rWorkTest,D2Test]=Func(gammaTest);
            %[rTest,~,~,rForceTest,rWorkTest,D2Test]=CalcCostFunctionNRuvh(UserVar,RunInfo,CtrlVar,MUA,F1,F0,dub,dvb,dh,dl,L,luvh,cuvh,gammaTest,Fext0);
            gammaTestVector(I)=gammaTest ; rForceTestvector(I)=rForceTest; rWorkTestvector(I)=rWorkTest;  rD2Testvector(I)=D2Test;
        end

        gammaZero=min(abs(gammaTestVector)) ;
        if gammaZero~=0
            [~,~,~,rForceTest,rWorkTest,D2Test]=Func(0);
            % [rTest,~,~,rForceTest,rWorkTest,D2Test]=CalcCostFunctionNRuvh(UserVar,RunInfo,CtrlVar,MUA,F1,F0,dub,dvb,dh,dl,L,luvh,cuvh,0,Fext0);
            gammaTestVector(nnn+1)=0 ; rForceTestvector(nnn+1)=rForceTest; rWorkTestvector(nnn+1)=rWorkTest;  rD2Testvector(nnn+1)=D2Test;
        end

        [gammaTestVector,ind]=unique(gammaTestVector) ; rForceTestvector=rForceTestvector(ind) ; rWorkTestvector=rWorkTestvector(ind) ; rD2Testvector=rD2Testvector(ind) ;
        [gammaTestVector,ind]=sort(gammaTestVector) ; rForceTestvector=rForceTestvector(ind) ; rWorkTestvector=rWorkTestvector(ind) ; rD2Testvector=rD2Testvector(ind) ;
    

        SlopeForce=-2*rForce0;
        SlopeWork=-2*rWork0;
        SlopeD2=-D20;
        CtrlVar.MinimisationQuantity="Force Residuals";   % (15 Oct 2026) the force residual is always the merit function
        PlotCostFunctionsVersusGamma(CtrlVar,RunInfo,gamma,r,iteration,"-uvh-",...
            gammaTestVector,rForceTestvector,rWorkTestvector,rD2Testvector,...
            SlopeForce,SlopeWork,SlopeD2,rForce,rWork,D2);

    end



    %% update variables


    %F1.ub=F1.ub+gamma*dub;
    %F1.vb=F1.vb+gamma*dvb;
    %F1.h=F1.h+gamma*dh;
    %luvh=luvh+gamma*dl;

    F1.ub=F1.ub+Du;
    F1.vb=F1.vb+Dv;
    F1.h=F1.h+Dh;
    luvh=luvh+Dl;

    l1.ubvb=luvh(1:nlubvb) ;  l1.h=luvh(nlubvb+1:end);

    %% (14 Oct 2026) Early exit if free nodes have non-positive ice thickness
    % If nodes that are not constrained (ie not in the active set) have non-positive ice thickness, the momentum equations are locally
    % ill-posed (the viscous stiffness is proportional to h, and the driving stress is not monotone in h), and the Newton-Raphson
    % iteration typically stagnates. This happens in particular after nodes have been released by the active-set update, but the
    % unconstrained solution then has thicknesses well below ThickMin at these nodes. The solution of this solve will be discarded anyway,
    % as these nodes are then activated in the next active-set update. The iteration is therefore ended here, if the same free nodes
    % have non-positive thickness in two consecutive iterations. This is only done if allowed by the calling routine (uvhRootFinding),
    % ie if a further active-set iteration is possible.
    if isfield(CtrlVar,"uvhEarlyExitNegativeThicknessAllowed") && CtrlVar.uvhEarlyExitNegativeThicknessAllowed
        hExit=0 ;
        if isfield(CtrlVar,"ActiveSet") && isfield(CtrlVar.ActiveSet,"EarlyExitThickness") ; hExit=CtrlVar.ActiveSet.EarlyExitThickness ; end
        NegativeFreeNodes=setdiff(find(F1.h<=hExit),[BCs1.hPosNode(:);BCs1.hFixedNode(:)]) ;
        if isfield(CtrlVar,"ActiveSet") && isfield(CtrlVar.ActiveSet,"ExcludeNodesOfBoundaryElements") && CtrlVar.ActiveSet.ExcludeNodesOfBoundaryElements
            NegativeFreeNodes=setdiff(NegativeFreeNodes,unique(MUA.connectivity([MUA.Boundary.Elements{:}]',:))) ;
        end
        if ~isempty(intersect(NegativeFreeNodes,NegativeFreeNodesLastIteration))
            if CtrlVar.InfoLevelNonLinIt>=1
                fprintf(' SSTREAM(uvh) (time|dt)=(%g|%g): %i free node(s) with non-positive ice thickness (min %g) in two consecutive iterations. Iteration ended after %i iterations, active set to be updated. \n',...
                    CtrlVar.time,CtrlVar.dt,numel(NegativeFreeNodes),min(F1.h(NegativeFreeNodes)),iteration) ;
            end
            RunInfo.Forward.uvhConverged=0;
            RunInfo.Forward.uvhStalled=false ;
            RunInfo.Forward.uvhExitNegativeThickness=true ;
            RunInfo.Forward.uvhrForce=rForce ;
            break
        end
        NegativeFreeNodesLastIteration=NegativeFreeNodes ;
    end



    temp=CtrlVar.ResetThicknessToMinThickness;
    if ~CtrlVar.ResetThicknessInNonLinLoop
        CtrlVar.ResetThicknessToMinThickness=0;
    end

    % make sure to update s and b as well!
    [F1.b,F1.s]=Calc_bs_From_hBS(CtrlVar,MUA,F1.h,F1.S,F1.B,F1.rho,F1.rhow);

    CtrlVar.ResetThicknessToMinThickness=temp;


    if ~isempty(L)
        BCsError=norm(L*[F1.ub;F1.vb;F1.h]-cuvh);
    else
        BCsError=0;
    end



    if CtrlVar.InfoLevelNonLinIt>=100  && CtrlVar.doplots==1

        PlotForceResidualVectors2(CtrlVar,MUA,F1,"uvh",Ruvh,L,luvh,iteration) ;


        UaPlots(CtrlVar,MUA,F1,[Du Dv],GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="(Du,Dv) increments");
        title(sprintf("velocity increment ($\\Delta u,\\Delta v$) at t=%g \n NR iteration=%i ",CtrlVar.time,iteration),Interpreter="latex")

        UaPlots(CtrlVar,MUA,F1,Dh,GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="Dh increment");
        ModifyColormap ;
        title(sprintf("ice thickness increment ($\\Delta h$) at t=%g \n NR iteration=%i ",CtrlVar.time,iteration),Interpreter="latex")

    end

    if CtrlVar.InfoLevelNonLinIt>=1

    

        fprintf(...
            'NR-SSTREAM(uvh):%3u/%-2u g%2s=%-14.7g  r/r0=%-14.7g   r0=%-14.7g  r=%-14.7g  rForce=%-14.7g  rWork=%-14.7g  ru=%-14.7g \t rv=%-14.7g \t rh=%-14.7g \t rBCs=%g \n ',...
            iteration,RunInfo.BackTrack.iarm, RunInfo.BackTrack.Direction,gamma,r/r0,r0,r,rForce,rWork,rBlocks);

    end



    BackTrackSteps=BackTrackSteps+RunInfo.BackTrack.iarm ;


end

% 2024-08-18: I noticed that above I had not updated GF. This will not affect the solution because GF is not used at all when
% solving the system, also GF is already re-calculated in Ua2D.m after this call anyhow. But is feels that this should be
% updated nevertheless here ahead of return, both for GF to be in correct state on return, and also for eventual plotting
% purposes within this routine.
%
% h1Ahead=F1.h; GF1Ahead=F1.GF ;
[F1.b,F1.s,F1.h,F1.GF]=Calc_bs_From_hBS(CtrlVar,MUA,F1.h,F1.S,F1.B,F1.rho,F1.rhow,F1.GF);


%% return calculated values at the end of the time step
%F1.ub=ub ; F1.vb=vb ; F1.h=h; l1.ubvb=luv1  ; l1.h=lh;


%%

%% print/plot some info

if CtrlVar.InfoLevelNonLinIt>=2 && iteration >= 1 && CtrlVar.doplots==1
    Plot_rVector(CtrlVar,iteration,FigNames,rVector);
end
if CtrlVar.InfoLevelNonLinIt>=5 && CtrlVar.doplots==1
    Plot_DiagnosticsForConvergenceAnalysis(CtrlVar,MUA,F0,F1,u1Start,v1Start,h1Start);
end


if ~isempty(L)
    if BCsError>10*eps
        fprintf(CtrlVar.fidlog,'Norm of BCs residuals is %14.7g  \n ',BCsError);
    end
end


tEnd=toc(tStart);



if iteration > CtrlVar.NRitmax
    fprintf(CtrlVar.fidlog,'Warning: maximum number of NRuvh iterations %-i reached \n',CtrlVar.NRitmax);
    warning('SSTREAM_TransientImplicit:MaxIterationReached','SSTREAM2NR exits because maximum number of iterations %-i reached \n',CtrlVar.NRitmax)
end


if numel(RunInfo.Forward.uvhIterations) < CtrlVar.CurrentRunStepNumber
    RunInfo.Forward.uvhIterations=[RunInfo.Forward.uvhIterations;RunInfo.Forward.uvhIterations+NaN];
    RunInfo.Forward.uvhResidual=[RunInfo.Forward.uvhResidual;RunInfo.Forward.uvhResidual+NaN];
    RunInfo.Forward.uvhBackTrackSteps=[RunInfo.Forward.uvhBackTrackSteps;RunInfo.Forward.uvhBackTrackSteps+NaN];
end

RunInfo.Forward.uvhIterations(CtrlVar.CurrentRunStepNumber)=iteration ;
RunInfo.Forward.uvhResidual(CtrlVar.CurrentRunStepNumber)=r;
RunInfo.Forward.uvhBackTrackSteps(CtrlVar.CurrentRunStepNumber)=BackTrackSteps ;



return
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Plot_rVector(CtrlVar,iteration,FigNames,rVector)



    figNR=FindOrCreateFigure(FigNames+"NR-uvh r"); clf(figNR) ;
    yyaxis left
    semilogy(0:iteration,rVector.rForce(1:iteration+1),'-') ;
    ylabel('$r_{\mathrm{Force}}^2$',Interpreter='latex')
    text(0:iteration,rVector.rForce(1:iteration+1),extractBefore(rVector.Direction(1:iteration+1),3),HorizontalAlignment="center") ;
    yyaxis right
    semilogy(0:iteration,rVector.rWork(1:iteration+1),'o-') ;
    ylabel('$r_{\mathrm{Work}}^2$',Interpreter='latex')

    title('Force and Work residuals (NR $uvh$ transient step)',Interpreter='latex') ;
    subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")
    xlabel('Iteration',Interpreter='latex') ;

    drawnow

end

function Plot_DiagnosticsForConvergenceAnalysis(CtrlVar,MUA,F0,F1,u1Start,v1Start,h1Start)
%%
[~,xGL0,yGL0]=UaPlots(CtrlVar,MUA,F0,"-uv-",GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="(u0,v0) at start of NR iteration") ;
title("$(u_b,v_b)$ at start of time step",Interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")

UaPlots(CtrlVar,MUA,F1,"-uv-",GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="(u1,v1) at end of NR iteration") ;
title("Converged $(u_b,v_b)$ at end of time step",Interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")

UaPlots(CtrlVar,MUA,F1,[F1.ub-F0.ub,F1.vb-F0.vb],GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="(u1-v0,v1-v0) at end of NR iteration") ;
hold on ; plot(xGL0/CtrlVar.PlotXYscale,yGL0/CtrlVar.PlotXYscale,"m--")
title("Change in $(u_b,v_b)$ during time step",Interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")

UaPlots(CtrlVar,MUA,F1,[F1.ub-u1Start,F1.vb-v1Start],GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="change in u1 during NR iteration from initial guess") ;
title("Change in converged $(u_b,v_b)$ from initial explicit guess",Interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")
hold on ; plot(xGL0/CtrlVar.PlotXYscale,yGL0/CtrlVar.PlotXYscale,"m--")

UaPlots(CtrlVar,MUA,F1,F1.h,GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="h1") ;
hold on ; plot(xGL0/CtrlVar.PlotXYscale,yGL0/CtrlVar.PlotXYscale,"m--")
title("Converged ice thickness ($h_1$). Markers show locations where $h_1\le h_{\mathrm{min}}$",Interpreter="latex")
I=F1.h<=CtrlVar.ThickMin ;
plot(F1.x(I)/CtrlVar.PlotXYscale,F1.y(I)/CtrlVar.PlotXYscale,'+m',MarkerSize=3)  ;
plot(F1.x(I)/CtrlVar.PlotXYscale,F1.y(I)/CtrlVar.PlotXYscale,'om',MarkerSize=3)
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")

UaPlots(CtrlVar,MUA,F1,F1.h-h1Start,GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="change in h1 during NR iteration from initial guess") ;
hold on ; plot(xGL0/CtrlVar.PlotXYscale,yGL0/CtrlVar.PlotXYscale,"m--")
title("Change in converged ice thickness ($h_1$) from initial guess",Interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")


UaPlots(CtrlVar,MUA,F1,F1.h-F0.h,GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="h1-h0 during NR iteration") ;
hold on ; plot(xGL0/CtrlVar.PlotXYscale,yGL0/CtrlVar.PlotXYscale,"m--")

title("Change in ice thickness during time step,  $h_1-h_0$  ",Interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")

[tbx0,tby0,~,~,HeInt0] = CalcBasalTraction(CtrlVar,[],MUA,F0,PlotResults=true,FigureTitle=" F0 ",FigureName=" F0 ") ;
[tbx1,tby1,~,~,HeInt1] = CalcBasalTraction(CtrlVar,[],MUA,F1,PlotResults=true,FigureTitle=" F1 ",FigureName=" F1 ") ;

dbx=tbx1-tbx0;
dby=tby1-tby0;

[xint,yint] = CalcIntegrationPointsCoordinates(MUA) ;
fdbt=FindOrCreateFigure("change in integration points traction ") ;  clf(fdbt);
cbar=QuiverColorGHG(xint/CtrlVar.PlotXYscale,yint/CtrlVar.PlotXYscale,dbx,dby,[]) ;
hold on
PlotGroundingLines(CtrlVar,MUA,F1.GF,[],[],[],color="k");
PlotGroundingLines(CtrlVar,MUA,F0.GF,[],[],[],color="m",LineWidth=1.5,LineStyle='--') ;
PlotCalvingFronts(CtrlVar,MUA,F1,color="b");
PlotMuaBoundary(CtrlVar,MUA,"k--");
title(cbar,"(kPa)")
title("Change in basal tractions at integration points during time increment",Interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")

cbar=UaPlots(CtrlVar,MUA,F1,F1.GF.node-F0.GF.node,GetRidOfValuesDownStreamOfCalvingFronts=false,GroundingLineColor="k",FigureTitle="F1.GF.node-F0.GF.node") ;
hold on
PlotGroundingLines(CtrlVar,MUA,F0.GF,[],[],[],color="m",LineWidth=1.5,LineStyle='--') ;
title("Change in GF.node during time increment (F1.GF.node-F0.GF.node)",Interpreter="latex")
title(cbar,"")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")


cbar=UaPlots(CtrlVar,MUA,F1,HeInt1-HeInt0,FigureTitle="HeInt1- Heint0") ;
hold on
PlotGroundingLines(CtrlVar,MUA,F0.GF,[],[],[],color="m",LineWidth=1.5,LineStyle='--') ;
title("$\Delta \mathcal{H}(h-h_f)$ at integration points",interpreter="latex")
subtitle(sprintf("t=%g   dt=%g",CtrlVar.time,CtrlVar.dt),Interpreter="latex")
title(cbar,"",interpreter="latex")

drawnow
end


function [f,Out]=uvhLineSearchMerit(func,gamma,dub,dvb,dh,dl)
% (15 Oct 2026) Merit function and further quantities for NewtonLineSearch.m. The step gamma*[dub;dvb;dh;dl] is passed as the
% displacement at unit step length, so that D2 and rWork refer to the step actually taken (as previously in rLineminUa2.m).
[f,~,~,rForce,rWork,D2,rBlocks]=func(1,gamma*dub,gamma*dvb,gamma*dh,gamma*dl) ;
Out=struct("rForce",rForce,"rWork",rWork,"D2",D2,"rBlocks",rBlocks) ;
end
