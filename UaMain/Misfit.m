





function [I,dIdp,Psi_x,Psi_y,F,dFduv,MisfitInfo]=Misfit(CtrlVar,MUA,BCs,F,l,Priors,Meas,BCsAdjoint,dFduv,dhdtIsCurrent)

persistent MuwCache MvwCache MeshKeyCache wuCache wvCache   % (5 Dec 2026) weighted mass matrices, see below

% (5 Dec 2026) F.dhdt is taken as it is if the caller states that it is current (dhdtIsCurrent=true, as in JGH.m, which calculates it
% for the same forward solution just before), and is otherwise calculated here as before (previously it was always calculated twice
% per evaluation). The forward problem is still solved again below before the adjoint solve: skipping that repeated solve was tested
% and made the solution less accurate, so that the finite-difference checks of TestInverseHessianEndToEnd.m failed in 4 of 5 cases.
dhdtCurrent=nargin>=10 && ~isempty(dhdtIsCurrent) && dhdtIsCurrent ;

narginchk(9,10)   % (5 Dec 2026) optional 10th input dhdtIsCurrent
nargoutchk(6,7)


%%
%
%           J(q(p),p) = I(q(p)) + R(p)
%
% Forward model:   f(q(p),p)=0
%
%
% Calculate data misfit functions and gradients with respect to control
% variable p containing and the state variable q.
%
% The control variable p can involve A, B, C.
%
% The adjoint method is used to calculate the derivatives
%
% The misfit term, $I$, on the form
%
% $$I= \|u-u_{\mathrm{Meas}} \| +  \|v-v_{\mathrm{Meas}} \| + \| \dot{h}-\dot{h}_{\mathrm{Meas}} \| $$
%
% where
%
% $$ \dot{h} = a - \partial_x (u h ) - \partial_y (v h) $$
%
% that is
%
% $$I= \|u-u_{\mathrm{Meas}} \| +  \|v-v_{\mathrm{Meas}} \| + \| (\left ( a - \partial_x (u h ) - \partial_y (v h)  \right ) -\dot{h}_{\mathrm{Meas}} \| $$
%
% Thus, the misfit term is not an explicit function of $\dot{h}$
%
% $$I=I(u(p),v(p)) $$
%
% where $p$ are the parameters we want to invert for, i.e. any or all of $A$, $B$ and $C$.
%
% Since $\dot{h}$ is already expressed directly in terms of $u$ and $v$ using the mass-conservation equation, the forward
% model consists of the momentum equations only.
%
% Solving the forward model is
%
% $$\partial F /\partial u = \partial I/\partial u $$
%
% The partial derivatives of $I$ are straightforward to calculate, apart from
%
% $$\partial I_{\dot{h}} / \partial u$$
%
% which more correctly should be written as
%
% $$\delta I_{\dot{h}} \, \delta u $$
%
%%




DAI=[];
dCIhdot=[] ;   % (7 Dec 2026) explicit derivative of the dh/dt misfit with respect to C (frictional melt), see below
dHIhdot=[] ;   % (7 Dec 2026) derivative of the dh/dt misfit with respect to the water depth H=S-B at fixed h (frictional melt, inversion for B)
DBI=[];
DCI=[];
dIdp=[] ;

Psi_x=[]; Psi_y=[]; 


[is_uv_meas,is_dhdt_meas]=is_uv_dhdt_Meas(CtrlVar);
[isA,isB,isC] = isABC(CtrlVar) ;

% (15 Dec 2026) The forward solution is brought to full convergence here, before the misfit and its derivatives with respect to the
% velocities are evaluated (previously this was done only for the gradient, after the misfit had been evaluated, see Step 1 below).
% The forward solve ahead of the call (eg in JGH.m) stops at the tolerance CtrlVar.uvDesiredForceTolerance, which leaves a relative
% force residual of up to about 1e-8. One further Newton iteration from there converges to round-off. Evaluating I, its derivatives,
% the adjoint and the explicit derivatives all at the same, fully converged velocities makes the cost function and its gradient
% consistent: before, I was evaluated with the velocities before this iteration and the gradient with those after it, and the
% finite-difference error of the gradient stopped decreasing at a relative level of up to about 4e-7 (eg with lmin=25 m, where the
% first solve happened to stop with a larger residual).
if CtrlVar.Inverse.CalcGradI && any(lower(CtrlVar.Inverse.DataMisfit.GradientCalculation)==["adjoint","-adjoint-"])
    [~,~,F,l,dFduv]= uv([],[],CtrlVar,MUA,BCs,F,l);
    dhdtCurrent=false ;
end

if is_dhdt_meas && ~dhdtCurrent
    [~,F.dhdt]=dhdtExplicit([],CtrlVar,MUA,F,BCs);
end


%% Calculate misfit term I and its (explicit) gradients with respect to the state variable q, i.e. u and v
%
% This is straightforward as the data misfit terms are explicit functions of the state variables u and v.
%


Iuv=0 ; Ihdot=0 ;
duIdu=zeros(MUA.Nnodes,1) ;
dvIdv=zeros(MUA.Nnodes,1) ;

duIhdot=zeros(MUA.Nnodes,1);
dvIhdot=zeros(MUA.Nnodes,1);
dhIhdot=zeros(MUA.Nnodes,1) ;


if ~isfield(MUA,"M")
    MUA.M=MassMatrix2D1dof(MUA);
end

if is_uv_meas && is_uv_points_misfit(CtrlVar)

    % "-points-" formulation (CtrlVar.Inverse.DataMisfit.uv.Method="-points-"): the modelled velocities are evaluated at the
    % measurement locations (the mesh is brought to the data), as for the direct measurements of B, with uncorrelated errors and no
    % normalisation with the area of the domain. See PointDataMisfit.m and CreatePointMeasurements.m. (14 November 2026)
    if isempty(Meas.uvCorr)
        [Iu,duIdu]=PointDataMisfit(Meas.uvO,Meas.usData,Meas.usErr,F.ub);
        [Iv,dvIdv]=PointDataMisfit(Meas.uvO,Meas.vsData,Meas.vsErr,F.vb);
    else   % (23 Nov 2026) spatially correlated errors, see CorrelatedPointDataMisfit.m
        [Iu,duIdu]=CorrelatedPointDataMisfit(CtrlVar,MUA,Meas.uvO,Meas.usData,Meas.usErr,F.ub,Meas.uvCorr);
        [Iv,dvIdv]=CorrelatedPointDataMisfit(CtrlVar,MUA,Meas.uvO,Meas.vsData,Meas.vsErr,F.vb,Meas.uvCorr);
    end
    Iuv=Iu+Iv;

elseif is_uv_meas

    % "-nodal-integral-" formulation (default).
    %
    % Consistent discretisation of
    %
    % $$ I_{uv} = \frac{1}{2\mathcal{A}} \int \! \int \left( \frac{(u-u_{\mathrm{Meas}})^2}{u_{err}^2} + \frac{(v-v_{\mathrm{Meas}})^2}{v_{err}^2} \right) dx \, dy $$
    %
    % using weighted mass matrices, (M_w)_{pq} = < w \phi_p , \phi_q >, with the nodal weights w=1/err^2 interpolated to the
    % integration points.
    %
    % Previously the residuals were divided by the nodal errors before applying the (unweighted) mass matrix. That is only
    % correct if the errors are constant over each element, and otherwise weights the misfit inconsistently where the errors
    % vary within elements, for example where the errors are inflated to mask data gaps.
    %
    %
    wu=1./full(diag(Meas.usCov));
    wv=1./full(diag(Meas.vsCov));
    % (5 Dec 2026) Muw and Mvw depend only on the mesh and the data errors, which do not change during an inversion. They are
    % therefore assembled once and reused while MUA (MeshKey, or the number of nodes and elements) and the weights are unchanged.
    % Previously they were assembled at every evaluation of the cost function (about 5% of the time of an inversion).
    MeshKeyNow=MisfitMeshKey(MUA) ;
    if isempty(MuwCache) || ~isequal(MeshKeyNow,MeshKeyCache) || ~isequal(wu,wuCache) || ~isequal(wv,wvCache)
        [~,MuwCache]=GeneralizedMassAndStiffnessAssembly([],CtrlVar,MUA,wu,0,0,0);
        [~,MvwCache]=GeneralizedMassAndStiffnessAssembly([],CtrlVar,MUA,wv,0,0,0);
        MeshKeyCache=MeshKeyNow ;
        wuCache=wu ;
        wvCache=wv ;
    end
    Muw=MuwCache ;
    Mvw=MvwCache ;

    usres=F.ub-Meas.us;
    vsres=F.vb-Meas.vs;

    duIdu=(Muw*usres)/MUA.Area;
    dvIdv=(Mvw*vsres)/MUA.Area;
    Iuv=full(usres'*Muw*usres+vsres'*Mvw*vsres)/2/MUA.Area;

end

% Derivatives of the Ihdot misfit term. This is a bit more complicated as I need to take the derivative of the
% mass-conservation equation with respect to v.
%
% BTW, as the regularization term (R), does not depend on v these I derivatives with respect to v are the derivatives of J
% with respect to v.
%
% There is an interesting added aspect to this, because the mass-conservation involves both v and B, i.e. both the output of
% the forward model (v), and the variable which we are inverting for (B), the 'output' of the inverse model. For this reason,
% we have here a contribution from the misfit term (I) to the quantity <\partial_B J, \phi > which otherwise would only arise
% from the regularization term (R).  Therefore, we must here calculate the derivative of the cost function term with respect
% to both u and B. This addition is only needed when inverting for B while also including the hdot cost function term.
%
if is_dhdt_meas
    % when including dhdt meas, there is an extra contribution to the RHS of the adjoint system related to
    %
    % $$ \delta_u J_{\dot{h}} $$ and  $$ \delta_v J_{\dot{h}} $$ and
    %
    %
    [Ihdot,duIhdot,dvIhdot,dhIhdot,dCIhdot,dHIhdot]=EvaluateJhdotAndDerivatives([],CtrlVar,MUA,F,BCs,Meas);

end

I=full(Iuv+Ihdot) ;  %

if nargout>6
    % the individual misfit terms, eg for printing and storing in RunInfo (15 November 2026)
    MisfitInfo.Juv=full(Iuv);       % velocity misfit term
    MisfitInfo.Jhdot=full(Ihdot);   % dh/dt misfit term
end
duvIduv=[duIdu(:)+duIhdot(:);dvIdv(:)+dvIhdot(:)];

if CtrlVar.TestAdjointFiniteDifferenceType=="complex step differentiation"
    CtrlVar.TestForRealValues=false;
end



%% Calculate the (implicit) gradients with respect to the control variable q, i.e. A, B and C
%
%
% Calculate the gradient of the misfit function I with respect to the control variables (model parameters) p (here A and B or C).
%
% This is a bit tricky because I=I(u(p))
%
if CtrlVar.Inverse.CalcGradI


    switch lower(CtrlVar.Inverse.DataMisfit.GradientCalculation)

        case {"fixpoint","fixpointc","-fixpoint-","-fixpointc-"}

            error("Misfit:OptionNoLongerSupported","fixpoint gradients now obsolete and no longer supported")


        case {"adjoint","-adjoint-"}


            %% Inverse problem
            %
            % Forward model:
            %   f(u(p),p)=0
            %
            %% Step 1: solve the non-linear forward problem
            %

            % We need a fully converged solution here
            % (15 Dec 2026) This is now done at the start of this function, ahead of the evaluation of the misfit (see there).
            % Anyhow, it might be the case that just the Misfit.m is called from somewhere else, so one should really do this here as
            % well.

            %% Step 2:  Solve adjoint equation, i.e.   dfuv l = -dJduv
            %
            % $$ \langle \Psi \vert \delta_q \mathcal{F}[\phi_k] \rangle =- \delta_q J[\phi_k] $$
            %
            % fprintf(' Solve adjoint problem \n ')
            % I need to impose boundary conditions on lx and ly
            % if the problem is (fully) adjoint I have exactly the same BC
            % I need to solve
            %
            % [Kxu Kxv Luv'] [lx]        =  [ u-uMeas ]
            % [Kyu Kyv     ] [ly]        =  [ v-vMeas ]
            % [  Luv      0] [lambdauv]     [ Luvrhs  ]
            % All matrices are Nnodes x Nnodes, apart from:
            % Luv is #uv constraints x 2 Nnodes

            MLC_Adjoint=BCs2MLC(CtrlVar,MUA,BCsAdjoint);
            LAdjoint=MLC_Adjoint.ubvbL;
            LAdjointrhs=MLC_Adjoint.ubvbRhs;
            lPsi=zeros(numel(LAdjointrhs),1) ;

      
            RHS_Adjoint=-duvIduv;
            % If the regularization term also depended on the measurements q, ie R=R(u,v) then this would not be correct.

            % Now solve the linear adjoint problem for lambda
            [Psi,lPsi]=solveKApeSymmetric(dFduv,LAdjoint,RHS_Adjoint,LAdjointrhs,[],lPsi,CtrlVar);


            Psi_x=real(Psi(1:MUA.Nnodes)) ;
            Psi_y=real(Psi(MUA.Nnodes+1:2*MUA.Nnodes));

         


            %% Step 3:  <d_p F^* \lambda>,
            %
            % Note that I'm adding the d_p R term in the regularization step.
            %
            % But I need to include a possible <d_p I , \phi> term here.
            %
            % For p=A and p=C, d_p I =0 because I is not an explicit function of A and C
            %
            % But for b, d_b I = p_x (u db)

            if isC

                % $$ \langle  \delta_{C_i} F^x \phi_i | \Psi_x \rangle + \langle  \delta_{C_i} F^y \phi_i| \Psi_y \rangle $$
                dIdC_implicit=dIdCq(CtrlVar,MUA,F,BCs,BCsAdjoint,Psi_x,Psi_y);

                dIdC_explicit=0 ;      % This is the explicit derivative of the misfit term, I, with respect to C. There is no such dependency here
                % (7 Dec 2026) With the basal melt due to frictional heating (CtrlVar.BasalFrictionalMelt) the modelled dh/dt depends on C directly,
                % through the basal drag in a_w, so that the dh/dt misfit has an explicit derivative with respect to C (EvaluateJhdotAndDerivatives.m),
                % here converted to log10(C) as dIdCq.m does for the implicit part.
                if ~isempty(dCIhdot) && any(dCIhdot)
                    dIdC_explicit=dCIhdot ;
                    if contains(lower(CtrlVar.Inverse.InvertFor),'logc')
                        dIdC_explicit=log(10)*F.C.*dIdC_explicit ;
                    end
                end
                % as the misfit term I is not an explicit function of C, so this equals to zero.
                % Note, that there is an explicit dependency on C in the regularization term, but this is added elsewhere (in the
                % Regularisation.m function)

                DCI=dIdC_implicit+dIdC_explicit;  % this is the part of the dI/dC derivative which is due to the implicit dependency
                % of I on C because the velocities depend on C,

            end

            if isA


                dIdA_implicit=dIdAq(CtrlVar,MUA,F,BCs,BCsAdjoint,Psi_x,Psi_y);

                dIdA_explicit=0 ; % No explicit dependency of the misfit term I on A.

                DAI=dIdA_implicit+dIdA_explicit;
            end


            if isB

            
             
                dIdB_implicit=dIdBqGeneral(CtrlVar,MUA,F,BCs,BCsAdjoint,Psi_x,Psi_y) ; 

                [~,dhdB]=dGeometrydB(CtrlVar,F.s,F.S,F.B,F.b,F.rho,F.rhow);
             
                dIdB_explicit=dhdB.*dhIhdot;  % The Ihdot misfit term includes an explicit dependency on B, which is here accounted for.
                % (7 Dec 2026) with the basal frictional melt, a_w also depends on B through the water depth H=S-B at fixed h (dH/dB=-1)
                if ~isempty(dHIhdot)
                    dIdB_explicit=dIdB_explicit-dHIhdot ;
                end

                DBI=dIdB_implicit+dIdB_explicit;
            
            end



        otherwise

            fprintf(" CtrlVar.Inverse.DataMisfit.GradientCalculation has the value %s \n",CtrlVar.Inverse.DataMisfit.GradientCalculation)
            fprintf(" but the only allowed value is ''adjoint'' \n")
            error(" which case? ")

    end

    dIdp=[DAI;DBI;DCI] ;  % 2026 Feb

  
end




end




function Key=MisfitMeshKey(MUA)
% (5 Dec 2026) identifies the mesh for the cache of the weighted mass matrices
if isfield(MUA,"MeshKey") && ~isempty(MUA.MeshKey)
    Key=MUA.MeshKey ;
else
    Key=[MUA.Nnodes MUA.Nele] ;
end
end
