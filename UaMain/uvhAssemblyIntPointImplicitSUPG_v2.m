








function   [Tx,Fx,Ty,Fy,Th,Fh,Kxu,Kxv,Kyu,Kyv,Kxh,Kyh,Khu,Khv,Khh,taux,tauy,etaint,Heint]=...
    uvhAssemblyIntPointImplicitSUPG_v2(Iint,ndim,MUA,...
    bnod,hnod,unod,vnod,AGlennod,nnod,Cnod,mnod,qnod,muknod,V0nod,h0nod,u0nod,v0nod,as0nod,ab0nod,as1nod,ab1nod,dadhnod,Bnod,Snod,rhonod,...
    LSFMasknod,hBCsMasknod,...
    uonod,vonod,Conod,monod,uanod,vanod,Canod,manod,...
    CtrlVar,rhow,g,Ronly,ca,sa,dt,kHint,...
    Tx,Fx,Ty,Fy,Th,Fh,Kxu,Kxv,Kyu,Kyv,Kxh,Kyh,Khu,Khv,Khh)

%%
%
% Version 2 of uvhAssemblyIntPointImplicitSUPG. It differs from the original in two respects. (1)
%
% In the momentum equations the lower ice surface b enters through the term
%
%      -ca g (rho h - rhow d) grad(b)
%
% where d is the draft evaluated at the integration points and grad(b) is calculated from the NODAL values of b, which in turn are
% functions of the nodal thickness (see Calc_bs_From_hBS):
%
%      b = GF B + (1-GF) (S - rho h/rhow),    GF=HeavisideApprox(kH,h-hf,Hh0)
%
% The original Jacobian differentiated with respect to h at the integration points, but kept grad(b) fixed. The missing term is
% non-zero only in elements that contain both grounded and floating nodes (in all-floating elements rho h - rhow d=0, and in
% all-grounded elements db/dh=0). Without it Kxh and Kyh are not the exact derivatives of the residual, and the Newton iteration
% converges only linearly once such elements matter.
%
% The nodal derivative db/dh is calculated here and handed on to uvhNodalLoopSSTREAM_v2, which adds the term to Kxh and Kyh.
% It is only needed for the Jacobian, and bpn is therefore empty if Ronly is true.
%
% The extra term is always included.
%
% (2) The derivative da/dh of the user-supplied mass balance (CtrlVar.MassBalanceGeometryFeedback=3) is used as a nodal quantity, see dadhint below.
% Previously it was interpolated to the integration points, which is only exact if da/dh is constant over an element.
%
%%

% Keep the names exactly as in call, apparently then MATLAB does perfect inlining with no loss in performance 

narginchk(58,58)   % (2 Nov 2026) +1 for kHint
nargoutchk(15,19)


if Ronly
    CtrlVar.EffectiveViscosity.CalculateDerivatives=false;
else
    CtrlVar.EffectiveViscosity.CalculateDerivatives=true;

end


theta=CtrlVar.theta;

% SUPG weight
% fun(Inod)
% tau=l/ (2 |v|)


if ~CtrlVar.IncludeMelangeModelPhysics
    uoint=[];
    voint=[];
    Coint=[];
    moint=[];
    uaint=[];
    vaint=[];
    Caint=[];
    maint=[];
end

fun=shape_fun(Iint,ndim,MUA.nod,MUA.points) ; % nod x 1   : [N1 ; N2 ; N3] values of form functions at integration points


% if isfield(MUA,'Deriv') && isfield(MUA,'DetJ') && ~isempty(MUA.Deriv) && ~isempty(MUA.DetJ)
Deriv=MUA.Deriv(:,:,:,Iint);
detJ=MUA.DetJ(:,Iint);
% else
% [Deriv,detJ]=derivVector(MUA.coordinates,MUA.connectivity,MUA.nip,Iint);
% end

%Deriv=MeshProp.Deriv{Iint} ; detJ=MeshProp.detJ{Iint};
% Deriv : MUA.Nele x dof x nod
%  detJ : MUA.Nele

% values at integration this point
% Hnod=Snod-Bnod;

hint=hnod*fun;
uint=unod*fun;
vint=vnod*fun;


if CtrlVar.IncludeMelangeModelPhysics

    uoint=uonod*fun;
    voint=vonod*fun;

    uaint=uanod*fun;
    vaint=vanod*fun;

end


% For higher-order elements, Cint can become negative even if Cnod is positive at all nodes.
% Cint=Cnod*fun;
% Cint(Cint<CtrlVar.Cmin)=CtrlVar.Cmin; % for higher order elements it is possible that Cint is less than any of the nodal values
Cint=SmoothFloor(Cnod*fun,CtrlVar.Cmin,CtrlVar.CminWidth);  % smooth clipping, implemented on 19 Sept 2026


mint=mnod*fun;

if ~isempty(qnod)
    qint=qnod*fun;
else
    qint=[];
end


if ~isempty(muknod)
    mukint=muknod*fun;
else
    mukint=[];
end

if ~isempty(V0nod)
    V0int=V0nod*fun;
else
    V0int=[];
end


if CtrlVar.IncludeMelangeModelPhysics
    Coint=Conod*fun;
    moint=monod*fun;

    Caint=Canod*fun;
    maint=manod*fun;
end

% For higher-order elements AGlen can become negative at integration points, even if AGlen is positive at all nodes.
AGlenint=SmoothFloor(AGlennod*fun,CtrlVar.AGlenmin,CtrlVar.AGlenminWidth); % new smooth clipping implemented on 19 Sept, 2026

nint=nnod*fun;



h0int=h0nod*fun;
u0int=u0nod*fun;
v0int=v0nod*fun;

as0int=as0nod*fun;
ab0int=ab0nod*fun;
as1int=as1nod*fun;
ab1int=ab1nod*fun;
a1int=as1int+ab1int;
a0int=as0int+ab0int;
% The user-supplied da/dh is NOT interpolated to the integration point. The mass balance at an integration point is interpolated from the nodal
% values, a_int=sum_k N_k a_k(h_k), so that d a_int / d h_j = N_j da_j/dh_j. The nodal derivatives (dadhnod) are therefore passed on to the nodal loop
% and multiplied there with the shape function of node j. Mass-balance terms that are functions of the integration-point thickness (penalty, level set
% and barrier terms) are added to dadhint below, because for those d a / d h_j = (da/dh)(h_int) N_j.
dadhint=zeros(MUA.Nele,1) ;




if CtrlVar.LevelSetMethod  &&  CtrlVar.LevelSetMethodAutomaticallyApplyMassBalanceFeedback

    % Here an implicit mass-balance forcing is added to cause the ice thickness downstream of the calving front to
    % approach the prescribed minimum ice thickness CtrlVar.LevelSetMinIceThickness.


    LM=LSFMasknod*fun;
    [abLSF,dadhLSF]=LevelSetMethodMassBalanceFeedback(CtrlVar,LM,hint) ;
    a1int=a1int+abLSF;
    dadhint=dadhint+dadhLSF ;

  %  UaPlots(CtrlVar,MUA,[],abLSF,GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="abLSF")  ; clim([-10 1]) ;  CM=cmocean('balanced',25,'pivot',0) ; colormap(CM);

else
    LM=0; % Level set mask for melt not applied
end


h1barr=0 ; h0barr=0; lambda_h=1;
hBC=[];



% Modification (8 Oct 2026): integration-point penalty not used if the nodal penalty is used (see uvhMatrixAssembly)
if isfield(CtrlVar,"ThicknessPenalty")  && CtrlVar.ThicknessPenalty && ~(isfield(CtrlVar,"ThicknessPenaltyNodal") && CtrlVar.ThicknessPenaltyNodal)

    %%  New simpler implementation of a thickness penalty term.
    % Similar to the implementation of the LevelSetMethodAutomaticallyApplyMassBalanceFeedback the idea here is to directly
    % modify the mass-balance, a, and the da/dh rather than adding in new separate terms to the mass balance equation
    %

    hBC=hBCsMasknod*fun; % hBC is zero where there are no thickness constraints applied
    [aPenalty1,daPenaltydh1]=ThicknessPenaltyMassBalanceFeedback(CtrlVar,hint) ;
    % Modification (8 Oct 2026): no penalty in elements containing an h-constrained node (fixed h BCs or
    % active-set nodes). Otherwise the penalty acts against the constraint and inflates the free neighbours.
    % The mask is element-wise (not a threshold on hBC) because for some integration rules the shape-function
    % values at integration points can be below any fixed threshold. It is constant within a Newton solve, so
    % residual and Jacobian remain consistent.
    PenaltyElementMask=~any(hBCsMasknod>0,2) ;
    aPenalty1=aPenalty1.*PenaltyElementMask ;
    daPenaltydh1=daPenaltydh1.*PenaltyElementMask ;
    a1int=a1int+aPenalty1;
    dadhint=dadhint+daPenaltydh1 ;

    if CtrlVar.InfoLevelThickMin >= 10
        UaPlots(CtrlVar,MUA,[],aPenalty1,GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="a1 penalty",logColorbar=true)
      
    end

    %%

end


if isfield(CtrlVar,"ThicknessBarrier")  &&  isfield(CtrlVar,"ThicknessBarrierMassBalanceFeedbackCoeffLog") && CtrlVar.ThicknessBarrier

    if isempty(hBC)
        hBC=hBCsMasknod*fun;  % about 1 if h BC applied
    end
    hBarrier=CtrlVar.ThickMin+eps(CtrlVar.ThickMin) ;  % Barrier is applied above this thickness. I need to make it a bit bigger because otherwise I'll run the risk of log(0)

    % Barrier is only applied where thickness is above the thickness barrier (hBarrier)
    % and where no thickness boundary conditions are applied (hBC \approx 0) and where the level-set mass-balance feedback is not
    % applied.
    % Modification (8 Oct 2026): element-level test for h-constrained nodes, as in the penalty branch,
    % instead of the threshold hBC < 0.1 (with the 6-point rule, shape-function values at integration points
    % can be as small as 0.0916, so the threshold misses some integration points in constrained elements).
    BarrierMask= hint > hBarrier & ~any(hBCsMasknod>0,2) & LM <0.1 ;
    p=CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffLog;


    if p < 0
        fprintf(" CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffLog must be positive. \n ")
        fprintf(" The sign of CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffLog is changed. \n ")
        p=-p;
    end

    aBarrier=zeros(MUA.Nele,1) ;
    daBarrierdh=zeros(MUA.Nele,1) ;
    aBarrier(BarrierMask)=-p*log(hint(BarrierMask)-hBarrier) ;
    daBarrierdh(BarrierMask)=-p./(hint(BarrierMask)-hBarrier);

    %any(isnan(aBarrier))

    a1int=a1int+aBarrier;
    dadhint=dadhint+daBarrierdh;
    % UaPlots(CtrlVar,MUA,[],aBarrier,GetRidOfValuesDownStreamOfCalvingFronts=false,FigureTitle="a barrier")

end



Bint=Bnod*fun;
Sint=Snod*fun;
rhoint=rhonod*fun;
Hint=Sint-Bint;

% The flotation thickness is evaluated at the integration point, from S, B and rho interpolated to the integration point.
% It is linear in S and B, but not in rho, so this is not the same as interpolating a nodal hf if rho varies horizontally.
% Routines that differentiate this model (dIdCq.m, FCC.m, FCuv.m, FBC.m, ...) must use the same convention.
hfint=rhow*Hint./rhoint;

% (2 Nov 2026) kH=1/l at this integration point (kHint, from IntegrationPointkH.m via uvhMatrixAssembly.m): the scalar 1/lmin, or one value
% per element from the nodal transition length F0.lGL (GroundingLineTransitionLength.m). The nodal mask used for the lower surface (GFn,
% deln below, consistent with Calc_bs_From_hBS) and the water-depth mask (Hposint) use the scalar 1/lmin.
kHe=kHint ;




% calculate He and DiracDelta from integration point values of thickness


Heint = 0.5+0.5*tanh(kHe.*(hint-hfint-CtrlVar.Hh0));   % HeavisideApprox, with kHe scalar or element-wise (1 Nov 2026); important to calculate Heint and deltaint in a consistent manner
HEint = 0.5+0.5*tanh(kHe.*(hfint-hint-CtrlVar.Hh0));

deltaint=0.5*kHe.*sech(kHe.*(hint-hfint-CtrlVar.Hh0)).^2;  % DiracDelta, i.e. deltaint must be the exact derivative of Heint
Deltaint=0.5*kHe.*sech(kHe.*(hfint-hint-CtrlVar.Hh0)).^2;  %  although delta is an even function...

Hposint = HeavisideApprox((1/CtrlVar.GroundingLineTransition.lmin),Hint,CtrlVar.Hh0).*Hint;

dint=HEint.*rhoint.*hint/rhow+Heint.*Hposint ;  % definition of d
Dddhint=HEint.*rhoint/rhow-Deltaint.*hint.*rhoint/rhow+deltaint.*Hposint; % derivative of dint with respect to hint




dhdx=zeros(MUA.Nele,1); dhdy=zeros(MUA.Nele,1);
%dHdx=zeros(MUA.Nele,1); dHdy=zeros(MUA.Nele,1);
dBdx=zeros(MUA.Nele,1); dBdy=zeros(MUA.Nele,1);
dh0dx=zeros(MUA.Nele,1); dh0dy=zeros(MUA.Nele,1);



exx0=zeros(MUA.Nele,1);
eyy0=zeros(MUA.Nele,1);

exx=zeros(MUA.Nele,1);
eyy=zeros(MUA.Nele,1);
exy=zeros(MUA.Nele,1);

dbdx=zeros(MUA.Nele,1); dbdy=zeros(MUA.Nele,1);
drhodx=zeros(MUA.Nele,1); drhody=zeros(MUA.Nele,1);


% derivatives at integration points

% Deriv1=squeeze(Deriv(:,1,:)) ; % turned out that if only one element is handed to a worker, this squeeze command gets rid of the
% first-dimension as well, causing errors further down.
% Deriv2=squeeze(Deriv(:,2,:)) ;

for Inod=1:MUA.nod

    dhdx=dhdx+Deriv(:,1,Inod).*hnod(:,Inod);
    dhdy=dhdy+Deriv(:,2,Inod).*hnod(:,Inod);

    %    dHdx=dHdx+Deriv(:,1,Inod).*Hnod(:,Inod);
    %    dHdy=dHdy+Deriv(:,2,Inod).*Hnod(:,Inod);

    dBdx=dBdx+Deriv(:,1,Inod).*Bnod(:,Inod);
    dBdy=dBdy+Deriv(:,2,Inod).*Bnod(:,Inod);

    dh0dx=dh0dx+Deriv(:,1,Inod).*h0nod(:,Inod);
    dh0dy=dh0dy+Deriv(:,2,Inod).*h0nod(:,Inod);

    exx0=exx0+Deriv(:,1,Inod).*u0nod(:,Inod);  % exx0
    eyy0=eyy0+Deriv(:,2,Inod).*v0nod(:,Inod);

    dbdx=dbdx+Deriv(:,1,Inod).*bnod(:,Inod);
    dbdy=dbdy+Deriv(:,2,Inod).*bnod(:,Inod);

    drhodx=drhodx+Deriv(:,1,Inod).*rhonod(:,Inod);
    drhody=drhody+Deriv(:,2,Inod).*rhonod(:,Inod);

    exx=exx+Deriv(:,1,Inod).*unod(:,Inod);
    eyy=eyy+Deriv(:,2,Inod).*vnod(:,Inod);
    exy=exy+0.5*(Deriv(:,1,Inod).*vnod(:,Inod) + Deriv(:,2,Inod).*unod(:,Inod));


end



[etaint,Eint]=EffectiveViscositySSTREAM(CtrlVar,AGlenint,nint,exx,eyy,exy);

%uoint=[];voint=[];Coint=[] ;moint=[] ;uaint=[] ;vaint=[] ;Caint=[]; maint=[];

[taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh] = ...
    BasalDrag(CtrlVar,2*double(~Ronly),Heint,deltaint,hint,Hint,rhoint,rhow,g,uint,vint,Cint,mint,qint,mukint,V0int,uoint,voint,Coint,moint,uaint,vaint,Caint,maint);   % (26 Oct 2026) derivatives with respect to u, v and h unless Ronly


if ~isfield(CtrlVar,"OnlyCalcBasalDragAndEffectiveViscosity")
    CtrlVar.OnlyCalcBasalDragAndEffectiveViscosity=false;
end

if CtrlVar.OnlyCalcBasalDragAndEffectiveViscosity

    Tx=NaN; Fx=NaN; Ty=NaN ; Fy=NaN ; Th=NaN ; Fh=NaN ; Kxu=NaN ; Kxv=NaN ; Kyu=NaN ; Kyv=NaN ; Kxh=NaN ; Kyh=NaN ; Khu=NaN ; Khv=NaN ; Khh = NaN ;
    return

end

% (7 Dec 2026) basal melt due to frictional heating, at the integration points, with its exact derivatives with respect to u, v and h
% (BasalFrictionalMeltRate.m, from the basal drag above). Melting reduces the mass balance: a = a_s + a_b - a_w. At the old time level
% a_w is calculated from F0 (velocities and thickness of the previous time step), without derivatives.
dadu1int=[] ;
dadv1int=[] ;
if isfield(CtrlVar,"BasalFrictionalMelt") && CtrlVar.BasalFrictionalMelt.isOn
    if Ronly
        aw1=BasalFrictionalMeltRate(CtrlVar,taux,tauy,[],[],[],[],[],[],uint,vint,rhoint) ;
    else
        [aw1,dawdu,dawdv,dawdh]=BasalFrictionalMeltRate(CtrlVar,taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh,uint,vint,rhoint) ;
        dadu1int=-dawdu ;
        dadv1int=-dawdv ;
        dadhint=dadhint-dawdh ;
    end
    a1int=a1int-aw1 ;
    Heint0=0.5+0.5*tanh(kHe.*(h0int-hfint-CtrlVar.Hh0)) ;
    deltaint0=0.5*kHe.*sech(kHe.*(h0int-hfint-CtrlVar.Hh0)).^2 ;
    [taux0,tauy0]=BasalDrag(CtrlVar,0,Heint0,deltaint0,h0int,Hint,rhoint,rhow,g,u0int,v0int,Cint,mint,qint,mukint,V0int,uoint,voint,Coint,moint,uaint,vaint,Caint,maint) ;
    aw0=BasalFrictionalMeltRate(CtrlVar,taux0,tauy0,[],[],[],[],[],[],u0int,v0int,rhoint) ;
    a0int=a0int-aw0 ;
end



%% u=1 ; dt =1 ; l=1 ; tau=1/(u/l+l/(u*dt^2))



l=sqrt(2*MUA.EleAreas);  % this I could take outside the int loop

speed0=sqrt(u0int.*u0int+v0int.*v0int+CtrlVar.SpeedZero^2);
% speed1=sqrt(uint.*uint+vint.*vint+CtrlVar.SpeedZero^2);

%
% The SUPG adds a term to the weighting function on the form
%
%  N -> N+ N'
%
%  where
%
%   N'=tau \bm{u} \cdot \grad N
%     = tau (u dNdx + v dNdy)
%
% where tau is a parameter having the dimension time. In a transient run a
% possible choice for tau is simply dt However we would like the additional SUPG
% term to go to zero as u->0 and as h->0, in fact we expect the `element Courant
% number' ECN defined as
%
%               ECN = dt |\bm{u}|/L,
%
% where u is some typical velocity and L a scale for element size to be of relevance.
%
%  Typical suggestions in the literature are on the form
%
%  N'= kappa (L/2) u/|u| dNdx
%
% for a 1D situation on a regular grid, with]%
%
% kappa=cosh(Pe) -1/Pe
%
% and Pe=U L / (2 k)  , where k is the diffusivity constant.
%
% Hughes et al suggest
%
%          tau= \frac{L}{2 |\bm{u}|}    (coth ( Pe) - 1/Pe )
%
% with Pe=|bm{u}| L / 2 k,  where k is the diffusion coefficient.
% It is unclear what the diffusion coefficient will be. In the hyperbolic
% limit of a k->0, kappa=cosh(Pe)-1/Pe -> 1 and the SUPG becomes
%
%  N'=   (L/2|u|)  \bm{u} \cdot \grad N
%
% This terms goes to zero with decreasing element size.
%
%
% Heuristic arguments
% suggest \alpha=ECN as this gives plausible limits, i.e. 1 for ECN->\infty and
% 0 for ECN-> 0.
%
%
% (L/speed)* coth( speed dt/L)  * (u dN/dx + v dN/dy)
% _
% Note: ((coth(x)-1/x)/x -> 1/3 for x ->0
%       ((coth(1/x)-x) x -> 1/3 for x -> infty
%       ((coth(x)-1/x)  -> 0 for x ->0
%       ((coth(x)-1/x)  -> 1 for x -> infty
%
% this term is zero for L->0, or speed->0, or dt-> 0
%
%       dN/dX for u-> infty ,  dt-> infty
%  1/3  dN/dX for L -> infty
%

% This is done within the integration-point loop.
tau=SUPGtau(CtrlVar,speed0,l,dt,CtrlVar.uvh.SUPG.tau,CtrlVar.uvh.SUPG.tauMultiplier) ;
tau0=CtrlVar.SUPG.beta0*tau;


detJw=detJ*MUA.weights(Iint);
nod=MUA.nod ;


%% nodal derivative of b with respect to h, needed for the exact Jacobian (see above)
bpn=[] ;
if ~Ronly

    hrn=hnod ;                                                      % nodal thickness as used in Calc_bs_From_hBS
    if CtrlVar.ResetThicknessToMinThickness ; hrn(hnod<CtrlVar.ThickMin)=CtrlVar.ThickMin ; end

    hfn=rhow*(Snod-Bnod)./rhonod ;
    GFn=HeavisideApprox((1/CtrlVar.GroundingLineTransition.lmin),hrn-hfn,CtrlVar.Hh0) ;
    deln=DiracDelta((1/CtrlVar.GroundingLineTransition.lmin),hrn-hfn,CtrlVar.Hh0) ;
    bfn=Snod-rhonod.*hrn/rhow ;

    bpn=deln.*(Bnod-bfn)-(1-GFn).*rhonod/rhow ;                     % db/dh, Nele x nod

    if CtrlVar.Enforce_bAboveB ; bpn(GFn.*Bnod+(1-GFn).*bfn<Bnod)=0 ; end              % b is set to B where b<B
    if CtrlVar.ResetThicknessToMinThickness ; bpn(hnod<CtrlVar.ThickMin)=0 ; end       % h is set to ThickMin where h<ThickMin

end

[Tx,Fx,Ty,Fy,Th,Fh,Kxu,Kxv,Kyu,Kyv,Kxh,Kyh,Khu,Khv,Khh]=...
    uvhNodalLoopSSTREAM_v2(detJw,nod,theta,tau0,Ronly,...
    CtrlVar,Tx,Fx,Ty,Fy,Th,Fh,Kxu,Kxv,Kyu,Kyv,Kxh,Kyh,Khu,Khv,Khh, ...
    Deriv,fun,...
    exx,eyy,exy,exx0,eyy0,...
    dhdx,dhdy,dh0dx,dh0dy,drhodx,drhody,dbdx,dbdy,dBdx,dBdy,Hposint,Dddhint,...
    ca,sa,g,dt,...
    etaint,Eint,...
    h0barr,h1barr,...
    taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh,...
    Heint,deltaint,rhoint,rhow,uint,vint,u0int,v0int,dint,...
    hint,h0int,a1int,a0int,dadhint,lambda_h,bpn,dadhnod,dadu1int,dadv1int) ;




end

