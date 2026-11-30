




function [eta,Info]=ElementErrorEstimator(CtrlVar,MUA,F,options)

%%
% Element-based a posteriori error estimates.
%
%   [eta,Info]=ElementErrorEstimator(CtrlVar,MUA,F)
%   [eta,Info]=ElementErrorEstimator(CtrlVar,MUA,F,Name=Value)
%
% (30 Nov 2026) Rewritten. The previous version (kept, commented out, at the end of this file) calculated |int_K (e*-e_h) dA|, ie the
% absolute value of the element integral of the signed difference between the recovered and the FE effective strain rates. This is
% not the recovery-based error estimate: the signed difference cancels within each element, and for linear elements, where e_h is
% constant over each element, only the offset between the two fields is seen, but not the variation of the recovered field across the
% element, which is the main part of the error. (By construction of the L2 projection, the integral of e*-e_h over the whole domain is
% zero.) Also, only the effective strain rate, and not the strain-rate components, was compared, and only the basal velocities were
% used.
%
%
% *Method="recovery"* (default): Recovery-based (Zienkiewicz-Zhu) error estimate, see
%
%   Zienkiewicz, O. C., & Zhu, J. Z. (1987). A simple error estimator and adaptive procedure for practical engineering analysis.
%   International Journal for Numerical Methods in Engineering, 24(2), 337-357.
%
%   Grätsch, T., & Bathe, K.-J. (2005). A posteriori error estimation techniques in practical finite element analysis. Computers &
%   Structures, 83(4-5), 235-265. https://doi.org/10.1016/j.compstruc.2004.08.011
%
% The horizontal strain-rate components (exx, eyy, exy) of the FE solution, e_h, are calculated at the integration points from the total
% horizontal velocities (ub+ud, vb+vd). A recovered (continuous) strain-rate field, e*, is obtained by L2 projection of each of the three
% components onto the nodes. The element error estimate is
%
%   eta_K = ( int_K w |e*-e_h|^2 dA )^(1/2)
%
% where, for d=e*-e_h,
%
%   |d|^2 = dxx^2 + dyy^2 + dxx dyy + dxy^2
%
% is the quadratic form used in the definition of the effective strain rate, and w is a weight:
%
%   Norm="L2"     : w=1. eta_K then has the units of strain rate times length.
%   Norm="energy" : w=4 eta h, with eta the effective viscosity of the FE solution (EffectiveViscositySSTREAM.m), ie the (secant)
%                   energy norm of the SSA: int 4 eta h |d|^2 dA is the SSA bilinear form N:d with N=2 eta h (2d+tr(d) I). The errors
%                   are then weighted by how much they contribute to the stress balance.
%
% For linear elements e_h is constant over each element, and |e*-e_h|^2 is a quadratic polynomial, which is integrated exactly by any
% quadrature rule with nip>=3.
%
% Recovery-based estimates are only asymptotically exact if the recovered field is superconvergent, which the L2 projection on
% unstructured meshes is in general not. eta_K is nevertheless a reliable indicator of where the errors are (effectivity of order one).
%
%
% *Outputs:*
%
%   eta  : element error estimates, eta_K (Nele x 1)
%
%   Info : structure with
%
%     Info.eta           : global error estimate, (sum eta_K^2)^(1/2)
%     Info.NormRecovered : norm of the recovered strain rates over the domain, ||e*||, in the same norm
%     Info.etaRel        : global relative error, Info.eta/Info.NormRecovered (dimensionless)
%     Info.ePerm         : permissible error per element, Tolerance*||e*||/sqrt(Nele), ie the error per element if the error at the
%                          given relative tolerance were equally distributed over all elements (Zienkiewicz & Zhu, 1987)
%     Info.xi            : eta_K/ePerm (dimensionless). xi>1: the element carries more than its share of the permissible error,
%                          and should be refined. xi well below 1: the element can be coarsened.
%     Info.hEle          : current element sizes, sqrt(element area) (as in the mesh adaptation)
%     Info.hNew          : suggested element sizes, hEle.*xi.^(-1/p), with p the polynomial order of the elements (Zienkiewicz & Zhu,
%                          1987). The exponent is -1/p, and not -1/(p+1), because ePerm itself decreases as the number of
%                          elements increases. Inf where xi=0.
%     Info.hNewNodes     : hNew averaged onto the nodes (EleSizeDesired is defined at the nodes)
%     Info.p, Info.Method, Info.Norm, Info.Recovery, Info.Tolerance
%
% The relative quantities (etaRel, xi, hNew) do not depend on units, mesh resolution or the problem, so the same Tolerance can be used
% across meshes and problems.
%
%
% *Options (name-value):*
%
%   Method    : "recovery" (default). Planned: "residual" (explicit residual-based), "dwr" (goal-oriented, dual weighted residual),
%               "hessian" (interpolation-error based)
%   Norm      : "L2" (default) or "energy"
%   Recovery  : "L2projection" (default). Planned: "SPR" (superconvergent patch recovery)
%   Tolerance : target relative error, used for ePerm, xi and hNew. Default 0.05.
%
%
% *Examples* (in DefineDesiredEleSize.m):
%
% Local mesh refinement:
%
%   [~,Info]=ElementErrorEstimator(CtrlVar,MUA,F,Tolerance=0.05);
%   ElementsToBeRefined=Info.xi>1 ;
%   ElementsToBeCoarsened=Info.xi<0.5 ;
%
% Setting the desired element sizes directly:
%
%   [~,Info]=ElementErrorEstimator(CtrlVar,MUA,F,Tolerance=0.05);
%   EleSizeDesired=min(EleSizeDesired,Info.hNewNodes) ;
%
%%

arguments
    CtrlVar struct
    MUA struct
    F
    options.Method (1,1) string = "recovery"
    options.Norm (1,1) string = "L2"
    options.Recovery (1,1) string = "L2projection"
    options.Tolerance (1,1) double {mustBePositive} = 0.05
end


switch lower(options.Method)

    case "recovery"

        [eta,Info]=RecoveryBasedErrorEstimate(CtrlVar,MUA,F,options);

    case {"residual","dwr","hessian"}

        error("ElementErrorEstimator:NotImplemented","Method=""%s"" is not yet implemented.",options.Method)

    otherwise

        error("ElementErrorEstimator:UnknownMethod","Unknown Method=""%s"".",options.Method)

end

Info=RelativeErrorMeasures(MUA,eta,Info,options);

end



function [eta,Info]=RecoveryBasedErrorEstimate(CtrlVar,MUA,F,options)

if ~isfield(MUA,"Deriv") || ~isfield(MUA,"DetJ") || isempty(MUA.Deriv) || isempty(MUA.DetJ)
    [MUA.Deriv,MUA.DetJ]=CalcMuaMeshDerivatives(CtrlVar,MUA);
end

% FE strain rates at the integration points
[u,v]=TotalHorizontalVelocities(MUA,F);
[exx,eyy,exy]=StrainRatesAtIntegrationPoints(MUA,u,v);


% weights of the norm at the integration points
switch lower(options.Norm)

    case "l2"

        w=ones(MUA.Nele,MUA.nip);

    case "energy"

        w=EnergyNormWeights(CtrlVar,MUA,F,exx,eyy,exy);

    otherwise

        error("ElementErrorEstimator:UnknownNorm","Unknown Norm=""%s"". Options are ""L2"" and ""energy"".",options.Norm)

end


% recovered strain rates at the nodes
switch lower(options.Recovery)

    case "l2projection"

        [exxNod,eyyNod,exyNod]=ProjectFintOntoNodes(CtrlVar,MUA,exx,eyy,exy);

    case "spr"

        error("ElementErrorEstimator:NotImplemented","Recovery=""SPR"" is not yet implemented.")

    otherwise

        error("ElementErrorEstimator:UnknownRecovery","Unknown Recovery=""%s"".",options.Recovery)

end

exxNod=reshape(exxNod(MUA.connectivity),MUA.Nele,MUA.nod);
eyyNod=reshape(eyyNod(MUA.connectivity),MUA.Nele,MUA.nod);
exyNod=reshape(exyNod(MUA.connectivity),MUA.Nele,MUA.nod);


% integrate w|e*-e_h|^2 and w|e*|^2 over each element
ndim=2;
eta2=zeros(MUA.Nele,1);
Norm2=zeros(MUA.Nele,1);

for Iint=1:MUA.nip

    fun=shape_fun(Iint,ndim,MUA.nod,MUA.points) ;
    detJw=MUA.DetJ(:,Iint)*MUA.weights(Iint);

    exxR=exxNod*fun;
    eyyR=eyyNod*fun;
    exyR=exyNod*fun;

    dxx=exxR-exx(:,Iint);
    dyy=eyyR-eyy(:,Iint);
    dxy=exyR-exy(:,Iint);

    eta2=eta2+w(:,Iint).*(dxx.^2+dyy.^2+dxx.*dyy+dxy.^2).*detJw;
    Norm2=Norm2+w(:,Iint).*(exxR.^2+eyyR.^2+exxR.*eyyR+exyR.^2).*detJw;

end

eta=sqrt(eta2);

Info.NormRecovered=sqrt(sum(Norm2));
Info.Method="recovery";
Info.Norm=options.Norm;
Info.Recovery=options.Recovery;

end



function Info=RelativeErrorMeasures(MUA,eta,Info,options)

% Relative (dimensionless) error measures, and suggested element sizes, following Zienkiewicz & Zhu (1987).

Nele=MUA.Nele;

switch MUA.nod
    case 3
        p=1;
    case 6
        p=2;
    case 10
        p=3;
    otherwise
        error("ElementErrorEstimator:nod","Element type with nod=%i not covered.",MUA.nod)
end

Info.Tolerance=options.Tolerance;
Info.p=p;
Info.eta=sqrt(sum(eta.^2));

if Info.NormRecovered>0
    Info.etaRel=Info.eta/Info.NormRecovered;
    Info.ePerm=options.Tolerance*Info.NormRecovered/sqrt(Nele);
    Info.xi=eta/Info.ePerm;
else
    % no deformation, eg all velocities zero
    Info.etaRel=NaN;
    Info.ePerm=NaN;
    Info.xi=zeros(Nele,1);
end

if isfield(MUA,"EleAreas") && numel(MUA.EleAreas)==Nele
    EleAreas=MUA.EleAreas;
else
    EleAreas=TriAreaFE(MUA.coordinates,MUA.connectivity);
end

Info.hEle=sqrt(EleAreas);
Info.hNew=Info.hEle.*Info.xi.^(-1/p);

c=MUA.connectivity(:);
Info.hNewNodes=accumarray(c,repmat(Info.hNew,MUA.nod,1),[MUA.Nnodes 1])./accumarray(c,1,[MUA.Nnodes 1]);

end



function [u,v]=TotalHorizontalVelocities(MUA,F)

u=F.ub;
v=F.vb;

if ~isempty(F.ud) && numel(F.ud)==MUA.Nnodes
    u=u+F.ud;
end

if ~isempty(F.vd) && numel(F.vd)==MUA.Nnodes
    v=v+F.vd;
end

end



function [exx,eyy,exy]=StrainRatesAtIntegrationPoints(MUA,u,v)

unod=reshape(u(MUA.connectivity,1),MUA.Nele,MUA.nod);
vnod=reshape(v(MUA.connectivity,1),MUA.Nele,MUA.nod);

exx=zeros(MUA.Nele,MUA.nip);
eyy=zeros(MUA.Nele,MUA.nip);
exy=zeros(MUA.Nele,MUA.nip);

for Iint=1:MUA.nip

    Deriv=MUA.Deriv(:,:,:,Iint);

    for I=1:MUA.nod
        exx(:,Iint)=exx(:,Iint)+Deriv(:,1,I).*unod(:,I);
        eyy(:,Iint)=eyy(:,Iint)+Deriv(:,2,I).*vnod(:,I);
        exy(:,Iint)=exy(:,Iint)+0.5*(Deriv(:,1,I).*vnod(:,I) + Deriv(:,2,I).*unod(:,I));
    end
end

end



function w=EnergyNormWeights(CtrlVar,MUA,F,exx,eyy,exy)

% w=4 eta h at the integration points, with eta the effective viscosity of the FE solution

ndim=2;
w=zeros(MUA.Nele,MUA.nip);

for Iint=1:MUA.nip

    fun=shape_fun(Iint,ndim,MUA.nod,MUA.points) ;

    hint=ValuesAtIntegrationPoint(MUA,F.h,fun);
    Aint=ValuesAtIntegrationPoint(MUA,F.AGlen,fun);
    nint=ValuesAtIntegrationPoint(MUA,F.n,fun);

    etaInt=EffectiveViscositySSTREAM(CtrlVar,Aint,nint,exx(:,Iint),eyy(:,Iint),exy(:,Iint));

    w(:,Iint)=4*etaInt.*hint;

end

end



function fint=ValuesAtIntegrationPoint(MUA,f,fun)

% f can be a scalar, an element-based or a nodal variable

if isscalar(f)
    fint=f+zeros(MUA.Nele,1);
elseif numel(f)==MUA.Nele && numel(f)~=MUA.Nnodes
    fint=f(:);
elseif numel(f)==MUA.Nnodes
    fint=reshape(f(MUA.connectivity),MUA.Nele,MUA.nod)*fun;
else
    error("ElementErrorEstimator:Dimensions","Variable must be a scalar, element-based or nodal.")
end

end



%% Previous version (until 30 Nov 2026), flawed, see above. Kept for the time being, to be deleted.
%
% function R=ElementErrorEstimator(CtrlVar,MUA,F)
%
% %%
% %
% % The error estimator is what:
% %
% %   Grätsch, T., & Bathe, K.-J. (2005). A posteriori error estimation techniques in practical finite element analysis.
% %   Computers & Structures, 83(4–5), 235–265. https://doi.org/10.1016/j.compstruc.2004.08.011
% %
% % refers to as "Recovery-based error estimator"
% %
% %
% % The idea is that difference in integrated effective strains rates over each element when using:
% %
% % # integration-point values, and
% % # nodal values,
% %
% % is a reasonable measure of relative discretization errors.
% %
% % Calculate field gradients at integration points (IP), and integrate over elements.
% %
% % Then L2 project the IP gradients onto nodal points (NP), and the integrate those over elements.
% %
% %%
%
% eInt=StrainRatesInt(CtrlVar,MUA,F);               % Calculate effective strain rates at integration points
% eNode=ProjectFintOntoNodes(CtrlVar,MUA,eInt);     % Project onto nodes
%
% eIntEle=FEintegrate2D(CtrlVar,MUA,eInt);          % integrate effective strain rates using both integration and nodal values
% eNodeEle=FEintegrate2D(CtrlVar,MUA,eNode);
%
%
% R=abs(eIntEle-eNodeEle);                          % Element-based error estimator
%
% end
%
%
% function [e,exx,eyy,exy]=StrainRatesInt(CtrlVar,MUA,F)
%
% ubnod=reshape(F.ub(MUA.connectivity,1),MUA.Nele,MUA.nod);
% vbnod=reshape(F.vb(MUA.connectivity,1),MUA.Nele,MUA.nod);
% coox=reshape(MUA.coordinates(MUA.connectivity,1),MUA.Nele,MUA.nod);
% cooy=reshape(MUA.coordinates(MUA.connectivity,2),MUA.Nele,MUA.nod);
%
% exx=zeros(MUA.Nele,MUA.nip); eyy=zeros(MUA.Nele,MUA.nip); exy=zeros(MUA.Nele,MUA.nip);
% xint=zeros(MUA.Nele,MUA.nip) ; yint=zeros(MUA.Nele,MUA.nip);
%
% ndim=2;
% for Iint=1:MUA.nip
%
%     fun=shape_fun(Iint,ndim,MUA.nod,MUA.points) ;
%
%     xint(:,Iint)=coox*fun;
%     yint(:,Iint)=cooy*fun;
%
%     Deriv=MUA.Deriv(:,:,:,Iint);
%
%     for I=1:MUA.nod
%         exx(:,Iint)=exx(:,Iint)+Deriv(:,1,I).*ubnod(:,I);
%         eyy(:,Iint)=eyy(:,Iint)+Deriv(:,2,I).*vbnod(:,I);
%         exy(:,Iint)=exy(:,Iint)+0.5*(Deriv(:,1,I).*vbnod(:,I) + Deriv(:,2,I).*ubnod(:,I));
%     end
% end
%
% e=real(sqrt(CtrlVar.EpsZero^2+exx.^2+eyy.^2+exx.*eyy+exy.^2));
%
% end
