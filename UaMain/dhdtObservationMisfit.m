function [J,dJdu,dJdv,dJdh,Mats,dJdC,dJdH]=dhdtObservationMisfit(CtrlVar,MUA,F,Meas,Request)

%%
%
%   [J,dJdu,dJdv,dJdh,Mats]=dhdtObservationMisfit(CtrlVar,MUA,F,Meas,Request)
%   [J,dJdu,dJdv,dJdh,Mats,dJdC,dJdH]=dhdtObservationMisfit(CtrlVar,MUA,F,Meas,Request)
%
% dh/dt misfit term for the "-points-" and "-blocks-" formulations (CtrlVar.Inverse.DataMisfit.dhdt.Method), in which the
% modelled dh/dt is brought to the data:
%
% $$ J = \frac{1}{2} \mathbf{r}^T \mathbf{W} \mathbf{r} , \qquad \mathbf{r} = \mathbf{A} \dot{\mathbf{h}} - \mathbf{d} , \qquad \mathbf{W}=\mathrm{diag}(1/\sigma_k^2) $$
%
% where hdot is the modelled dh/dt at a set of points (dhdtAtPoints.m), and
%
%   "-points-" : the points are the measurement locations, and A is the identity (no averaging)
%   "-blocks-" : the points are the integration points, and A (Meas.dhdtA) averages over the blocks (footprints) of the measurements
%
% Errors are treated as uncorrelated, and there is no normalisation with the area of the domain. With g = A' W r, the gradients are
%
%   dJ/du = Gu' g ,  dJ/dv = Gv' g ,  dJ/dh = Gh' g
%
% Request (optional) defines which matrices are returned in Mats:
%
%   ""           : none (default)
%   "Jacobians"  : Mats.AGu, Mats.AGv, Mats.AGh (=A*Gu etc), and Mats.w (=1./sigma.^2), for the Gauss-Newton Hessian terms
%                  (AG)' W (AG) in Jqq.m, JhdotBB.m and JhdotBq.m
%   "Second"     : as "Jacobians", and in addition the residual terms Mats.Rhu, Mats.Rhv (see dhdtAtPoints.m) for JhdotBq.m
%
% (15 Dec 2026) Basal melt due to frictional heating (CtrlVar.BasalFrictionalMelt.isOn), -blocks- formulation: the modelled dh/dt at the
% integration points is a - a_w - div(rho v h)/rho, with a_w and its derivatives at the integration points as in the uvh assembly and
% the -nodal-integral- formulation (BasalFrictionalMeltIntPoints.m). With Phi the shape functions at the integration points,
%
%   Gu -> Gu - diag(da_w/du) Phi ,  Gv -> Gv - diag(da_w/dv) Phi ,  Gh -> Gh - diag(da_w/dh) Phi ,
%   GC = - diag(da_w/dC) Phi  (explicit dependency on the nodal C) ,  GH = - diag(da_w/dH) Phi  (on the water depth H=S-B at fixed h) ,
%
% so that dJdC = GC' g and dJdH = GH' g (zero without the frictional melt), and Mats also contains AGC=A*GC and AGH=A*GH (empty
% without it), for the Gauss-Newton blocks in JhdotC.m, JhdotBB.m and JhdotBq.m. The second derivatives of a_w are not included in
% Rhu and Rhv (as in the -nodal-integral- formulation). Not implemented for -points- (a_w would be needed at the measurement
% locations rather than at the integration points).
%
% see also: dhdtAtPoints.m, EvaluateJhdotAndDerivatives.m, CreateDhdtPointMeasurements.m, CreateDhdtBlockMeasurements.m
%
%%

narginchk(4,5)

if nargin<5 || isempty(Request)
    Request="";
end

Method=dhdtMisfitMethod(CtrlVar);

switch Method
    case "-points-"
        P=Meas.dhdtP;
        A=[];
    case "-blocks-"
        P=ShapeFunctionsAtIntegrationPoints(CtrlVar,MUA);
        A=Meas.dhdtA;
    otherwise
        error('dhdtObservationMisfit:Method','This function is not used for CtrlVar.Inverse.DataMisfit.dhdt.Method=%s',Method)
end

d=Meas.dhdtData(:);
w=1./Meas.dhdtErr(:).^2;

[hdot,Gu,Gv,Gh]=dhdtAtPoints(MUA,F,P);

% (15 Dec 2026) basal melt due to frictional heating
UseAw=isfield(CtrlVar,"BasalFrictionalMelt") && CtrlVar.BasalFrictionalMelt.isOn ;
GC=[] ;
GH=[] ;
if UseAw
    if Method~="-blocks-"
        error('dhdtObservationMisfit:BasalFrictionalMelt','CtrlVar.BasalFrictionalMelt.isOn=true is implemented for the dh/dt misfit methods -nodal-integral- and -blocks-, not for %s.',Method)
    end
    AW=BasalFrictionalMeltIntPoints(CtrlVar,MUA,F) ;   % Nele x nip; the integration points of P are ordered as AW(:)
    np=numel(P.EleID) ;
    con=MUA.connectivity(P.EleID,:) ;
    iRow=repmat((1:np)',1,MUA.nod) ;
    Phi=sparse(iRow(:),con(:),P.fun(:),np,MUA.Nnodes) ;
    dawdC=AW.dawdC(:) ;
    dawdC(isnan(dawdC))=0 ;   % sliding laws that do not depend on C
    hdot=hdot-AW.aw(:) ;
    Gu=Gu-spdiags(AW.dawdu(:),0,np,np)*Phi ;
    Gv=Gv-spdiags(AW.dawdv(:),0,np,np)*Phi ;
    Gh=Gh-spdiags(AW.dawdh(:),0,np,np)*Phi ;
    GC=-spdiags(dawdC,0,np,np)*Phi ;
    GH=-spdiags(AW.dawdH(:),0,np,np)*Phi ;
end

if isempty(A)
    r=hdot-d;
    g=w.*r;
else
    r=A*hdot-d;
    g=A'*(w.*r);
end

J=full(r'*(w.*r))/2;

dJdu=full(Gu'*g);
dJdv=full(Gv'*g);
dJdh=full(Gh'*g);
if UseAw
    dJdC=full(GC'*g) ;
    dJdH=full(GH'*g) ;
else
    dJdC=zeros(MUA.Nnodes,1) ;
    dJdH=zeros(MUA.Nnodes,1) ;
end

Mats=[];

if Request=="Jacobians" || Request=="Second"
    if isempty(A)
        Mats.AGu=Gu ; Mats.AGv=Gv ; Mats.AGh=Gh ;
        Mats.AGC=GC ; Mats.AGH=GH ;
    else
        Mats.AGu=A*Gu ; Mats.AGv=A*Gv ; Mats.AGh=A*Gh ;
        Mats.AGC=[] ; Mats.AGH=[] ;
        if UseAw
            Mats.AGC=A*GC ; Mats.AGH=A*GH ;
        end
    end
    Mats.w=w;
end

if Request=="Second"
    [~,~,~,~,Mats.Rhu,Mats.Rhv]=dhdtAtPoints(MUA,F,P,g);
end

end
