function [aw,dawdu,dawdv,dawdh,dawdC,dawdH]=BasalFrictionalMeltIntPoint(CtrlVar,MUA,F,fun,kHint)

%% Basal melt rate due to frictional heating at one integration point, and its derivatives, from the fields in F
%
%   aw=BasalFrictionalMeltIntPoint(CtrlVar,MUA,F,fun,kHint)
%   [aw,dawdu,dawdv,dawdh,dawdC]=BasalFrictionalMeltIntPoint(CtrlVar,MUA,F,fun,kHint)
%
% (7 Dec 2026) For use outside the uvh assembly, in particular in the inverse problem (the dh/dt misfit and its derivatives: dhdtExplicit.m,
% EvaluateJhdotAndDerivatives.m, Jqq.m, JhdotC.m). Calculates the basal drag at the integration point with shape functions fun exactly as
% the uvh assembly does (uvhAssemblyIntPointImplicitSUPG_v2.m: SmoothFloor of C, the grounding-line Heaviside with kH=kHint, BasalDrag.m)
% and then a_w with BasalFrictionalMeltRate.m, so that the a_w of the inverse problem is that of the forward model.
%
% fun  : shape functions at the integration point (nod x 1)
% kHint: kH at this integration point, Nele x 1 or scalar (a column of IntegrationPointkH.m)
%
% All outputs are Nele x 1, derivatives with respect to the values at the integration point: d aw/d u_j = dawdu N_j for the nodal velocity
% u_j, and likewise for v and h, while dawdC is the derivative with respect to the integration-point value of the nodal C (before the smooth
% floor), ie d aw/d C_j = dawdC N_j for the nodal C_j:
%
%   d aw/d C = Fraction*StressToPa/(rho LatentHeat) * (d tau/d C) (u^2+v^2) ,   tau_b = tau (u,v) ,  d tau/d C from BasalDragdC.m
%
% dawdH (7 Dec 2026, for the inversion for B) is the derivative with respect to the water depth H=S-B at the integration point, at fixed
% h. For H>0 the basal drag depends on h and H only through h-hf, hf=rhow H/rho (in the grounding-line Heaviside and in the effective
% pressure, SlidingLawBeta.m), so that d/dH = -(rhow/rho) d/dh; for H<=0 the flotation thickness is zero and does not depend on H.
%
% See also: BasalFrictionalMeltRate.m, BasalDrag.m, BasalDragdC.m
%%

conn=MUA.connectivity ;
Nele=MUA.Nele ;
nod=MUA.nod ;
Int=@(f) reshape(f(conn,1),Nele,nod)*fun ;

hint=Int(F.h) ;
uint=Int(F.ub) ;
vint=Int(F.vb) ;
rhoint=Int(F.rho) ;
Hint=Int(F.S)-Int(F.B) ;
[Cint,dCeffdC]=SmoothFloor(Int(F.C),CtrlVar.Cmin,CtrlVar.CminWidth) ;
mint=Int(F.m) ;
qint=[] ;
if ~isempty(F.q)
    qint=Int(F.q) ;
end
mukint=[] ;
if ~isempty(F.muk)
    mukint=Int(F.muk) ;
end
V0int=[] ;
if ~isempty(F.V0)
    V0int=Int(F.V0) ;
end
uoint=[] ; voint=[] ; Coint=[] ; moint=[] ; uaint=[] ; vaint=[] ; Caint=[] ; maint=[] ;
if CtrlVar.IncludeMelangeModelPhysics
    uoint=Int(F.uo) ;
    voint=Int(F.vo) ;
    Coint=Int(F.Co) ;
    moint=Int(F.mo) ;
    uaint=Int(F.ua) ;
    vaint=Int(F.va) ;
    Caint=Int(F.Ca) ;
    maint=Int(F.ma) ;
end

% grounding-line Heaviside and its derivative, as in uvhAssemblyIntPointImplicitSUPG_v2.m
hfint=F.rhow*Hint./rhoint ;
Heint=0.5+0.5*tanh(kHint.*(hint-hfint-CtrlVar.Hh0)) ;
deltaint=0.5*kHint.*sech(kHint.*(hint-hfint-CtrlVar.Hh0)).^2 ;

if nargout==1
    [taux,tauy]=BasalDrag(CtrlVar,0,Heint,deltaint,hint,Hint,rhoint,F.rhow,F.g,uint,vint,Cint,mint,qint,mukint,V0int,uoint,voint,Coint,moint,uaint,vaint,Caint,maint) ;
    aw=BasalFrictionalMeltRate(CtrlVar,taux,tauy,[],[],[],[],[],[],uint,vint,rhoint) ;
    return
end

[taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh]=BasalDrag(CtrlVar,2,Heint,deltaint,hint,Hint,rhoint,F.rhow,F.g,uint,vint,Cint,mint,qint,mukint,V0int,uoint,voint,Coint,moint,uaint,vaint,Caint,maint) ;
[aw,dawdu,dawdv,dawdh]=BasalFrictionalMeltRate(CtrlVar,taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh,uint,vint,rhoint) ;

if nargout>4
    c=CtrlVar.BasalFrictionalMelt.Fraction*CtrlVar.BasalFrictionalMelt.StressToPa/CtrlVar.BasalFrictionalMelt.LatentHeat ;
    dtaudC=BasalDragdC(CtrlVar,Heint,hint,Hint,rhoint,F.rhow,F.g,uint,vint,Cint,mint,qint,mukint,V0int).*dCeffdC ;   % d tau_x/dC = dtaudC u, d tau_y/dC = dtaudC v
    dawdC=c*dtaudC.*(uint.^2+vint.^2)./rhoint ;
end
if nargout>5
    dawdH=-(F.rhow./rhoint).*dawdh.*(Hint>eps) ;
end

end
