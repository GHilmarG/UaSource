function [aw,dawdu,dawdv,dawdh]=BasalFrictionalMeltRate(CtrlVar,taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh,u,v,rho)

%% Basal melt rate due to frictional heating, and its derivatives with respect to u, v and h
%
%   aw=BasalFrictionalMeltRate(CtrlVar,taux,tauy,[],[],[],[],[],[],u,v,rho)
%   [aw,dawdu,dawdv,dawdh]=BasalFrictionalMeltRate(CtrlVar,taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh,u,v,rho)
%
% (7 Dec 2026)
%
%   aw = f c (tau_bx u + tau_by v)/(rho L)
%
% with f=CtrlVar.BasalFrictionalMelt.Fraction, c=CtrlVar.BasalFrictionalMelt.StressToPa, L=CtrlVar.BasalFrictionalMelt.LatentHeat, rho the
% ice density. aw is the ice-equivalent thickness melted per time, positive for melting (so that the mass balance is a = a_s+a_b-aw).
%
% The basal drag (taux, tauy) and its derivatives with respect to u, v and h are those of BasalDrag.m (at the integration points, for
% any sliding law), so that
%
%   d aw/du = f c (tau_bx + u d tau_bx/du + v d tau_by/du)/(rho L)
%   d aw/dv = f c (tau_by + u d tau_bx/dv + v d tau_by/dv)/(rho L)
%   d aw/dh = f c (u d tau_bx/dh + v d tau_by/dh)/(rho L)
%
% All inputs are arrays of the same size (eg Nele x 1 at one integration point), or scalars. Called from
% uvhAssemblyIntPointImplicitSUPG_v2.m if CtrlVar.BasalFrictionalMelt.isOn.
%
% See also: BasalDrag.m, Ua2D_DefaultParameters.m (CtrlVar.BasalFrictionalMelt)
%%

c=CtrlVar.BasalFrictionalMelt.Fraction*CtrlVar.BasalFrictionalMelt.StressToPa/CtrlVar.BasalFrictionalMelt.LatentHeat ;

aw=c*(taux.*u+tauy.*v)./rho ;

if nargout>1
    dawdu=c*(taux+u.*dtauxdu+v.*dtauydu)./rho ;
    dawdv=c*(tauy+u.*dtauxdv+v.*dtauydv)./rho ;
    dawdh=c*(u.*dtauxdh+v.*dtauydh)./rho ;
end

end
