function F=CalcBasalFrictionalMelt(UserVar,CtrlVar,MUA,F)

%% Nodal values of the basal melt rate due to frictional heating, F.aw, for output
%
%   F=CalcBasalFrictionalMelt(UserVar,CtrlVar,MUA,F)
%
% (7 Dec 2026) If CtrlVar.BasalFrictionalMelt.isOn, F.aw is set to the basal melt rate due to frictional heating at the nodes (positive
% for melting, ice-equivalent thickness per time), from the nodal basal traction (CalcBasalTraction.m) and the nodal velocities, using
% the same formula as within the uvh assembly (BasalFrictionalMeltRate.m). Otherwise F.aw=[].
%
% Note: in the uvh solver, a_w is evaluated at the integration points (where the basal traction is calculated) and enters the mass
% balance there. F.aw is the corresponding nodal field, for plotting and diagnostics; it is not used by the solver. Called from Ua2D.m
% before the outputs are created (DefineOutputs.m), so that F.aw is available there and in the results files.
%
% See also: BasalFrictionalMeltRate.m, CalcBasalTraction.m, Ua2D_DefaultParameters.m (CtrlVar.BasalFrictionalMelt)
%%

if ~(isfield(CtrlVar,"BasalFrictionalMelt") && isfield(CtrlVar.BasalFrictionalMelt,"isOn") && CtrlVar.BasalFrictionalMelt.isOn) || isempty(F.ub)
    F.aw=[] ;
    return
end

[tbx,tby]=CalcBasalTraction(CtrlVar,UserVar,MUA,F,CalcNodalValues=true,CalcIntegrationPointValues=false) ;
F.aw=BasalFrictionalMeltRate(CtrlVar,tbx,tby,[],[],[],[],[],[],F.ub,F.vb,F.rho) ;

end
