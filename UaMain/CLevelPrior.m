



function [w,sigma]=CLevelPrior(CtrlVar,MUA)
% Weights and standard deviation of the optional prior on the area mean of log10(C)-log10(C_prior) (25 Nov 2026):
% w = area weights normalised to sum 1 (so that w'*dpC is the area mean), sigma = CtrlVar.Inverse.Prior.logC.LevelSigma.
% Returns empty w if the prior is not used. See Regularisation.m, AssembleHessianBlocks.m and HessianVectorProduct.m.
w=[];
sigma=[];
if isfield(CtrlVar.Inverse,"Prior") && isfield(CtrlVar.Inverse.Prior,"logC") && isfield(CtrlVar.Inverse.Prior.logC,"LevelSigma") ...
        && ~isempty(CtrlVar.Inverse.Prior.logC.LevelSigma) && CtrlVar.Inverse.Prior.logC.LevelSigma>0
    if isfield(MUA,"M") && ~isempty(MUA.M)
        w=full(sum(MUA.M,2));
    else
        w=full(sum(MassMatrix2D1dof(MUA),2));
    end
    w=w/sum(w);
    sigma=CtrlVar.Inverse.Prior.logC.LevelSigma;
end
end
