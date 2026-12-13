





function WriteAdjointRestartFile(UserVar,CtrlVar,MUA,BCs,F,GF,l,RunInfo,InvStartValues,Priors,Meas,BCsAdjoint,InvFinalValues)

% (12 Nov 2026) The wall-time and CPU totals saved in the restart file include the time up to now (this changes only the local copy
% of RunInfo; the caller adds the same interval to its own totals later). See UaRunInfo.m.
RunInfo=UpdateTotalTimes(RunInfo) ;


fprintf(CtrlVar.fidlog,'Saving inverse-run restart file: %s \n ',CtrlVar.Inverse.NameOfRestartOutputFile);

CtrlVarInRestartFile=CtrlVar;
UserVarInRestartFile=UserVar;
time=CtrlVar.time;
dt=CtrlVar.dt;

MUA.workers=[]; % saving composites is not supported, MATLAB 2024
MUA.workersKey=[]; % (12 Dec 2026) the key of the removed worker data
MUA.dM=[];      % (12 Dec 2026) saving a decomposition object is not supported (loading gives the warning MATLAB:decomposition:LoadNotSupported
                % and the decomposition of an empty matrix); UpdateMUA.m calculates it again on restart

try
    save(CtrlVar.Inverse.NameOfRestartOutputFile,...
        'CtrlVarInRestartFile','UserVarInRestartFile','MUA','BCs','F','GF','l','RunInfo',...
        'InvStartValues','Priors','Meas','BCsAdjoint','InvFinalValues','time','dt','-v7.3');
catch
    warning("WriteAdjointRestartFile:CouldNotWriteAdjointRestartFile","for some reason, saving an adjoint restart file throws an error.\n")
    fprintf("CtrlVar.Inverse.NameOfRestartOutputFile:%s",CtrlVar.Inverse.NameOfRestartOutputFile)
end


if CtrlVar.AGlenisElementBased
    xA=Nodes2EleMean(MUA.connectivity,MUA.coordinates(:,1));
    yA=Nodes2EleMean(MUA.connectivity,MUA.coordinates(:,2));
else
    xA=MUA.coordinates(:,1);
    yA=MUA.coordinates(:,2);
end

if CtrlVar.CisElementBased
    xC=Nodes2EleMean(MUA.connectivity,MUA.coordinates(:,1));
    yC=Nodes2EleMean(MUA.connectivity,MUA.coordinates(:,2));
else
    xC=MUA.coordinates(:,1);
    yC=MUA.coordinates(:,2);
end


if contains(CtrlVar.Inverse.InvertForField,"C")
    if CtrlVar.Inverse.SaveSlipperinessEstimateInSeperateFile
        fprintf(CtrlVar.fidlog,' saving retrieved sliding-law parameters and a scattered interpolant for C in file %s \n ',CtrlVar.NameOfFileForSavingSlipperinessEstimate) ;
        C=F.C;
        m=F.m;
        muk=F.muk ;
        q=F.q ;
        FCretrieved=scatteredInterpolant(F.x,F.y,F.C);
        save(CtrlVar.NameOfFileForSavingSlipperinessEstimate,"C","m","q","muk","xC","yC","MUA","CtrlVarInRestartFile","FCretrieved")
    end
end

if contains(CtrlVar.Inverse.InvertForField,"A")
    if CtrlVar.Inverse.SaveAGlenEstimateInSeperateFile
        fprintf(CtrlVar.fidlog,' saving retrieved AGlen and a scattered interpolant for AGlen in file %s \n ',CtrlVar.NameOfFileForSavingAGlenEstimate) ;
        AGlen=F.AGlen;
        n=F.n;
        FAretrieved=scatteredInterpolant(F.x,F.y,F.AGlen);
        save(CtrlVar.NameOfFileForSavingAGlenEstimate,"AGlen","n","xA","yA","MUA","CtrlVarInRestartFile","FAretrieved")
    end
end

if isfield(CtrlVar,"NameOfFileForSavingBedrockEstimate")

    if contains(CtrlVar.Inverse.InvertForField,"B")
        fprintf(CtrlVar.fidlog,' saving retrieved geometry and scattered interpolant for B in file %s \n ',CtrlVar.NameOfFileForSavingBedrockEstimate) ;
        B=F.B;
        b=F.b;
        s=F.s;
        xB=F.x;
        yB=F.y;
        rho=F.rho;
        rhow=F.rhow;
        FBretrieved=scatteredInterpolant(F.x,F.y,F.B);
        save(CtrlVar.NameOfFileForSavingBedrockEstimate,"s","b","B","xB","yB","rho","rhow","MUA","CtrlVarInRestartFile","FBretrieved")
    end
    
end


end