function [UserVar,RunInfo,R,K]=uvhAssembly(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1)
    
    narginchk(8,8)

    nargoutchk(3,4)
    tAssembly=tic;
    
    if CtrlVar.Parallel.uvhAssembly.spmd.isOn
        [UserVar,RunInfo,R,K]=uvhMatrixAssemblySSTREAM_SPMD(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1) ;
    else
        [UserVar,RunInfo,R,K]=uvhMatrixAssembly(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1) ;
    end

    % (11 Dec 2026) optional source term of the momentum equations (F1.uvSource, at the end of the time step, where the momentum
    % equations are imposed), added to the uv rows of the uvh system, see uvSourceForces.m
    bSource=uvSourceForces(MUA,F1) ;
    if ~isempty(bSource)
        R(1:2*MUA.Nnodes)=R(1:2*MUA.Nnodes)-bSource ;
    end

    tAssembly=toc(tAssembly);
    RunInfo.CPU.Assembly.uvh=RunInfo.CPU.Assembly.uvh+tAssembly;



 
end
