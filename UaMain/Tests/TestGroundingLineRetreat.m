classdef TestGroundingLineRetreat < matlab.unittest.TestCase
    % (7 Dec 2026) Convergence of the uvh solver with a retreating grounding line, for the sliding laws using the zeroth-order effective
    % pressure (Budd, Coulomb), after the effective pressure was made smooth at flotation (SlidingLawBeta.m, EffectivePressureN0).
    %
    % The synthetic state of TestUaCompiled (SyntheticUvhState.m) is first brought into a converged state (spin-up: 6 steps with dt=0.2
    % and 4 with dt=1, ocean surface unchanged), then the ocean surface is raised by 2 m in each of 20 steps with dt=1, so that the
    % grounding line retreats (about 40 nodes cross flotation). Required: every step converges, without rescue (no reduction of the time
    % step, no non-converged solve), with at most 15 Newton iterations per step.
    %
    % In this test (Dec 2026) the smooth effective pressure gave 97 instead of 111 Newton iterations over the 20 steps for the Budd law,
    % and the same number (170) for the Coulomb law; with the hard max there were no rescues either. This test is slow (about 2 minutes,
    % mostly the spin-up for the Coulomb law) and is therefore not part of TestUaCompiled.
    %
    %   runtests("TestGroundingLineRetreat")

    properties (TestParameter)
        SlidingLaw = {"Budd","Coulomb"}
    end

    methods (Test)

        function testRetreatConverges(testCase,SlidingLaw)
            [~,State]=RetreatSteps(SlidingLaw,6,0,0.2,[]) ;
            [~,State]=RetreatSteps(SlidingLaw,4,0,1,State) ;
            Out=RetreatSteps(SlidingLaw,20,2,1,State) ;
            fprintf("TestGroundingLineRetreat, %s: Newton iterations %i (at most %i per step), nodes crossing flotation %i\n",SlidingLaw,sum(Out.its),max(Out.its),sum(Out.nCross)) ;
            % sanity check: the counts below are taken from the printed Newton iterations; if nothing was printed, the checks would pass trivially
            testCase.assertTrue(all(Out.its>0),SlidingLaw+": no Newton iterations counted in some steps (are they printed? CtrlVar.InfoLevelNonLinIt)")
            testCase.verifyTrue(all(Out.conv),SlidingLaw+": not all steps converged")
            testCase.verifyEqual(sum(Out.resc),0,SlidingLaw+": rescue calls (uvh2NotConvergent)")
            testCase.verifyTrue(all(abs(Out.dt-1)<1e-9),SlidingLaw+": the time step was reduced")
            testCase.verifyLessThanOrEqual(max(Out.its),15,SlidingLaw+": more than 15 Newton iterations in a step")
            testCase.verifyGreaterThan(sum(Out.nCross),10,SlidingLaw+": the grounding line hardly moved, so the test is not meaningful")
        end

    end
end

function [Out,State]=RetreatSteps(SlidingLaw,nSteps,dS,dt,State)
% time steps with the uvh solver, the ocean surface raised by dS in each step
S=SyntheticUvhState(3,40,[]) ;
C=S.CtrlVar ;
C.SlidingLaw=SlidingLaw ;
C.MassBalanceGeometryFeedback=0 ;
C.uvhMatrixAssembly.CompiledKernel=false ;
C.InfoLevelNonLinIt=1 ;   % so that the Newton iterations and rescue calls are printed, and can be counted below
MUA=S.MUA ;
UserVar=S.UserVar ;
RunInfo=UaRunInfo ;
F1=S.F1 ;
l=S.l ;
BCs=S.BCs ;
if ~isempty(State)
    F1=State.F1 ;
    l=State.l ;
    BCs=State.BCs ;
end
Out.its=nan(nSteps,1) ;
Out.resc=nan(nSteps,1) ;
Out.dt=nan(nSteps,1) ;
Out.conv=false(nSteps,1) ;
Out.nCross=nan(nSteps,1) ;
for k=1:nSteps
    C.CurrentRunStepNumber=k ;
    C.time=(k-1)*dt ;
    C.dt=dt ;
    RunInfo=RunInfo.ExtendAllocations(C,k) ;
    F0=F1 ;
    F0.dt=dt ;
    F0.S=F0.S+dS ;
    [F0.b,F0.s,F0.h,F0.GF]=Calc_bs_From_hBS(C,MUA,F0.h,F0.S,F0.B,F0.rho,F0.rhow) ;
    GF0=F0.GF.node ;
    F1=F0 ;
    txt=evalc("[UserVar,RunInfo,F1,l,BCs,dtOut]=uvh(UserVar,RunInfo,C,MUA,F0,F1,l,l,BCs) ;") ;
    [F1.b,F1.s,F1.h,F1.GF]=Calc_bs_From_hBS(C,MUA,F1.h,F1.S,F1.B,F1.rho,F1.rhow) ;
    Out.its(k)=count(txt,"NR-SSTREAM(uvh):") ;
    Out.resc(k)=count(txt,"uvh2NotConvergent: uvh solve did not converge") ;
    Out.dt(k)=dtOut ;
    Out.conv(k)=RunInfo.Forward.uvhConverged ;
    Out.nCross(k)=nnz(xor(GF0>0.5,F1.GF.node>0.5)) ;
end
State.F1=F1 ;
State.l=l ;
State.BCs=BCs ;
end
