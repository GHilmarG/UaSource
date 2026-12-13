classdef TestAdaptiveTimeStepping < matlab.unittest.TestCase
    % (6 Dec 2026) Tests of the reduction of the time step after a uvh solve accepted after stagnating
    % (CtrlVar.ATSReduceTimeStepAfterAcceptedStagnation, CtrlVar.ATStimeStepFactorDownAfterAcceptedStagnation): SSTREAM_TransientImplicit.m
    % records the accepted rForce in RunInfo.Forward.uvhStagnatedAccepted(CurrentRunStepNumber), and the adaptive time stepping (both
    % methods) reduces the time step in the following step.
    %
    %   runtests("TestAdaptiveTimeStepping")

    properties (TestParameter)
        Method = {"iteration-based","error-estimate"}
    end

    methods (Test)

        function testNoStagnationNoChange(testCase,Method)
            [CtrlVar,RunInfo,F]=SetUp(Method) ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,F.dt,"without an accepted stagnation the time step should not change in this set-up")
        end

        function testAcceptedStagnationHalves(testCase,Method)
            [CtrlVar,RunInfo,F]=SetUp(Method) ;
            RunInfo.Forward.uvhStagnatedAccepted(CtrlVar.CurrentRunStepNumber-1)=2.5e-12 ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,F.dt/CtrlVar.ATStimeStepFactorDownAfterAcceptedStagnation,"RelTol",1e-12)
        end

        function testOptionOff(testCase,Method)
            [CtrlVar,RunInfo,F]=SetUp(Method) ;
            CtrlVar.ATSReduceTimeStepAfterAcceptedStagnation=false ;
            RunInfo.Forward.uvhStagnatedAccepted(CtrlVar.CurrentRunStepNumber-1)=2.5e-12 ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,F.dt)
        end

        function testZeroIsNotAcceptance(testCase,Method)
            % an element filled with 0 (eg by MATLAB extending a short array) must not be taken as an accepted stagnation
            [CtrlVar,RunInfo,F]=SetUp(Method) ;
            RunInfo.Forward.uvhStagnatedAccepted(CtrlVar.CurrentRunStepNumber-1)=0 ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,F.dt)
        end

        function testOnlyTheLastStepCounts(testCase,Method)
            [CtrlVar,RunInfo,F]=SetUp(Method) ;
            RunInfo.Forward.uvhStagnatedAccepted(CtrlVar.CurrentRunStepNumber-2)=2.5e-12 ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,F.dt)
        end

        function testOutputAlignmentDoesNotExceedFactorUp(testCase,Method)
            % (6 Dec 2026) with DefineOutputsDt=10, an increase from dt=5 by ATStimeStepFactorUp=1.5 (to 7.5) must not give dt=10
            [CtrlVar,RunInfo,F]=SetUpIncrease(Method,5) ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,5,"AbsTol",1e-10)
        end

        function testOutputAlignmentNextAllowedValue(testCase,Method)
            % (6 Dec 2026) from dt=2 the increase to 3 gives the next allowed value below it, 10/4=2.5 (previously 10/3=3.33)
            [CtrlVar,RunInfo,F]=SetUpIncrease(Method,2) ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,2.5,"AbsTol",1e-10)
        end

        function testOutputAlignmentKeepsRoundedDivisor(testCase,Method)
            % (6 Dec 2026) an aligned time step stored rounded to four significant digits (10/3 as 3.333) must stay 10/3, not drop to 2.5
            [CtrlVar,RunInfo,F]=SetUp(Method) ;
            CtrlVar.DefineOutputsDt=10 ;
            F.dt=round(10/3,4,"significant") ;
            dtOut=CallATS(CtrlVar,RunInfo,F) ;
            testCase.verifyEqual(dtOut,10/3,"RelTol",1e-3)
        end

    end
end

function [CtrlVar,RunInfo,F]=SetUp(Method)
% a run at step 10 with 7 non-linear iterations (the target) in each previous step, so that neither the increase nor the decrease rules apply
CtrlVar=Ua2D_DefaultParameters() ;
CtrlVar.AdaptiveTimeSteppingMethod=Method ;
CtrlVar.ForwardTimeIntegration="-uvh-" ;
CtrlVar.AdaptiveTimeStepping=1 ;
CtrlVar.ATSTargetIterations=7 ;
CtrlVar.ATSdtMax=100 ;
CtrlVar.ATSdtMin=1e-6 ;
CtrlVar.ATSEnforceCFL=false ;
CtrlVar.DefineOutputsDt=0 ;
CtrlVar.EndTime=1e6 ;
CtrlVar.time=100 ;
CtrlVar.dt=5 ;
CtrlVar.CurrentRunStepNumber=10 ;
CtrlVar.fidlog=1 ;
RunInfo=UaRunInfo ;
RunInfo=RunInfo.ExtendAllocations(CtrlVar,20) ;
RunInfo.Forward.uvhIterations(1:9)=7 ;
RunInfo.Forward.uvhConverged=1 ;
RunInfo.Forward.AdaptiveTimeSteppingResetCounter=1 ;
F=UaFields ;
F.dt=5 ;
end

function dtOut=CallATS(CtrlVar,RunInfo,F)
clear AdaptiveTimeSteppingIterationBased AdaptiveTimeSteppingWithErrorEstimate   % reset their persistent variables
[~,dtOut]=AdaptiveTimeStepping([],RunInfo,CtrlVar,[],F) ;
end


function [CtrlVar,RunInfo,F]=SetUpIncrease(Method,dt)
% (6 Dec 2026) as SetUp, but with output interval 10 and few iterations in the last steps, so that the time step is increased
[CtrlVar,RunInfo,F]=SetUp(Method) ;
CtrlVar.DefineOutputsDt=10 ;
CtrlVar.time=100 ;
CtrlVar.ATSintervalUp=5 ;
RunInfo.Forward.uvhIterations(1:9)=3 ;
RunInfo.Forward.AdaptiveTimeSteppingResetCounter=10 ;
F.dt=dt ;
end
