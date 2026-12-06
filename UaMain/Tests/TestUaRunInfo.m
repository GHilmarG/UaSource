classdef TestUaRunInfo < matlab.unittest.TestCase
    % (5 Dec 2026) Tests of the consistency of UaRunInfo, in particular of the arrays with one element per run step (Forward) or per
    % level-set solve (LevelSet), see UaRunInfo.StepArrayFields, ConsistentStepArrays and ExtendAllocations, and of UaRunInfo objects
    % loaded from older files (modifyIncomingSerializationContent):
    %
    %   - a new UaRunInfo: all step arrays exist, are column vectors of length 2 and NaN
    %   - ConsistentStepArrays: missing arrays created, rows made columns, common length, existing values kept, padding NaN
    %   - ExtendAllocations for different time-integration options: all step arrays extended together to the same length
    %   - a restart at a large run-step number with a new UaRunInfo (as when the restart file has none): NaN, no zeros
    %   - an "older" UaRunInfo (fields removed, arrays of different lengths, rows) saved and loaded again: missing fields added
    %     with their default values, step arrays consistent
    %   - UaRunInfo objects in existing restart files, if available on this machine
    %
    %   runtests("TestUaRunInfo")

    properties (TestParameter)
        Integration = struct("uvh","-uvh-","uv_h","-uv-h-","h","-h-","uv","-uv-")
    end

    methods (Test)

        function testFreshObject(testCase)
            R=UaRunInfo ;
            testCase.verifyStepArrays(R,2) ;
            [FwdFields,LSFields]=UaRunInfo.StepArrayFields() ;
            for f=FwdFields
                testCase.verifyTrue(all(isnan(R.Forward.(f))),"Forward."+f+" should be NaN")
            end
            for f=LSFields
                testCase.verifyTrue(all(isnan(R.LevelSet.(f))),"LevelSet."+f+" should be NaN")
            end
        end

        function testConsistentStepArrays(testCase)
            S=struct() ;
            S.time=(1:10)' ;
            S.dt=(1:5) ;               % row, shorter
            S.Other=7 ;                % not a step array, must be kept unchanged
            Fields=["time","dt","GLCourantMax"] ;
            S=UaRunInfo.ConsistentStepArrays(S,Fields,2) ;
            for f=Fields
                testCase.verifySize(S.(f),[10 1],f)
            end
            testCase.verifyEqual(S.time,(1:10)')
            testCase.verifyEqual(S.dt(1:5),(1:5)')
            testCase.verifyTrue(all(isnan(S.dt(6:10))))
            testCase.verifyTrue(all(isnan(S.GLCourantMax)))
            testCase.verifyEqual(S.Other,7)
            S=UaRunInfo.ConsistentStepArrays(S,Fields,20) ;   % extend
            testCase.verifySize(S.time,[20 1])
            testCase.verifyEqual(S.time(1:10),(1:10)')
            S2=UaRunInfo.ConsistentStepArrays(struct("Phase",["a";"b"]),strings(1,0),5,"Phase") ;
            testCase.verifyEqual(S2.Phase,["a";"b";"";"";""])
        end

        function testExtendAllocations(testCase,Integration)
            CtrlVar=Ua2D_DefaultParameters() ;
            CtrlVar.ForwardTimeIntegration=Integration ;
            CtrlVar.LevelSetMethod=true ;
            R=UaRunInfo ;
            for index=[1 2 3 5 9 17 40]
                R=R.ExtendAllocations(CtrlVar,index) ;
                n=numel(R.Forward.time) ;
                testCase.verifyGreaterThanOrEqual(n,index)
                testCase.verifyStepArrays(R,n) ;
            end
        end

        function testRestartAtLargeStepNumber(testCase)
            % as in GetInputsForForwardRestartRun.m with a new UaRunInfo (restart file without RunInfo), restart at step 466
            CtrlVar=Ua2D_DefaultParameters() ;
            CtrlVar.ForwardTimeIntegration="-uvh-" ;
            R=UaRunInfo ;
            Step=466 ;
            R=R.ExtendAllocations(CtrlVar,Step+1) ;
            k=Step+1 ;
            R=R.ExtendAllocations(CtrlVar,k) ;
            R.Forward.time(k)=1 ;
            R.Forward.GLCourantMax(k,1)=0.5 ;
            R.Forward.uvIterations(k)=3 ;
            R.Forward.ThicknessConstraintsMassAdded(k)=1 ;
            n=numel(R.Forward.time) ;
            testCase.verifyGreaterThanOrEqual(n,k)
            testCase.verifyStepArrays(R,n) ;
            [FwdFields]=UaRunInfo.StepArrayFields() ;
            for f=FwdFields
                testCase.verifyFalse(any(R.Forward.(f)(1:k-1)==0),"Forward."+f+": zeros before the restart step")
            end
        end

        function testLoadOlderObject(testCase)
            % an "older" UaRunInfo: fields missing, step arrays of different lengths and orientation
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            R=UaRunInfo ;
            R.Forward.time=(1:50)' ;
            R.Forward.dt=ones(1,30) ;                                   % row, shorter
            R.Forward=rmfield(R.Forward,["GLCourantMax","ThicknessConstraintsMassAdded","AdaptiveTimeSteppingTimeStepModifiedForOutputs","uvhExitNegativeThicknessInRescue"]) ;
            R.LevelSet=rmfield(R.LevelSet,"Phase") ;
            R.LevelSet.time=(1:7)' ;
            R.CPU=rmfield(R.CPU,"Assembly") ;
            R.MeshAdapt.Mesh=rmfield(R.MeshAdapt.Mesh,"time") ;
            RunInfo=R ;
            save("OldRunInfo.mat","RunInfo") ;
            S=load("OldRunInfo.mat","RunInfo") ;
            L=S.RunInfo ;
            testCase.verifyStepArrays(L,50) ;
            testCase.verifyEqual(L.Forward.time,(1:50)')
            testCase.verifyEqual(L.Forward.dt(1:30),ones(30,1))
            testCase.verifyTrue(all(isnan(L.Forward.dt(31:50))))
            testCase.verifyTrue(all(isnan(L.Forward.GLCourantMax)))
            testCase.verifyEqual(L.Forward.AdaptiveTimeSteppingTimeStepModifiedForOutputs,0)
            testCase.verifyEqual(L.Forward.uvhExitNegativeThicknessInRescue,false)
            testCase.verifyEqual(L.LevelSet.time(1:7),(1:7)')
            testCase.verifyEqual(L.CPU.Assembly.uv,0)
            testCase.verifyTrue(isfield(L.MeshAdapt.Mesh,"time"))
        end

        function testRestartFilesOnThisMachine(testCase)
            % UaRunInfo objects in existing restart files (only if available)
            Folders=["D:\Runs\Calving\PIG-TWG\RestartFiles","E:\GoogleDriveStreamingOfficeHP\My Drive\Runs\Calving\PIG-TWG\RestartFiles"] ;
            Files=strings(0,1) ;
            for d=Folders
                if isfolder(d)
                    X=dir(fullfile(d,"FR*.mat")) ;
                    [~,o]=sort([X.datenum]) ;
                    X=X(o) ;
                    if ~isempty(X)
                        Files=[Files ; string(fullfile(X(1).folder,X(1).name)) ; string(fullfile(X(end).folder,X(end).name))] ; %#ok<AGROW>
                    end
                end
            end
            testCase.assumeNotEmpty(Files,"no restart files on this machine")
            for f=Files'
                S=load(f,"RunInfo") ;
                if ~isfield(S,"RunInfo") || ~isa(S.RunInfo,"UaRunInfo")
                    continue
                end
                testCase.verifyStepArrays(S.RunInfo,numel(S.RunInfo.Forward.time),f) ;
                testCase.verifyTrue(isfield(S.RunInfo.Forward,"uvhExitNegativeThicknessInRescue"),f)
            end
        end

    end

    methods (Access=private)

        function verifyStepArrays(testCase,R,n,What)
            if nargin<4
                What="" ;
            end
            [FwdFields,LSFields,LSStringFields]=UaRunInfo.StepArrayFields() ;
            for f=FwdFields
                testCase.verifyTrue(isfield(R.Forward,f),What+" Forward."+f+" missing")
                if isfield(R.Forward,f)
                    testCase.verifySize(R.Forward.(f),[n 1],What+" Forward."+f)
                end
            end
            nLS=numel(R.LevelSet.time) ;
            for f=[LSFields LSStringFields]
                testCase.verifyTrue(isfield(R.LevelSet,f),What+" LevelSet."+f+" missing")
                if isfield(R.LevelSet,f)
                    testCase.verifySize(R.LevelSet.(f),[nLS 1],What+" LevelSet."+f)
                end
            end
        end

    end

end
