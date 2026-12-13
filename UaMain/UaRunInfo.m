

classdef (ConstructOnLoad) UaRunInfo < matlab.mixin.CustomElementSerialization 

    properties

        Inverse
        Forward
        BackTrack
        CPU
        WallTime
        Message
        MeshAdapt
        File
        Mapping
        LevelSet
    end


    methods

        % Constructor
        function obj = UaRunInfo()

            obj.File.fid = NaN ;
            obj.File.Name = NaN ;

            obj.Inverse.Iterations = 0;
            obj.Inverse.J = NaN ;
            obj.Inverse.I = NaN ;
            obj.Inverse.R = NaN ;
            obj.Inverse.StepSize = NaN ;
            obj.Inverse.GradNorm = NaN ;
            obj.Inverse.Decrement = NaN ;
            obj.Inverse.nFuncEval = 0 ;
            obj.Inverse.ConjGradUpdate = 0 ;
            obj.Inverse.Juv = NaN ;     % velocity misfit term (15 November 2026)
            obj.Inverse.Jhdot = NaN ;   % dh/dt misfit term
            obj.Inverse.JBobs = NaN ;   % misfit with respect to direct measurements of B (included in R)
            obj.Inverse.InnerIterations = NaN ;   % number of CG iterations for each Newton step (UaOptimisationHessianVectorBased.m)
            obj.Inverse.TrustRegionRadius = NaN ; % trust-region radius after each Newton step (UaOptimisationHessianVectorBased.m)
            obj.Inverse.WeightedVariables = NaN ; % number of variables with nodal trust-region weights (UaOptimisationHessianVectorBased.m)
            obj.Inverse.ElapsedTime = NaN ;       % wall-clock time at the end of each inverse iteration, from the start of the run's iterations
            obj.Inverse.fmincon=struct;
            obj.Inverse.fminunc=struct;

            obj.Forward.uvConverged=false;

            obj.Forward.dtRestart=NaN;

            obj.Forward.uvhConverged=false;
            obj.Forward.uvhExitNegativeThickness=false;           % (5 Dec 2026) uvh solve ended early because free nodes have non-positive thickness
            obj.Forward.uvhExitNegativeThicknessInRescue=false;   % (5 Dec 2026) the same, within the time-step reduction of uvh2NotConvergent.m

            obj.Forward.hConverged=0;
            obj.Forward.hiCount=0;

            obj.Forward.ubvbRecalculatedOnNewMesh=false;

            obj.Forward.ActiveSetConverged=NaN;

            obj.Forward.AdaptiveTimeSteppingResetCounter=0;
            obj.Forward.AdaptiveTimeSteppingTimeStepModifiedForOutputs=0;

            obj.BackTrack.Converged=NaN;
            obj.BackTrack.iarm=0;
            obj.BackTrack.Infovector=NaN;
            obj.BackTrack.nFuncEval=NaN;
            obj.BackTrack.nExtrapolationSteps=NaN;

            obj.LevelSet.iCount=0;

            % (12 Nov 2026) Wall-clock and CPU times. WallTime.Total and CPU.Total are the times used by Ua, accumulated over a chain of
            % restart runs (excluding the time spent in DefineOutputs). They are updated by UpdateTotalTimes, which adds the time since the
            % last tic (a datetime for the wall time, the cputime of the MATLAB process as a duration for the CPU time) and resets the tic.
            % The tic values are only meaningful within one MATLAB session; in a restart run they are reset at the start of the run
            % (Ua2D.m), so that the time between runs is not counted.
            obj.CPU.tic=duration(0,0,0,Format="dd:hh:mm:ss.SSS");
            obj.CPU.toc=duration(0,0,0,Format="dd:hh:mm:ss.SSS");
            obj.CPU.Total=duration(0,0,0,Format="dd:hh:mm:ss.SSS");

            % Cumulative wall-clock times (s, from tic/toc) of the uv and uvh matrix assemblies and of the solutions of the linear systems
            % of the uv and uvh Newton iterations. (12 Nov 2026) Previously initialised as [], so that they were never accumulated.
            obj.CPU.Assembly.uv=0;
            obj.CPU.Solution.uv=0;
            obj.CPU.Assembly.uvh=0;
            obj.CPU.Solution.uvh=0;

            obj.CPU.Inversion=[];

            obj.WallTime.Total=duration(0,0,0,Format="dd:hh:mm:ss.SSS");
            obj.WallTime.tic=NaT(Format="yyyy-MM-dd HH:mm:ss.SSS");
            obj.WallTime.toc=NaT(Format="yyyy-MM-dd HH:mm:ss.SSS");

            obj.Message="" ;

            obj.MeshAdapt.Method="";
            obj.MeshAdapt.isChanged=false;
            obj.MeshAdapt.Mesh.Nele=NaN;
            obj.MeshAdapt.Mesh.Nnodes=NaN;
            obj.MeshAdapt.Mesh.RunStepNumber=NaN;
            obj.MeshAdapt.Mesh.time=NaN;

            obj.Mapping.nNewNodes=NaN;
            obj.Mapping.nOldNodes=NaN;
            obj.Mapping.nIdenticalNodes=NaN;
            obj.Mapping.nNotIdenticalNodes=NaN;
            obj.Mapping.nNotIdenticalNodesOutside=NaN;
            obj.Mapping.nNotIdenticalNodesInside=NaN;

            % (5 Dec 2026) Arrays with one element per run step (Forward) or per level-set solve (LevelSet). They are all listed in
            % UaRunInfo.StepArrayFields, and are kept at a common length (with NaN, or "" for LevelSet.Phase, where no value has been
            % stored yet) by UaRunInfo.ConsistentStepArrays: here, in ExtendAllocations, and when a UaRunInfo is loaded
            % (modifyIncomingSerializationContent), eg from an older restart file.
            N=2 ;   % initial memory allocation
            [FwdFields,LSFields,LSStringFields]=UaRunInfo.StepArrayFields() ;
            obj.Forward=UaRunInfo.ConsistentStepArrays(obj.Forward,FwdFields,N) ;
            obj.LevelSet=UaRunInfo.ConsistentStepArrays(obj.LevelSet,LSFields,N,LSStringFields) ;

        end
        % 
        % function  obj=set.Forward(obj,val)
        % 
        %     obj.Forward=val ;
        % 
        % 
        % end
        % 
        % function  a=get.Forward(obj)
        % 
        %     fprintf("here\n")
        %     a=obj.Forward;
        % 
        % 
        % end

        function obj=RestartTimers(obj)
            % (12 Nov 2026) Sets the wall-time and CPU tic values to the current time, without adding anything to the totals. Used at the
            % start of a run, and to exclude time (eg spent in DefineOutputs) from the totals.
            obj.WallTime.tic=datetime("now",Format="yyyy-MM-dd HH:mm:ss.SSS");
            obj.WallTime.toc=obj.WallTime.tic;
            obj.CPU.tic=duration(0,0,cputime,Format="dd:hh:mm:ss.SSS");
            obj.CPU.toc=obj.CPU.tic;
        end

        function obj=UpdateTotalTimes(obj)
            % (12 Nov 2026) Adds the wall-clock and CPU time since the last tic to WallTime.Total and CPU.Total, and resets the tic values.
            % A tic value that is missing or of the wrong type (eg from an old restart file) gives a zero increment.
            Now=datetime("now",Format="yyyy-MM-dd HH:mm:ss.SSS");
            CPUNow=duration(0,0,cputime,Format="dd:hh:mm:ss.SSS");
            if ~isa(obj.WallTime.tic,"datetime") || isnat(obj.WallTime.tic) ; obj.WallTime.tic=Now ; end
            if ~isa(obj.WallTime.Total,"duration") ; obj.WallTime.Total=duration(0,0,0) ; end
            if ~isa(obj.CPU.tic,"duration") ; obj.CPU.tic=CPUNow ; end
            if ~isa(obj.CPU.Total,"duration") ; obj.CPU.Total=duration(0,0,0) ; end
            obj.WallTime.toc=Now;
            obj.WallTime.Total=obj.WallTime.Total+(obj.WallTime.toc-obj.WallTime.tic);
            obj.WallTime.tic=Now;
            obj.CPU.toc=CPUNow;
            obj.CPU.Total=obj.CPU.Total+(obj.CPU.toc-obj.CPU.tic);
            obj.CPU.tic=CPUNow;
            obj.WallTime.Total.Format="dd:hh:mm:ss.SSS";
            obj.CPU.Total.Format="dd:hh:mm:ss.SSS";
        end

        function obj=ExtendAllocations(obj,~,index)
            % Makes sure that the arrays with one element per run step (Forward) can hold at least index elements, and that they all
            % have the same length. (5 Dec 2026) All arrays listed in UaRunInfo.StepArrayFields are extended together, independently
            % of CtrlVar.ForwardTimeIntegration, always to a total length of max(2*n,index), where n is the current length. Missing
            % arrays are created, and the extension is filled with NaN. Previously only the arrays on hand-written lists for some
            % time-integration options were extended, and the -h- and level-set arrays were extended by appending (so that their
            % lengths differed from that of Forward.time), and arrays not extended were later extended by MATLAB with zeros.
            % The second input (CtrlVar) is no longer used, and is kept for compatibility.

            [FwdFields,LSFields,LSStringFields]=UaRunInfo.StepArrayFields() ;
            n=numel(obj.Forward.time) ;
            nNew=n ;
            if index>n
                nNew=max(2*n,index) ;
            end

            % quick return if nothing needs to be done
            if nNew==n && UaRunInfo.HaveCommonLength(obj.Forward,FwdFields,n)
                return
            end

            obj.Forward=UaRunInfo.ConsistentStepArrays(obj.Forward,FwdFields,nNew) ;

            % The level-set arrays are indexed by LevelSet.iCount (one element per level-set solve), and have a common length of
            % their own. They are extended whenever the Forward arrays are.
            nLS=numel(obj.LevelSet.time) ;
            obj.LevelSet=UaRunInfo.ConsistentStepArrays(obj.LevelSet,LSFields,max(nLS,nNew),LSStringFields) ;

        end
    end

    methods (Static)
        function [FwdFields,LSFields,LSStringFields]=StepArrayFields()
            % (5 Dec 2026) The arrays of UaRunInfo that have one element per run step (FwdFields, in RunInfo.Forward) or one element
            % per level-set solve (LSFields and LSStringFields, in RunInfo.LevelSet). All arrays of a group have the same length.
            % When adding a new array that is indexed by the run-step number (CtrlVar.CurrentRunStepNumber), add it here: it is then
            % created, extended and made consistent in older UaRunInfo objects automatically.
            % (6 Dec 2026) uvhStagnatedAccepted: rForce of a uvh solve accepted after stagnating (SSTREAM_TransientImplicit.m), NaN otherwise;
            % read by the adaptive time stepping, which then reduces the time step.
            FwdFields=["time","dt","uvIterations","uvResidual","uvBackTrackSteps","uv2hIterations","uvhIterations","uvhResidual","uvhBackTrackSteps","GLCourantMedian","GLCourantP90","GLCourantMax","uvhActiveSetIterations","uvhActiveSetCyclical","uvhActiveSetConstraints","hActiveSetIterations","hActiveSetCyclical","hActiveSetConstraints","hIterations","hResidual","hBackTrackSteps","ThicknessConstraintsMassAdded","ThicknessConstraintsMassRemoved","uvhStagnatedAccepted"] ;
            LSFields=["time","Iterations","Residual","BackTrackSteps"] ;
            LSStringFields="Phase" ;
        end

        function S=ConsistentStepArrays(S,Fields,n,StringFields)
            % (5 Dec 2026) Makes the arrays S.(Fields) and S.(StringFields) consistent: missing arrays are created, all are made
            % column vectors, and all are brought to the common length max(n, length of the longest of them), the added elements
            % being NaN (or "" for the string arrays). Existing values are kept, nothing is shortened. S is a structure, eg
            % RunInfo.Forward or RunInfo.LevelSet. Used in the constructor, in ExtendAllocations, and when loading older UaRunInfo
            % objects (modifyIncomingSerializationContent).
            if nargin<4
                StringFields=strings(1,0) ;
            end
            if ~isstruct(S)
                S=struct() ;
            end
            nMax=n ;
            for f=[Fields StringFields]
                if isfield(S,f)
                    nMax=max(nMax,numel(S.(f))) ;
                end
            end
            for f=Fields
                if ~isfield(S,f) || ~isnumeric(S.(f))
                    v=NaN(nMax,1) ;
                else
                    v=double(S.(f)(:)) ;
                    v(end+1:nMax,1)=NaN ;
                end
                S.(f)=v ;
            end
            for f=StringFields
                if ~isfield(S,f)
                    v=strings(nMax,1) ;
                else
                    v=string(S.(f)(:)) ;
                    v(end+1:nMax,1)="" ;
                end
                S.(f)=v ;
            end
        end

        function tf=HaveCommonLength(S,Fields,n)
            % (5 Dec 2026) true if all arrays S.(Fields) exist and have n elements
            tf=true ;
            for f=Fields
                if ~isfield(S,f) || numel(S.(f))~=n
                    tf=false ;
                    return
                end
            end
        end

        function S=AddMissingFields(S,Default)
            % (5 Dec 2026) Adds to the structure S every field of the structure Default that S lacks (with its value in Default),
            % recursively for fields that are structures in both. Existing fields of S are not changed.
            for f=string(fieldnames(Default))'
                if ~isfield(S,f)
                    S.(f)=Default.(f) ;
                elseif isstruct(S.(f)) && isstruct(Default.(f)) && isscalar(S.(f)) && isscalar(Default.(f))
                    S.(f)=UaRunInfo.AddMissingFields(S.(f),Default.(f)) ;
                end
            end
        end

        % function obj = loadobj(s)
        % 
        %     obj=s;
        % 
        %     % Make sure the loaded UaRunInfo is up-to date
        %     % add in here any new modifications
        %     if ~isfield(s.Forward,'AdaptiveTimeSteppingResetCounter')
        %         obj.Forward.AdaptiveTimeSteppingResetCounter=0;
        %     end
        % 
        %     if ~isfield(s.Forward,'uvhIterations')
        % 
        %         N=2; % initial memory allocation
        %         obj.Forward.time=NaN(N,1);
        %         obj.Forward.dt=NaN(N,1);
        %         obj.Forward.uvhIterations=NaN(N,1);
        %         obj.Forward.uvhResidual=NaN(N,1);
        %         obj.Forward.uvhBackTrackSteps=NaN(N,1);
        % 
        %         obj.Forward.uvhActiveSetIterations=NaN(N,1);
        %         obj.Forward.uvhActiveSetCyclical=NaN(N,1);
        %         obj.Forward.uvhActiveSetConstraints=NaN(N,1);
        % 
        %     end
        % 
        %     if ~isfield(s.Forward,'hActiveSetIterations')
        %         N=2; 
        %         obj.Forward.hActiveSetIterations=NaN(N,1);
        %         obj.Forward.hActiveSetCyclical=NaN(N,1);
        %         obj.Forward.hActiveSetConstraints=NaN(N,1);
        % 
        %     end
        % 
        %     if ~isfield(s.BackTrack,'iarm')
        % 
        %         obj.BackTrack.Converged=NaN;
        %         obj.BackTrack.iarm=NaN;
        %         obj.BackTrack.Infovector=NaN;
        %         obj.BackTrack.nFuncEval=NaN;
        %         obj.BackTrack.nExtrapolationSteps=NaN;
        % 
        % 
        %     end
        % 
        %     if ~isfield(s.Forward,'hiCount')
        %         obj.Forward.hiCount=0;
        %     end
        % 
        % 
        %     if ~isfield(s.Forward,'ubvbRecalculatedOnNewMesh')
        %         obj.Forward.ubvbRecalculatedOnNewMesh=false;
        %     end
        % 
        %     if ~isfield(s.LevelSet,'SolverConverged')
        %         obj.LevelSet.SolverConverged=0;
        %         obj.LevelSet.Iterations=NaN;
        %         obj.LevelSet.rForce=NaN;
        %         obj.LevelSet.rWork=NaN;
        %     end
        % 
        %     if ~isfield(s.Inverse,'nFuncEval')
        %         obj.Inverse.nFuncEval = 0 ;
        %     end
        %
        %
        %     if ~isfield(s.CPU,'tic')
        %         s.CPU.tic=0;
        %     end
        % end


        function modifyIncomingSerializationContent(sObj)


            % Make sure the loaded UaRunInfo is up-to date
            % add in here any new modifications

          


            if ~isfield(sObj.Inverse,'Decrement')
                sObj.Inverse.Decrement=nan;
            end

            if ~isfield(sObj.Inverse,'nFuncEval')
                sObj.Inverse.nFuncEval=0;
            end

            if ~isfield(sObj.Inverse,'ConjGradUpdate')
                sObj.Inverse.ConjGradUpdate=0;
            end

            % (15 November 2026) individual terms of the cost function, same length as Inverse.J so that inverse runs can be
            % continued (NaN for the iterations carried out before these fields were introduced)
            for ff=["Juv","Jhdot","JBobs","InnerIterations","TrustRegionRadius","WeightedVariables","ElapsedTime"]
                if ~isfield(sObj.Inverse,ff)
                    sObj.Inverse.(ff)=nan(size(sObj.Inverse.J));
                end
            end


            % (5 Dec 2026) flags of uvhRootFinding.m and uvh2NotConvergent.m
            for ff=["uvhExitNegativeThickness","uvhExitNegativeThicknessInRescue"]
                if ~isfield(sObj.Forward,ff)
                    sObj.Forward.(ff)=false;
                end
            end

            if ~isfield(sObj.Forward,'AdaptiveTimeSteppingResetCounter')
                sObj.Forward.AdaptiveTimeSteppingResetCounter=0;
            end

            if ~isfield(sObj.Forward,'uvhIterations')

                N=2; % initial memory allocation
                sObj.Forward.time=NaN(N,1);
                sObj.Forward.dt=NaN(N,1);
                sObj.Forward.uvhIterations=NaN(N,1);
                sObj.Forward.uvhResidual=NaN(N,1);
                sObj.Forward.uvhBackTrackSteps=NaN(N,1);

                sObj.Forward.uvhActiveSetIterations=NaN(N,1);
                sObj.Forward.uvhActiveSetCyclical=NaN(N,1);
                sObj.Forward.uvhActiveSetConstraints=NaN(N,1);

            end

            if ~isfield(sObj.Forward,'hActiveSetIterations')
                N=2; 
                sObj.Forward.hActiveSetIterations=NaN(N,1);
                sObj.Forward.hActiveSetCyclical=NaN(N,1);
                sObj.Forward.hActiveSetConstraints=NaN(N,1);

            end

            if ~isfield(sObj.BackTrack,'iarm')

                sObj.BackTrack.Converged=NaN;
                sObj.BackTrack.iarm=NaN;
                sObj.BackTrack.Infovector=NaN;
                sObj.BackTrack.nFuncEval=NaN;
                sObj.BackTrack.nExtrapolationSteps=NaN;


            end

            if ~isfield(sObj.Forward,'hiCount')
                sObj.Forward.hiCount=0;
            end


            if ~isfield(sObj.Forward,'ubvbRecalculatedOnNewMesh')
                sObj.Forward.ubvbRecalculatedOnNewMesh=false;
            end

     

            if ~isfield(sObj.Inverse,'nFuncEval')
                sObj.Inverse.nFuncEval = 0 ;
            end



            if ~isfield(sObj.CPU,"tic")
                sObj.CPU.tic=duration(0,0,0);
                sObj.CPU.toc=duration(0,0,0);
            end

            if ~isfield(sObj.CPU,"Total")
                 sObj.CPU.Total=duration(0,0,0);
            end

            if ~isa(sObj.CPU.Total,"duration")
                sObj.CPU.Total=duration(0,0,0);
            end

            if ~sObj.hasNameValue("WallTime")
               sObj.addNameValue("WallTime",struct("Total",duration(0,0,0),"tic",duration(0,0,0),"toc",duration(0,0,0)))
            end
     

            if ~isfield(sObj.WallTime,"Total")
                sObj.WallTime.Total=duration(0,0,0);
                sObj.WallTime.tic=duration(0,0,0);
                sObj.WallTime.toc=duration(0,0,0);
            end

            if ~isa(sObj.WallTime.Total,"duration")   % (12 Nov 2026) in some old files a datetime
                sObj.WallTime.Total=duration(0,0,0);
            end

            % (12 Nov 2026) The assembly and solution timers were initialised as [] and therefore never accumulated ([]+x is []).
            for g=["Assembly","Solution"]
                if ~isfield(sObj.CPU,g) || ~isstruct(sObj.CPU.(g))
                    sObj.CPU.(g)=struct("uv",0,"uvh",0);
                end
                for f=["uv","uvh"]
                    if ~isfield(sObj.CPU.(g),f) || isempty(sObj.CPU.(g).(f)) || ~isnumeric(sObj.CPU.(g).(f))
                        sObj.CPU.(g).(f)=0;
                    end
                end
            end

            if ~sObj.hasNameValue("LevelSet")

                N=2;
                sObj.addNameValue("LevelSet",struct("iCount",0,"time",NaN(N,1),"Iterations",NaN(N,1),"Residual",NaN(N,1),"BackTrackSteps",NaN(N,1),"Phase",strings(N,1)))
           
            end

            % (5 Dec 2026) Generic: add every field that the current constructor defines but the loaded object lacks, with its default
            % value (recursively in sub-structures). A field added to the constructor in future is thereby also added to older objects
            % (eg in restart files), without further code here. The special cases above remain for fields whose type has changed.
            Default=UaRunInfo() ;
            for p=["Inverse","Forward","BackTrack","CPU","WallTime","Message","MeshAdapt","File","Mapping","LevelSet"]
                if ~sObj.hasNameValue(p)
                    sObj.addNameValue(p,Default.(p)) ;
                elseif isstruct(Default.(p))
                    v=sObj.(p) ;
                    if isstruct(v)
                        sObj.updateValue(p,UaRunInfo.AddMissingFields(v,Default.(p))) ;
                    end
                end
            end

            % (5 Dec 2026) The arrays with one element per run step (Forward) or per level-set solve (LevelSet) are brought to a common
            % length (see UaRunInfo.StepArrayFields and ConsistentStepArrays). In an older object some of them may be missing or have a
            % different length. Missing values are NaN. (The arrays are further extended to the run-step number of a restart run in
            % GetInputsForForwardRestartRun.m, using ExtendAllocations.)
            [FwdFields,LSFields,LSStringFields]=UaRunInfo.StepArrayFields() ;
            sObj.updateValue("Forward",UaRunInfo.ConsistentStepArrays(sObj.Forward,FwdFields,2)) ;
            sObj.updateValue("LevelSet",UaRunInfo.ConsistentStepArrays(sObj.LevelSet,LSFields,2,LSStringFields)) ;


       

            %if sObj.hasNameValue("Name")
            %     nameArray = split(sObj.Name);
            %     sObj.addNameValue("FirstName",nameArray(1));
            %     sObj.addNameValue("LastName",nameArray(2));
            %     sObj.remove("Name");
            %     sObj.rename("Department","Division");
            %     id = split(sObj.EmployeeID,"-");
            %     sObj.updateValue("EmployeeID",id(2));
            % end
            %end

        end
    end

end
