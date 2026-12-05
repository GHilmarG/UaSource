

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

            N=2; % initial memory allocation
            obj.Forward.uvConverged=false;
            obj.Forward.uvIterations=NaN(N,1);
            obj.Forward.uvResidual=NaN(N,1);
            obj.Forward.uvBackTrackSteps=NaN(N,1);

            obj.Forward.uv2hIterations=NaN(N,1);

            obj.Forward.dtRestart=NaN;


            N=2; % initial memory allocation
            obj.Forward.time=NaN(N,1);
            obj.Forward.dt=NaN(N,1);
            obj.Forward.uvhConverged=false;
            obj.Forward.uvhIterations=NaN(N,1);
            obj.Forward.uvhResidual=NaN(N,1);
            obj.Forward.uvhBackTrackSteps=NaN(N,1);
            obj.Forward.uvhExitNegativeThickness=false;           % (5 Dec 2026) uvh solve ended early because free nodes have non-positive thickness
            obj.Forward.uvhExitNegativeThicknessInRescue=false;   % (5 Dec 2026) the same, within the time-step reduction of uvh2NotConvergent.m
            obj.Forward.GLCourantMedian=NaN(N,1);   % (2 Nov 2026) grounding-line Courant number of each time step, see GroundingLineCourantNumber.m
            obj.Forward.GLCourantP90=NaN(N,1);
            obj.Forward.GLCourantMax=NaN(N,1);

            obj.Forward.uvhActiveSetIterations=NaN(N,1);
            obj.Forward.uvhActiveSetCyclical=NaN(N,1);
            obj.Forward.uvhActiveSetConstraints=NaN(N,1);

            obj.Forward.hActiveSetIterations=NaN(N,1);
            obj.Forward.hActiveSetCyclical=NaN(N,1);
            obj.Forward.hActiveSetConstraints=NaN(N,1);

            obj.Forward.hConverged=0;
            obj.Forward.hIterations=NaN(N,1);
            obj.Forward.hResidual=NaN(N,1);
            obj.Forward.hBackTrackSteps=NaN(N,1);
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
            obj.LevelSet.time=NaN(N,1);
            obj.LevelSet.Iterations=NaN(N,1);
            obj.LevelSet.Residual=NaN(N,1);
            obj.LevelSet.BackTrackSteps=NaN(N,1);
            obj.LevelSet.Phase=strings(N,1);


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

        function obj=ExtendAllocations(obj,CtrlVar,index)

            nElements=numel(obj.Forward.time) ;

            if index>nElements
                nPadding=max(2*nElements,index) ;
                Padding=nan(nPadding,1);
            else
                return
            end

            if contains(CtrlVar.ForwardTimeIntegration,["-uvh-","-uv-"])



                obj.Forward.time=UaResize(obj.Forward.time,nPadding,FillValue=nan) ; 
                obj.Forward.dt=UaResize(obj.Forward.dt,nPadding,FillValue=nan) ; 

                obj.Forward.uvhIterations=UaResize(obj.Forward.uvhIterations,nPadding,FillValue=nan) ; 
                obj.Forward.uvhResidual=UaResize(obj.Forward.uvhResidual,nPadding,FillValue=nan) ; 
                obj.Forward.uvhBackTrackSteps=UaResize(obj.Forward.uvhBackTrackSteps,nPadding,FillValue=nan) ; 
                for fGL=["GLCourantMedian","GLCourantP90","GLCourantMax"]   % (2 Nov 2026)
                    if ~isfield(obj.Forward,fGL) ; obj.Forward.(fGL)=NaN(nElements,1) ; end
                    obj.Forward.(fGL)=UaResize(obj.Forward.(fGL),nPadding,FillValue=nan) ;
                end

                obj.Forward.uvhActiveSetIterations=UaResize(obj.Forward.uvhActiveSetIterations,nPadding,FillValue=nan) ; 
                obj.Forward.uvhActiveSetCyclical=UaResize(obj.Forward.uvhActiveSetCyclical,nPadding,FillValue=nan) ; 
                obj.Forward.uvhActiveSetConstraints=UaResize(obj.Forward.uvhActiveSetConstraints,nPadding,FillValue=nan) ; 


                obj.Forward.hActiveSetIterations=UaResize(obj.Forward.hActiveSetIterations,nPadding,FillValue=nan) ; 
                obj.Forward.hActiveSetCyclical=UaResize(obj.Forward.hActiveSetCyclical,nPadding,FillValue=nan) ; 
                obj.Forward.hActiveSetConstraints=UaResize(obj.Forward.hActiveSetConstraints,nPadding,FillValue=nan) ; 

                obj.Forward.uvIterations=UaResize(obj.Forward.uvIterations,nPadding,FillValue=nan) ; 
                obj.Forward.uvResidual=UaResize(obj.Forward.uvResidual,nPadding,FillValue=nan) ; 
                obj.Forward.uvBackTrackSteps=UaResize(obj.Forward.uvBackTrackSteps,nPadding,FillValue=nan) ; 

                obj.Forward.uv2hIterations=UaResize(obj.Forward.uv2hIterations,nPadding,FillValue=nan) ; 


            end

            if contains(CtrlVar.ForwardTimeIntegration,"-h-")

                obj.Forward.hIterations=[obj.Forward.hIterations;Padding];
                obj.Forward.hResidual=[obj.Forward.hResidual;Padding];
                obj.Forward.hBackTrackSteps=[obj.Forward.hBackTrackSteps;Padding];


            end

            if CtrlVar.LevelSetMethod

                Padding=NaN(nPadding,1);
                obj.LevelSet.time=[obj.LevelSet.time;Padding];
                obj.LevelSet.Iterations=[obj.LevelSet.Iterations;Padding];
                obj.LevelSet.Residual=[obj.LevelSet.Residual;Padding];
                obj.LevelSet.BackTrackSteps=[obj.LevelSet.BackTrackSteps;Padding];
                obj.LevelSet.Phase=[obj.LevelSet.Phase;strings(nPadding,1)];


            end
        end
    end

    methods (Static)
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
