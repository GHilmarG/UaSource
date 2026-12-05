



function [UserVar,RunInfo,F1,l1,BCs1,dt]=uvhRootFinding(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l0,l1,BCs1)


narginchk(9,9)

% F1.dt is the time step. CtrlVar.dt is only a copy of F1.dt, kept for compatibility with older code.
if isempty(F1.dt) || ~isfinite(F1.dt) || F1.dt<=0
    F1.dt=CtrlVar.dt ;
elseif F1.dt~=CtrlVar.dt
    fprintf("uvhRootFinding: F1.dt=%g and CtrlVar.dt=%g differ on input. F1.dt is used. \n",F1.dt,CtrlVar.dt)
end
CtrlVar.dt=F1.dt ;
dt=F1.dt ;


RunInfo.Forward.ActiveSetConverged=1;
iActiveSetIteration=0;
RunInfo.Forward.ActiveSetLockedNodes=[];   % (9 Oct 2026) nodes kept constrained for the rest of this time step, see ActiveSetUpdate
RunInfo.Forward.ActiveSetNoFurtherReleases=false;
RunInfo.Forward.ActiveSetah=[];   % (31 Oct 2026) nodal rates of the thickness constraints from the last active-set update of this time step, see ActiveSetUpdate.m
F0.lGL=GroundingLineTransitionLength(CtrlVar,MUA,F0) ; F1.lGL=F0.lGL ;   % (2 Nov 2026) transition length of the grounding-line mask from the state at the start of the time step
BCs1AtStartOfStep=BCs1 ;   % (2 Nov 2026) active set at the start of the time step: if the time step is reduced, the solve starts again from it (uvh2NotConvergent.m)
isActiveSetCyclical=NaN;
nlIt=nan(CtrlVar.NRitmax,1);
BCsLastSolve=[] ; lLastSolve=[] ;   % (15 Oct 2026) boundary conditions and multipliers of the last uvh solve, used to calculate F1.ah





if CtrlVar.LevelSetMethod &&  ~isnan(CtrlVar.LevelSetDownstreamAGlen) &&  ~isnan(CtrlVar.LevelSetDownstream_nGlen)

    if isempty(F0.LSFMask)  % If I have already solved the LSF equation, this will not be empty and does not need to be recalculated (ToDo)
        F0.LSFMask=CalcMeshMask(CtrlVar,MUA,F0.LSF,0);
    end

    F1.LSFMask=F0.LSFMask;
    if ~isnan(CtrlVar.LevelSetDownstreamAGlen)
        F0.AGlen(F0.LSFMask.NodesOut)=CtrlVar.LevelSetDownstreamAGlen;
        F1.AGlen(F1.LSFMask.NodesOut)=CtrlVar.LevelSetDownstreamAGlen;
        F0.n(F0.LSFMask.NodesOut)=CtrlVar.LevelSetDownstream_nGlen;
        F1.n(F1.LSFMask.NodesOut)=CtrlVar.LevelSetDownstream_nGlen;
    end

end


if ~CtrlVar.ThicknessConstraints

    % (14 Oct 2026) The explicit estimate of h1 is not clipped at ThickMin (see ExplicitEstimationForUaFields.m). The iterate is made feasible here.
    F1.h=max(F1.h,CtrlVar.ThickMin) ;

    [UserVar,RunInfo,F1,l1,BCs1]=uvh2D(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1);

    if ~RunInfo.Forward.uvhConverged

        [UserVar,RunInfo,F1,F0,~,l1,BCs1,dt]=uvh2NotConvergent(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l0,l1,BCs1,BCs1AtStartOfStep) ;

        % The time step has been reduced. Continue with the reduced time step, both in the remaining solves in this function
        % and on return. F1.dt is the master and CtrlVar.dt only a copy.
        F0.dt=F1.dt ;  CtrlVar.dt=F1.dt ;  dt=F1.dt ;

    end
   
    BCsLastSolve=BCs1 ; lLastSolve=l1 ;   % (15 Oct 2026) see end of this function
    F1=UpdateFtimeDerivatives(UserVar,RunInfo,CtrlVar,MUA,F1,F0,BCs1,l1) ;
   % F1=UpdateFtimeDerivatives(UserVar,RunInfo,CtrlVar,MUA,F1,F0) ; % but currently F0 is not returned...


    if numel(RunInfo.Forward.uvhActiveSetIterations)<CtrlVar.CurrentRunStepNumber
        RunInfo.Forward.uvhActiveSetIterations=[RunInfo.Forward.uvhActiveSetIterations;RunInfo.Forward.uvhActiveSetIterations+NaN];
        RunInfo.Forward.uvhActiveSetCyclical=[RunInfo.Forward.uvhActiveSetCyclical;RunInfo.Forward.uvhActiveSetCyclical+NaN];
        RunInfo.Forward.uvhActiveSetConstraints=[RunInfo.Forward.uvhActiveSetConstraints;RunInfo.Forward.uvhActiveSetConstraints+NaN];
    end

    RunInfo.Forward.uvhActiveSetIterations(CtrlVar.CurrentRunStepNumber)=NaN ;
    RunInfo.Forward.uvhActiveSetCyclical(CtrlVar.CurrentRunStepNumber)=NaN;
    RunInfo.Forward.uvhActiveSetConstraints(CtrlVar.CurrentRunStepNumber)=NaN;






else   %  Thickness constraints used

    [UserVar,RunInfo,F1,l1,BCs1,~,Activated,Released]=ActiveSetInitialisation(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1) ;
    % (5 Dec 2026) The active set at the start of the time step is the initialised one, including the predictive activations and any
    % other changes made by ActiveSetInitialisation. If the time step is reduced, uvh2NotConvergent.m resets the active set to this, and
    % not to the active set before the initialisation (as previously: eg 26886 instead of 26890 constraints, so that predictive
    % activations were lost).
    BCs1AtStartOfStep=BCs1 ;
    RunInfo.Forward.ActiveSetDeferredReleases=[] ;   % (25 Oct 2026) deferred releases of the previous time step have now been used, see below
    % (14 Oct 2026) The explicit estimate of h1 is not clipped at ThickMin (see ExplicitEstimationForUaFields.m). The iterate is made feasible here. This is done after the active set has been initialised, as the
    % (unclipped) estimate may be used there to predict the active set (CtrlVar.ActiveSet.PredictiveActivation).
    F1.h=max(F1.h,CtrlVar.ThickMin) ;
    LastReleased=Released;  % Maybe here I should consider the possibility that the mesh has not changed and that I can use again the previous LastReleased and LastActivated list?
    LastActivated=Activated;
    iCounter=1;
    FinalSolveAfterCycle=false;   % (9 Oct 2026) see below

    while true   % active-set loop

        fprintf(CtrlVar.fidlog,' ----------> Active-set Iteration #%-i <----------  \n',iActiveSetIteration);

        if CtrlVar.ThicknessConstraintsInfoLevel>=1
            if numel(BCs1.hPosNode)>0 || CtrlVar.ThicknessConstraintsInfoLevel>=10
                fprintf(CtrlVar.fidlog,' Number of active thickness constraints is %-i \n',numel(BCs1.hPosNode));
            end
        end

        % After some thought decided not to make iterate feasible, as the BCs should take care of this.
        % The issue is that by modifying h,ub,vb,  a repeat of a fully converged uvh solve does not start at
        % previous converged solution. Furthermore, with respect to the h thickness, the initial active set will not include those
        % nodes where the h has been modified, prior to solve, in this way. Most likely h will then again become negative at those
        % nodes and this will then likely result in an additional active set update.
        %
        % %
         F1.h(BCs1.hPosNode)=CtrlVar.ThickMin;       % Make sure iterate is feasible, but this should be dealt with by the BCs anyhow
        % F1.ub(BCs1.hPosNode)=F0.ub(BCs1.hPosNode);  % might help with convergence
        % F1.vb(BCs1.hPosNode)=F0.vb(BCs1.hPosNode);

        % (14 Oct 2026) The uvh iteration may be ended early if free nodes have non-positive thickness (see SSTREAM_TransientImplicit),
        % but only if a further active-set iteration is possible, so that the result of that solve is never accepted.
        EarlyExitOption=true ;
        if isfield(CtrlVar,"ActiveSet") && isfield(CtrlVar.ActiveSet,"EarlyExitOnNegativeThickness") ; EarlyExitOption=CtrlVar.ActiveSet.EarlyExitOnNegativeThickness ; end
        CtrlVar.uvhEarlyExitNegativeThicknessAllowed = EarlyExitOption && (iActiveSetIteration < CtrlVar.ThicknessConstraintsItMax) && ~FinalSolveAfterCycle ;
        [UserVar,RunInfo,F1,l1,BCs1]=uvh2D(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l1,BCs1);

        StalledPass=false ;
        EarlyExitPass=false ;   % (14 Oct 2026)
        if ~RunInfo.Forward.uvhConverged

            % (14 Oct 2026) Was the iteration ended early because free nodes have non-positive thickness? The active set is then updated
            % (these nodes are activated), and the iteration continued with the same time step, as for a stalled iteration.
            EarlyExitPass = isfield(RunInfo.Forward,"uvhExitNegativeThickness") && RunInfo.Forward.uvhExitNegativeThickness ;

            % Did the iteration stall with a small residual? If so, reducing the time step is unlikely to help. The active set is
            % then updated instead (see below), and the iteration started again from the current iterate with the same time step.
            % Only if the residual is large, or if the active set can not be changed, is the time step reduced.
            uvhStalledTol=1e-6 ;
            if isfield(CtrlVar,"uvhStalledForceTolerance") ; uvhStalledTol=CtrlVar.uvhStalledForceTolerance ; end
            StalledPass = isfield(RunInfo.Forward,"uvhStalled") && RunInfo.Forward.uvhStalled ...
                && isfield(RunInfo.Forward,"uvhrForce") && RunInfo.Forward.uvhrForce < uvhStalledTol ;

            if EarlyExitPass
                fprintf(" uvhRootFinding: The uvh iteration was ended because free nodes have non-positive ice thickness. The time step is not reduced. The active set is updated. \n")
            elseif StalledPass
                fprintf(" uvhRootFinding: The uvh iteration stalled with rForce=%g, which is below %g. The time step is not reduced. The active set is updated and the iteration continued from the current iterate with dt=%g. \n",RunInfo.Forward.uvhrForce,uvhStalledTol,F1.dt)
            else
                [UserVar,RunInfo,F1,F0,l0,l1,BCs1,dt]=uvh2NotConvergent(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l0,l1,BCs1,BCs1AtStartOfStep);

                % The time step has been reduced. Continue with the reduced time step, both in the remaining solves in this function
                % and on return. F1.dt is the master and CtrlVar.dt only a copy.
                F0.dt=F1.dt ;  CtrlVar.dt=F1.dt ;  dt=F1.dt ;
                % (5 Dec 2026) The rescue returned with a reduced time step because free nodes had non-positive thickness (see uvh2NotConvergent.m):
                % as for an early exit (see above), the active set is now updated (activations only), and the loop continues with the reduced time
                % step.
                if isfield(RunInfo.Forward,"uvhExitNegativeThicknessInRescue") && RunInfo.Forward.uvhExitNegativeThicknessInRescue
                    EarlyExitPass=true ;
                end
            end

        end

        % (15 Oct 2026) Keep the boundary conditions and multipliers of this solve, as the active set may be updated below without a
        % further solve (if the maximum number of active-set iterations is reached).
        BCsLastSolve=BCs1 ; lLastSolve=l1 ;

        if any(F1.h(BCs1.hPosNode) < CtrlVar.ThickMin)

            % Due to numerical errors it can sometimes happen that
            % on return even nodes in the active set
            % violate the pos thickness constraint.

            F1.h(BCs1.hPosNode) = CtrlVar.ThickMin ;
            if CtrlVar.ThicknessConstraintsInfoLevel>=1
                fprintf('Active-set: Resetting to limit. \n')
            end
        end




        switch CtrlVar.FlowApproximation
            case "SSTREAM"

                nlIt(iCounter)=RunInfo.Forward.uvhIterations(CtrlVar.CurrentRunStepNumber);  iCounter=iCounter+1;

                % so what is the best estimate for number of NR-uvh iterations over the active set iteration
                % It is possible that if several active set iterations are done, the mean value will be
                % so small that selecting a time step based on that mean value will cause convergence issues in the first active set
                % iteration at a later stage.

                % RunInfo.Forward.uvhIterations(CtrlVar.CurrentRunStepNumber)=mean(nlIt,'omitnan');
                RunInfo.Forward.uvhIterations(CtrlVar.CurrentRunStepNumber)=max(nlIt,[],'omitnan');


            case "SSHEET"
                nlIt(iCounter)=RunInfo.Forward.hIterations(CtrlVar.CurrentRunStepNumber);  iCounter=iCounter+1;
                RunInfo.Forward.hIterations(CtrlVar.CurrentRunStepNumber)=mean(nlIt,'omitnan');
        end

        % (9 Oct 2026) If the active set was found to be cyclical in the previous active-set iteration, this was a final solve with
        % that last active set, and the loop is now exited without a further update. The returned solution is then consistent with
        % the returned active set. (If this final solve stalled, the loop is continued as usual, see above.)
        if FinalSolveAfterCycle && ~StalledPass
            break
        end
        FinalSolveAfterCycle=false;

        % Update active set once uvh solution has been found.
        % Note: If this active-set iteration does not converge,
        %       the uvh solution and the active set are not consistence,
        %       i.e. the uvh solution was not obtained for the BCs in the active set.
        CtrlVarAS=CtrlVar ;
        if StalledPass || EarlyExitPass ; CtrlVarAS.ActiveSet.ReleaseAlpha=inf ; end    % a stalled solve has not converged and its multipliers are less reliable: no releases, only activations
        [UserVar,RunInfo,BCs1,~,isActiveSetModified,isActiveSetCyclical,Activated,Released]=ActiveSetUpdate(UserVar,RunInfo,CtrlVarAS,MUA,F1,l1,BCs1,iActiveSetIteration,LastReleased,LastActivated);

        LastReleased=Released;
        LastActivated=Activated;
        iActiveSetIteration=iActiveSetIteration+1;

        if (StalledPass || EarlyExitPass) && (~isActiveSetModified || isActiveSetCyclical)

            % The solve stalled, but the active set can not be used to resolve this. Now reduce the time step.
            fprintf(" uvhRootFinding: The stalled uvh iteration can not be resolved by changing the active set. \n")
            dtBeforeReduction=F1.dt ;
            [UserVar,RunInfo,F1,F0,l0,l1,BCs1,dt]=uvh2NotConvergent(UserVar,RunInfo,CtrlVar,MUA,F0,F1,l0,l1,BCs1,BCs1AtStartOfStep);
            F0.dt=F1.dt ;  CtrlVar.dt=F1.dt ;  dt=F1.dt ;
            % (12 Nov 2026) Also continue if the solve converged with an increased grounding-line transition length (rescue branch 1 of
            % uvh2NotConvergent, same time step and active set): the active set must now be updated for that solution.
            if F1.dt < dtBeforeReduction || (isfield(RunInfo.Forward,"uvhTransitionLengthRescued") && RunInfo.Forward.uvhTransitionLengthRescued)
                continue      % solve again, now with the reduced time step, or with the increased transition length
            end

        end

        % (25 Oct 2026) Deferred release (CtrlVar.ActiveSet.DeferReleases): if, after a converged solve, the update only releases nodes (no
        % activations), the solution of that solve (with these nodes still at ThickMin) is accepted, and the active-set loop is left without
        % a further solve. BCs1 has these nodes already released, so they are released at the start of the next time step. Their numbers are
        % kept in RunInfo.Forward.ActiveSetDeferredReleases, so that ActiveSetInitialisation does not activate them again right away through
        % the predictive activation. Releases are only deferred if, for all released nodes, the estimated thickening within the time step
        % (see ActiveSetUpdate.m) is less than CtrlVar.ActiveSet.DeferReleasesMaxThickening*ThickMin.
        DeferOption=isfield(CtrlVar,"ActiveSet") && isfield(CtrlVar.ActiveSet,"DeferReleases") && CtrlVar.ActiveSet.DeferReleases ;
        if DeferOption && isActiveSetModified && ~isequal(isActiveSetCyclical,true) && isempty(Activated) && ~isempty(Released) ...
                && ~StalledPass && ~EarlyExitPass && RunInfo.Forward.uvhConverged
            Thickening=[] ; if isfield(RunInfo.Forward,"ActiveSetReleasedThickening") ; Thickening=RunInfo.Forward.ActiveSetReleasedThickening ; end
            MaxThickening=inf ; if isfield(CtrlVar.ActiveSet,"DeferReleasesMaxThickening") ; MaxThickening=CtrlVar.ActiveSet.DeferReleasesMaxThickening ; end
            if ~isempty(Thickening) && all(Thickening < MaxThickening*CtrlVar.ThickMin)
                if isfield(MUA,"MeshKey") && ~isempty(MUA.MeshKey) ; Key=MUA.MeshKey ; else ; Key=MeshKey(MUA) ; end
                RunInfo.Forward.ActiveSetDeferredReleases=struct("Nodes",Released(:),"TopologyKey",Key.Topology) ;
                q=Thickening/CtrlVar.ThickMin ;
                fprintf(CtrlVar.fidlog,' Deferred releases: %i nodes to be released at the start of the next time step, without a further solve. Estimated thickening/ThickMin (min|median|max)=(%g|%g|%g) \n',...
                    numel(Released),min(q),median(q),max(q)) ;
                break
            end
        end

        if ~isActiveSetModified
            fprintf(' Leaving active-set loop because active set unchanged in last active-set iteration. \n')
            break

        end

        if isActiveSetCyclical

            fprintf(" Leaving active-set pos. thickness loop because it has become cyclical, after a final uvh solve with the last active set.\n");

            % (9 Oct 2026) One final uvh solve is done with the last active set (previously the loop was exited without this, and the
            % returned uvh solution was then not consistent with the returned active set). The loop is exited after that solve.
            FinalSolveAfterCycle=true;
            continue

        end


        if  iActiveSetIteration > CtrlVar.ThicknessConstraintsItMax
            RunInfo.Forward.ActiveSetConverged=0;
            fprintf(' Leaving active-set pos. thickness loop because number of active-set iteration (%i) greater than maximum allowed (CtrlVar.ThicknessConstraintsItMax=%i). \n ',iActiveSetIteration,CtrlVar.ThicknessConstraintsItMax)
            break
        end

    end   % end of active set loop


    % nodes where thickness still is too small. (9 Oct 2026) This can only happen if the active-set loop was left because the maximum
    % number of active-set iterations (CtrlVar.ThicknessConstraintsItMax) was reached. The last update of the active set is then
    % carried forward to the next time step.
    ActTol=0 ; if isfield(CtrlVar,"ActiveSet") && isfield(CtrlVar.ActiveSet,"ActivationTolerance") ; ActTol=CtrlVar.ActiveSet.ActivationTolerance ; end   % (14 Oct 2026)
    ToBeActivated=setdiff(find(F1.h < CtrlVar.ThickMin*(1-ActTol)),BCs1.hFixedNode) ;   % (14 Oct 2026) nodes within the activation tolerance are accepted


    if numel(ToBeActivated)>0

        warning('some h1 <ThickMin on return from active-set loop. min(h1)=%-g',min(F1.h)) ;

        if CtrlVar.ThicknessConstraintsInfoLevel >= 10
            fprintf('\tNodes with thickness<ThickMin: ') ; fprintf('\t %10i \t %10i \t %10i \t %10i \t  %10i \t  %10i \t  %10i \t  %10i \t  %10i \t  %10i \n  ',ToBeActivated)  ; fprintf('\n')
            fprintf('\t                    thickness: ') ; fprintf('\t %10g \t %10g \t %10g \t %10g \t  %10g \t  %10g \t  %10g \t  %10g \t  %10g \t  %10g \n  ',F1.h(ToBeActivated))  ;  fprintf('\n')
        end

        if CtrlVar.ResetThicknessToMinThickness
            F1.h(F1.h<CtrlVar.ThickMin)=CtrlVar.ThickMin;
            %fprintf(CtrlVar.fidlog,' Found %-i thickness values less than %-g. Min thickness is %-g.',numel(indh0),CtrlVar.ThickMin,min(h));
            fprintf(CtrlVar.fidlog,' Setting h1(h1<%-g)=%-g \n ',CtrlVar.ThickMin,CtrlVar.ThickMin) ;
        end

    end


    if  ~RunInfo.Forward.ActiveSetConverged
        fprintf(CtrlVar.fidlog,' Warning: In enforcing thickness constraints and finding a critical point, the loop was exited due to maximum number of iterations (%i) being reached. \n',CtrlVar.ThicknessConstraintsItMax);
    else
        if numel(BCs1.hPosNode)>0
            fprintf(CtrlVar.fidlog,'----- Active-set iteration converged after %-i iterations, constraining %-i thicknesses  \n \n ',iActiveSetIteration-1,numel(BCs1.hPosNode));
        end
    end



end



%% (15 Oct 2026) Reactions of the thickness constraints as an output
% F1.ah is the equivalent local mass-balance rate of all thickness constraints (active set, level set, and user-defined thickness
% boundary conditions), positive where ice is added and negative where ice is removed (see ThicknessConstraintReactions.m). The total
% rates at which mass is added and removed by the constraints (eg removed by calving downstream of a calving front) are stored in
% RunInfo.Forward. This is a diagnostic quantity only.
if ~isempty(BCsLastSolve)
    try
        [F1.ah,rhAll]=ThicknessConstraintReactions(CtrlVar,MUA,F1,BCsLastSolve,lLastSolve) ;
        MassRate=-rhAll/F1.dt ;                                      % mass per time added (positive) or removed (negative) at each node
        RunInfo.Forward.ThicknessConstraintsMassAdded(CtrlVar.CurrentRunStepNumber)=sum(MassRate(MassRate>0)) ;
        RunInfo.Forward.ThicknessConstraintsMassRemoved(CtrlVar.CurrentRunStepNumber)=sum(MassRate(MassRate<0)) ;
    catch ME
        warning('uvhRootFinding:ThicknessConstraintReactions','Reactions of thickness constraints could not be calculated: %s',ME.message) ;
        F1.ah=[] ;
    end
end

RunInfo.Forward.uvhActiveSetIterations(CtrlVar.CurrentRunStepNumber)=iActiveSetIteration-1 ;
RunInfo.Forward.uvhActiveSetCyclical(CtrlVar.CurrentRunStepNumber)=isActiveSetCyclical;
RunInfo.Forward.uvhActiveSetConstraints(CtrlVar.CurrentRunStepNumber)=numel(BCs1.hPosNode);

F1.solution="-uvh-" ; 

end
