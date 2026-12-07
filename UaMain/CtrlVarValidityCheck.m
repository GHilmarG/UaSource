function CtrlVar=CtrlVarValidityCheck(CtrlVar)

%% (2 Nov 2026) grounding-line transition, see Ua2D_DefaultParameters.m and GroundingLineTransitionLength.m
if isfield(CtrlVar,"kH")
    error("CtrlVarValidityCheck:kH","CtrlVar.kH is no longer used. Use CtrlVar.GroundingLineTransition.lmin=1/kH instead (the transition length of the grounding-line mask, in m; default 1 m).")
end
% (12 Nov 2026) If CtrlVar.GroundingLineTransition, or its field Rescue, was set as a whole in the user input (eg
% CtrlVar.GroundingLineTransition=struct("lmin",1,"lmax",25,"c",0.5)), the Rescue fields are missing. These are then filled in with their
% default values (Ua2D_DefaultParameters.m), so that the rescue by increasing the transition length (uvh2NotConvergent.m) is on by default.
RescueFields=["isOn","k","MaxIncreases","ReturnToDefault"] ;
if ~isfield(CtrlVar.GroundingLineTransition,"Rescue") || ~isstruct(CtrlVar.GroundingLineTransition.Rescue)
    CtrlVar.GroundingLineTransition.Rescue=struct() ;
end
Missing=RescueFields(~isfield(CtrlVar.GroundingLineTransition.Rescue,RescueFields)) ;
if ~isempty(Missing)
    Defaults=Ua2D_DefaultParameters() ;
    for I=1:numel(Missing)
        CtrlVar.GroundingLineTransition.Rescue.(Missing(I))=Defaults.GroundingLineTransition.Rescue.(Missing(I)) ;
    end
    fprintf("CtrlVarValidityCheck: CtrlVar.GroundingLineTransition.Rescue.{%s} not defined, default values used. \n",strjoin(Missing,","))
end
GLT=CtrlVar.GroundingLineTransition ;
if ~isscalar(GLT.lmin) || ~isfinite(GLT.lmin) || GLT.lmin<=0
    error("CtrlVarValidityCheck:lmin","CtrlVar.GroundingLineTransition.lmin must be a positive, finite scalar.")
end
if ~isscalar(GLT.lmax) || isnan(GLT.lmax) || GLT.lmax<GLT.lmin
    error("CtrlVarValidityCheck:lmax","CtrlVar.GroundingLineTransition.lmax must be a scalar not smaller than CtrlVar.GroundingLineTransition.lmin.")
end
if ~isscalar(GLT.c) || ~isfinite(GLT.c) || GLT.c<0
    error("CtrlVarValidityCheck:c","CtrlVar.GroundingLineTransition.c must be a finite, non-negative scalar.")
end
if isfield(GLT,"Rescue")   % (12 Nov 2026) see uvh2NotConvergent.m (always true here, as missing fields have been filled in above)
    R=GLT.Rescue ;
    if ~isscalar(R.isOn) || ~(islogical(R.isOn) || isnumeric(R.isOn))
        error("CtrlVarValidityCheck:RescueisOn","CtrlVar.GroundingLineTransition.Rescue.isOn must be a logical scalar.")
    end
    if ~isscalar(R.k) || ~isfinite(R.k) || R.k<=0
        error("CtrlVarValidityCheck:Rescuek","CtrlVar.GroundingLineTransition.Rescue.k must be a positive, finite scalar.")
    end
    if ~isscalar(R.MaxIncreases) || ~isfinite(R.MaxIncreases) || R.MaxIncreases<0 || R.MaxIncreases~=round(R.MaxIncreases)
        error("CtrlVarValidityCheck:RescueMaxIncreases","CtrlVar.GroundingLineTransition.Rescue.MaxIncreases must be a non-negative integer.")
    end
    if ~isscalar(R.ReturnToDefault) || ~(islogical(R.ReturnToDefault) || isnumeric(R.ReturnToDefault))
        error("CtrlVarValidityCheck:RescueReturnToDefault","CtrlVar.GroundingLineTransition.Rescue.ReturnToDefault must be a logical scalar.")
    end
end

%% (2 Nov 2026) the element-wise kH has been replaced by the nodal transition length (CtrlVar.GroundingLineTransition)
if isfield(CtrlVar,"kHElementAlpha")
    error("CtrlVarValidityCheck:kHElementAlpha","CtrlVar.kHElementAlpha is no longer used. The grounding-line transition is now set by CtrlVar.GroundingLineTransition.lmin, .lmax and .c (see Ua2D_DefaultParameters.m).")
end

%  Performs some basic validity checks on CtrlVar


% (26 Oct 2026) the sliding law first: SlidingLawCode.m gives an informative error for former aliases ("W", "B", "C")
SlidingLawCode(CtrlVar.SlidingLaw);

% (1 Nov 2026) The uvh convergence criteria depend on rForce only (uvhResidualsCriteria.m). The previous fields are no longer in the
% defaults, so if they are present they were set by the user: the force entries of the *WorkAndForceTolerances fields are then taken over
% into CtrlVar.uvhDesiredForceTolerance and CtrlVar.uvhAcceptableForceTolerance, and the *WorkOrForceTolerances fields are ignored.
OldUvhTol=["uvhDesiredWorkAndForceTolerances","uvhDesiredForceTolerance";"uvhAcceptableWorkAndForceTolerances","uvhAcceptableForceTolerance";
           "hDesiredWorkAndForceTolerances","hDesiredForceTolerance";"hAcceptableWorkAndForceTolerances","hAcceptableForceTolerance";
           "LSFDesiredWorkAndForceTolerances","LSFDesiredForceTolerance";"LSFAcceptableWorkAndForceTolerances","LSFAcceptableForceTolerance";
           "uvDesiredWorkAndForceTolerances","uvDesiredForceTolerance";"uvAcceptableWorkAndForceTolerances","uvAcceptableForceTolerance"] ;   % (1 Nov 2026) also h, level set and uv
for iOld=1:size(OldUvhTol,1)
    if isfield(CtrlVar,OldUvhTol(iOld,1))
        CtrlVar.(OldUvhTol(iOld,2))=CtrlVar.(OldUvhTol(iOld,1))(2) ;
        warning("CtrlVarValidityCheck:uvhWorkTolerances","CtrlVar.%s is no longer used (1 Nov 2026): the convergence criteria depend on rForce only. Its force entry is used, ie CtrlVar.%s=%g. Set CtrlVar.%s instead.",OldUvhTol(iOld,1),OldUvhTol(iOld,2),CtrlVar.(OldUvhTol(iOld,2)),OldUvhTol(iOld,2))
    end
end
for OldField=["uvhDesiredWorkOrForceTolerances","uvhAcceptableWorkOrForceTolerances","hDesiredWorkOrForceTolerances","hAcceptableWorkOrForceTolerances","LSFDesiredWorkOrForceTolerances","LSFAcceptableWorkOrForceTolerances","uvDesiredWorkOrForceTolerances","uvAcceptableWorkOrForceTolerances"]
    if isfield(CtrlVar,OldField)
        warning("CtrlVarValidityCheck:uvhWorkTolerances","CtrlVar.%s is no longer used (1 Nov 2026) and is ignored: the convergence criteria depend on rForce only (CtrlVar.*DesiredForceTolerance, CtrlVar.*AcceptableForceTolerance).",OldField)
    end
end

% (31 Oct 2026) Evaluation of the mass balance at integration points (CtrlVar.MassBalance.Evaluation="-int-") has been removed: the mass
% balance is always evaluated at the nodes, in the uvh and in the h (uv-h) assembly. A setting of "-node-" is accepted and has no effect.
if isfield(CtrlVar,"MassBalance") && isfield(CtrlVar.MassBalance,"Evaluation") && contains(string(CtrlVar.MassBalance.Evaluation),"-int-")
    error("CtrlVarValidityCheck:MassBalanceEvaluation", ...
        "CtrlVar.MassBalance.Evaluation=""%s"": evaluating the mass balance at integration points is no longer available. The mass balance is always evaluated at the nodes. Remove this setting (eg from DefineInitialInputs.m).", ...
        string(CtrlVar.MassBalance.Evaluation))
end

fn = fieldnames(CtrlVar.MustBe);
for I=1:numel(fn)
    CheckUaCtrlVarFields(CtrlVar,fn{I})
end

%% is user still using doDiagnosti/doPrognostic, set TimeDependentRun accordingly
if isfield(CtrlVar,'doDiagnostic')
    if CtrlVar.doDiagnostic
        CtrlVar.TimeDependentRun=0 ;
    else
        CtrlVar.TimeDependentRun=1 ;
    end
end


if isfield(CtrlVar,'doPrognostic')
    if CtrlVar.doPrognostic
        CtrlVar.TimeDependentRun=1 ;
    else
        CtrlVar.TimeDependentRun=0 ;
    end
end

if isfield(CtrlVar,'doInverseStep')
    if CtrlVar.doInverseStep
        CtrlVar.InverseRun=1;
    else
        CtrlVar.InverseRun=0;
    end
end




%%

if CtrlVar.TimeDependentRun
    CtrlVar.doDiagnostic=0  ;
    CtrlVar.doPrognostic=1 ;
else
    CtrlVar.doDiagnostic=1  ;
    CtrlVar.doPrognostic=0 ;
end

if CtrlVar.InverseRun
    CtrlVar.doInverseStep=1 ;
else
    CtrlVar.doInverseStep=0 ;
end

if ~ismember(CtrlVar.TriNodes,[3 6 10])
    fprintf(CtrlVar.fidlog,'CtrlVar.Trinodes=%-i but must be either 3, 6 or 10 \n',CtrlVar.TriNodes);
    error('Ua:CtrlVarValidityCheck:Trinodes','CtrlVar not valid')
end


%% if user requires an inverse step, set prognostic and diagnostic flags to zero
if CtrlVar.InverseRun    % inverse step takes precedence over prognostic and diagnostic, if conflict
    CtrlVar.doDiagnostic=0  ;
    CtrlVar.doPrognostic=0 ;
    CtrlVar.AdaptMesh=0;
    CtrlVar.MUA.MassMatrix=true;
    CtrlVar.MUA.StiffnessMatrix=true;
end


if CtrlVar.InverseRun  && SlidingLawCode(CtrlVar.SlidingLaw)==3   % Coulomb
    fprintf("Inversion using %s sliding law is not possible!\n",CtrlVar.SlidingLaw)
    error('Ua:CtrlVarValidityCheck:InverseAdapt','CtrlVar not valid')
end

%%

if CtrlVar.ForwardTimeIntegration==""  %  "-uvh-" , "-uv-h-" ,  "-uv-" , "-h-" ;

    if  CtrlVar.TimeDependentRun
        CtrlVar.ForwardTimeIntegration="-uvh-";
    else
        CtrlVar.ForwardTimeIntegration="-uv-";
    end

else

    if CtrlVar.ForwardTimeIntegration=="-uv-"  || CtrlVar.ForwardTimeIntegration=="-phi-"
        CtrlVar.TimeDependentRun=0;
    else
        CtrlVar.TimeDependentRun=1;
    end

end

% (14 Oct 2026) The flags doDiagnostic/doPrognostic are (again) derived from TimeDependentRun here, as TimeDependentRun may have been
% modified above based on CtrlVar.ForwardTimeIntegration. Previously they were only set before that modification, and could then be
% inconsistent with TimeDependentRun (only used for printing information about the run, see PrintRunInfo.m).
if CtrlVar.TimeDependentRun
    CtrlVar.doDiagnostic=0  ;
    CtrlVar.doPrognostic=1 ;
else
    CtrlVar.doDiagnostic=1  ;
    CtrlVar.doPrognostic=0 ;
end

% Again, if inverse run, the modify accordingly
if CtrlVar.InverseRun    % inverse step takes precedence over prognostic and diagnostic, if conflict
    CtrlVar.doDiagnostic=0  ;
    CtrlVar.doPrognostic=0 ;
    CtrlVar.TimeDependentRun=0;
end

%%




if CtrlVar.doplots==0 ; CtrlVar.PlotMesh=0; end

if CtrlVar.StandartOutToLogfile
    CtrlVar.fidlog=fopen(CtrlVar.Logfile,'w');
else
    CtrlVar.fidlog=1;
end

% make sure that Cmin is zero in the SSHEET and the Hybrid flow approximation
if strcmpi(CtrlVar.FlowApproximation,'ssheet') || strcmpi(CtrlVar.FlowApproximation,'hybrid')
    if CtrlVar.Cmin>0
        fprintf('In the SSHEET and the Hybrid flow approximations Cmin must be zero. Cmin set to zero.\n')
        CtrlVar.Cmin=0;
    end
end

if CtrlVar.TimeDependentRun &&  ~CtrlVar.Restart
    CtrlVar.InitialDiagnosticStep=1;  % Always do an initial diagnostic step when starting a transient run. But if a restart run, then do not change this value from that set by the user.
    % An initial diagnostic step is therefore done if:
    % 1) so asked by the user, ie if the user sets CtrlVar.InitialDiagnosticStep=1, and
    % 2) at the beginning of an implicit uvh transient run.
    % Unless asked by the user, no initial diagnostic step is done at the beginning of an implicit uvh transient restart run.
end

% AdaptMesh not allowed in combination with an inverse run

if CtrlVar.AdaptMesh && CtrlVar.InverseRun
    fprintf('UaError: Both CtrlVar.AdaptMesh and CtrlVar.InverseRun are set to true!\n')
    fprintf('As adaptive meshing can only be done in a combination with a forward run this combination is not allowed.\')
    error('Ua:CtrlVarValidityCheck:InverseAdapt','CtrlVar not valid')

end


if isfield(CtrlVar,'nTimeSteps')
    warning('Ua:CtrlVarValidityCheck:nTimeSteps','The field nTimeSteps in the strucure array CtlrVar no longer used. Use the TotalNumberOfForwardRunSteps field instead')
    CtrlVar.TotalNumberOfForwardRunSteps=CtrlVar.nTimeSteps;
end

if isfield(CtrlVar,'GmeshFile')
    error('Ua:CtrlVarValidyCheck','The field CtrlVar.GmeshFile no longer used. Replace with CtrlVar.GmshFile.')
end


if isfield(CtrlVar,'GmeshMeshingAlgorithm')
    error('Ua:CtrlVarValidyCheck','The field CtrlVar.GmeshMeshingAlgorithm no longer used. Replace with CtrlVar.GmshMeshingAlgorithm.')
end

%% adapt

if isfield(CtrlVar,'AdaptMeshIterations')

    fprintf('Note: CtrlVar.AdaptMeshIterations is no longer used.\n')
    fprintf('Use   CtrlVar.AdaptMeshMaxIterations instead.\n')
    error('Ua:CtrlVarValidyCheck','The field CtrlVar.AdaptMeshIterations is no longer used. Replace with CtrlVar.AdaptMeshMaxIterations')

end





%% inverse

if CtrlVar.InverseRun

    % First make sure that CtrlVar.Inverse.InvertFor and CtrlVar.Inverse.Regularize.Field
    % only contain some combinations of "-C-","-logC-","-AGlen-","-logAGlen-" and
    % "-B-"
    %
    % for example : "-A-C-"  -> "-AGlen-C-"

    [CtrlVar.Inverse.InvertFor,status]=SearchAndReplaceInverseFieldsInCtrlVar(CtrlVar.Inverse.InvertFor);

    if ~status
        fprintf(" CtrlVar.Inverse.InvertFor does not appear to have a valid value.\n")
        fprintf(" CtrlVar.Inverse.InvertFor=%s \n",CtrlVar.Inverse.InvertFor)
        error("CtrlVarValidityCheck:CtrlVar.Inverse.InvertForInvalid")
    end



    [CtrlVar.Inverse.Regularize.Field,status]=SearchAndReplaceInverseFieldsInCtrlVar(CtrlVar.Inverse.Regularize.Field);

    if ~status
        fprintf(" CtrlVar.Inverse.Regularize.Field does not appear to have a valid value.\n")
        fprintf(" CtrlVar.Inverse.Regularize.Field=%s \n",CtrlVar.Inverse.Regularize.Field);
        error("CtrlVarValidityCheck:CtrlVar.Inverse.Regularize.Field")
    end

    if strcmpi(CtrlVar.Inverse.DataMisfit.GradientCalculation,"fixpoint")

        error("CtrlVarValidityCheck:fixpointOptionOutdated","The fixpoint option no longer supported")
        CtrlVar.Inverse.Regularize.Field=replace(CtrlVar.Inverse.Regularize.Field,"logAGlen","");
        CtrlVar.Inverse.Regularize.Field=replace(CtrlVar.Inverse.Regularize.Field,"Aglen","");
        CtrlVar.Inverse.InvertFor=replace(CtrlVar.Inverse.InvertFor,"logAGlen","");
        CtrlVar.Inverse.InvertFor=replace(CtrlVar.Inverse.InvertFor,"AGlen","");



    end


    if contains(CtrlVar.Inverse.InvertFor,"-AGlen-")

        error("CtrlVarValidityCheck:OptionOutdated","The AGlen inversion no longer supported, use logAGlen inversion instead. ")

    end


    if contains(CtrlVar.Inverse.InvertFor,"-C-")

        error("CtrlVarValidityCheck:OptionOutdated","The C inversion no longer supported, use logC inversion instead. ")

    end

    if contains(CtrlVar.Inverse.Regularize.Field,"-C-")
        error("CtrlVarValidityCheck:OptionOutdated","The C regularisation no longer supported, use logC regularisation instead. ")
    end

    if contains(CtrlVar.Inverse.Regularize.Field,"-AGlen-")
        error("CtrlVarValidityCheck:OptionOutdated","The A regularisation no longer supported, use logAGlen regularisation instead. ")
    end


    % Don't regularize A if not inverting for A, so
    if ~contains(CtrlVar.Inverse.InvertFor,"AGlen")

        CtrlVar.Inverse.Regularize.Field=replace(CtrlVar.Inverse.Regularize.Field,"-logAGlen-","-");
        CtrlVar.Inverse.Regularize.Field=replace(CtrlVar.Inverse.Regularize.Field,"-AGlen-","-");


    end

    % Don't regularize C if not inverting for C
    if ~contains(CtrlVar.Inverse.InvertFor,"C")

        CtrlVar.Inverse.Regularize.Field=replace(CtrlVar.Inverse.Regularize.Field,"-logC-","-");
        CtrlVar.Inverse.Regularize.Field=replace(CtrlVar.Inverse.Regularize.Field,"-C-","-");


    end

    CtrlVar.Inverse.Regularize.Field=replace(CtrlVar.Inverse.Regularize.Field,"--","-");
    CtrlVar.Inverse.InvertFor=replace(CtrlVar.Inverse.InvertFor,"--","-");

    if ~contains(lower(CtrlVar.Inverse.DataMisfit.GradientCalculation),"adjoint")
        fprintf('the string CtrlVar.Inverse.DataMisfit.GradientCalculation must contain ``adjoint` \n')
        error('Invalid inputs.')
    end

    % create a string with letters indicating which fields are being inverted for
    % e.g "ABC" if inverting for AGlen, B and C.
    CtrlVar.Inverse.InvertForField=string(sort(char(replace(replace(replace(string(CtrlVar.Inverse.InvertFor),"log","") ,"-",""),"AGlen","A")))) ;


    if contains(CtrlVar.Inverse.MinimisationMethod,"MatlabOptimisation")

        if CtrlVar.Inverse.MinimisationMethod=="MatlabOptimisation"
            fprintf("Inversion is HessianBased, ie provides a Hessian approximation. \n")
            CtrlVar.Inverse.MinimisationMethod="MatlabOptimisation-HessianBased";
        end

    end

    if CtrlVar.Inverse.MinimisationMethod=="MatlabOptimisation-HessianBased" && CtrlVar.TriNodes>3


        fprintf("Using CtrlVar.Inverse.MinimisationMethod=%s for other then linear elements (ie for CtrlVar.TriNodes>3) is not recommended. \n",CtrlVar.Inverse.MinimisationMethod)
        fprintf('Consider setting CtrlVar.Inverse.MinimisationMethod="MatlabOptimisation-GradientBased" or using linear elements. \n')
        warning("UaInputs:ParameterCombinationNotRecommended","ParameterCombinationNotRecommented")

    end



    if contains(CtrlVar.Inverse.MinimisationMethod,'HessianBased')   % (not -UaOptimisation-HessianVectorBased-)

        CtrlVar.Inverse.AdjointGradientPreMultiplier='I';

    end

    if contains(CtrlVar.Inverse.InvertFor,"logA")


        if CtrlVar.Inverse.Methodology=="-Matern-"


            if isempty(CtrlVar.Inverse.Matern.logAGlen.alpha) || isempty(CtrlVar.Inverse.Matern.logAGlen.kappa) || isempty(CtrlVar.Inverse.Matern.logAGlen.tau)

                fprintf("\n\n======> In a logAGlenb inversion using the Matern methodology following, these following variables can not be left emtpy: \n")
                fprintf("======>  CtrlVar.Inverse.Matern.logAGlen.alpha \n")
                fprintf("======>  CtrlVar.Inverse.Matern.logAGlen.kappa \n")
                fprintf("======>  CtrlVar.Inverse.Matern.logAGlen.tau \n")

                error("CtrlVarValidityCheck: missing input ")

            end

        else

            if isempty(CtrlVar.Inverse.Regularize.logAGlen.ga)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logAGlen.ga is empty, but needs to be defined in a logA inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end

            if isempty(CtrlVar.Inverse.Regularize.logAGlen.gs)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logAGlen.gs is empty, but needs to be defined in a logA inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end

            if isnan(CtrlVar.Inverse.Regularize.logAGlen.ga)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logAGlen.ga is NaN but needs to be defined in a logA inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end

            if isnan(CtrlVar.Inverse.Regularize.logAGlen.gs)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logAGlen.gs is NaN, but needs to be defined in a logA inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end
        end
    end




    if contains(CtrlVar.Inverse.InvertFor,"logC")


        if CtrlVar.Inverse.Methodology=="-Matern-"


            if isempty(CtrlVar.Inverse.Matern.logC.alpha) || isempty(CtrlVar.Inverse.Matern.logC.kappa) || isempty(CtrlVar.Inverse.Matern.logC.tau)

                fprintf("\n\n======> In a logC inversion using the Matern methodology following, these following variables can not be left emtpy: \n")
                fprintf("======>  CtrlVar.Inverse.Matern.logC.alpha \n")
                fprintf("======>  CtrlVar.Inverse.Matern.logC.kappa \n")
                fprintf("======>  CtrlVar.Inverse.Matern.logC.tau \n")

                error("CtrlVarValidityCheck: missing input ")

            end

        else

            if isempty(CtrlVar.Inverse.Regularize.logC.ga)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logC.ga is empty, but needs to be defined in a logC inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end

            if isempty(CtrlVar.Inverse.Regularize.logC.gs)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logC.gs is empty, but needs to be defined in a logC inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end


            if isnan(CtrlVar.Inverse.Regularize.logC.ga)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logC.ga is NaN, but needs to be defined in a logC inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end

            if isnan(CtrlVar.Inverse.Regularize.logC.gs)

                fprintf("\n\n ======> The variable CtrlVar.Inverse.Regularize.logC.gs is NaN, but needs to be defined in a logC inversion.\n")
                error("CtrlVarValidityCheck: missing input ")

            end
        end
    end

    if isfield(CtrlVar,"ConjugatedGradientsUpdate")

        fprintf("'CtrlVar.ConjugatedGradientsUpdate' no longer used. \n")
        fprintf("Use insted: 'CtrlVar.Inverse.UaConjugatedGradients.Update' \n")
        warning("CtrlVar.ConjugatedGradientsUpdate no longer used")
        CtrlVar.Inverse.UaConjugatedGradients.Update=CtrlVar.ConjugatedGradientsUpdate;

    end

    CtrlVar.Inverse.MinimisationMethod=replace(CtrlVar.Inverse.MinimisationMethod,"Optimization","Optimisation") ; % US -> UK spelling!
    CtrlVar.Inverse.MinimisationMethod="-"+ CtrlVar.Inverse.MinimisationMethod+"-"; 
    CtrlVar.Inverse.MinimisationMethod=replace(CtrlVar.Inverse.MinimisationMethod,"--","-");

% (15 November 2026) "-UaOptimisation-NewtonCG-" was renamed "-UaOptimisation-HessianVectorBased-" (settings in CtrlVar.Inverse.HessianVectorBased,
% previously CtrlVar.Inverse.NewtonCG). The previous name is still accepted.
if CtrlVar.Inverse.MinimisationMethod=="-UaOptimisation-NewtonCG-"
    CtrlVar.Inverse.MinimisationMethod="-UaOptimisation-HessianVectorBased-";
    fprintf("CtrlVarValidityCheck: -UaOptimisation-NewtonCG- has been renamed -UaOptimisation-HessianVectorBased-.\n")
end
if isfield(CtrlVar.Inverse,"NewtonCG") && isstruct(CtrlVar.Inverse.NewtonCG)
    fn=fieldnames(CtrlVar.Inverse.NewtonCG);
    for k=1:numel(fn) ; CtrlVar.Inverse.HessianVectorBased.(fn{k})=CtrlVar.Inverse.NewtonCG.(fn{k}) ; end
end

  
    if ~ismember(CtrlVar.Inverse.MinimisationMethod,CtrlVar.Inverse.MinimisationMethodOptions)

        fprintf("CtrlVar.Inverse.MinimisationMethod=%s\n",CtrlVar.Inverse.MinimisationMethod)
        fprintf("But must be one of these options:\n")
        fprintf(" \t %s\n",CtrlVar.Inverse.MinimisationMethodOptions)
        error("CtrlVarValidityCheck:IncorrectValue","CtrlVar.Inverse.MinimisationMethod does not have a valid value. \n")

    end

    if ~ismember(CtrlVar.Inverse.HessianCalculation,CtrlVar.Inverse.HessianCalculationOptions)

        fprintf("CtrlVar.Inverse.HessianCalculation=%s\n",CtrlVar.Inverse.HessianCalculation)
        fprintf("But must be one of these options:\n")
        fprintf(" \t %s\n",CtrlVar.Inverse.HessianCalculationOptions)
        error("CtrlVarValidityCheck:IncorrectValue","CtrlVar.Inverse.HessianCalculation does not have a valid value. \n")

    end

    switch CtrlVar.Inverse.MinimisationMethod

        %
        %         Ua        Metric aware               Riesz mapping          Cholesky mapping            Box transform      explicit box constraints                                               
        %   Hessian  :           yes                       No                        no                       no               no
        %   Gradient :           yes                       yes                       no                       yes              yes 
        %   
        %   
        %
        %     MATLAB        Metric aware               Riesz mapping          Cholesky mapping            Box transform      box constraints                                               
        %   Hessian  :           no                       No                        No                       No                yes
        %   Gradient :           no                       no                        yes                      yes               yes
        %   
        % Note: When using Cholesky mapping, explicit box constraints are removed. Therefore, to honor box constraints, these should
        % be imposed through the box-transform. 

        case "-UaOptimisation-GradientBased-"
            % Use Riesz-mapped gradient. The Ua conjugate gradient optimizer if provided with the metric-matrix G as an input, and it
            % uses this information to calculate the true directional derivative and all inner products are done with respect to G.
            CtrlVar.Inverse.RieszMapGradient=true;
            CtrlVar.Inverse.CholeskyMappingOfCostFunctionAndGradient=false;
            CtrlVar.Inverse.BoxTransform=true;
        case "-MatlabOptimisation-GradientBased-"
            CtrlVar.Inverse.RieszMapGradient=false;
            % User the Riesz-mapped gradient. But we can NOT feed this gradient directly as described above. The key difference is that
            % the MATLAB Optimisation toolbox does not allow for the metric matrix G to be provided as an input.
            CtrlVar.Inverse.CholeskyMappingOfCostFunctionAndGradient=true;
            CtrlVar.Inverse.BoxTransform=true;
        case "-UaOptimisation-HessianBased-"

            CtrlVar.Inverse.RieszMapGradient=false;                             % Newton system is metric free
            CtrlVar.Inverse.CholeskyMappingOfCostFunctionAndGradient=false;     % Ua HessianBased approach knows about the metric
            CtrlVar.Inverse.BoxTransform=false;                                 % no box transform with Hessian, in fact the Ua Hessian solver can't really deal with box constraints at all... :-(

        case "-UaOptimisation-HessianVectorBased-"

            % (15 November 2026) inexact Newton with Hessian-vector products, see UaOptimisationHessianVectorBased.m. The gradient is not Riesz mapped,
            % the metric G is used as the preconditioner in the CG solution of the Newton system. Box constraints through the box transform.
            CtrlVar.Inverse.RieszMapGradient=false;
            CtrlVar.Inverse.CholeskyMappingOfCostFunctionAndGradient=false;
            % box constraints either imposed explicitly (projected Newton, default) or through the box transform
            if isfield(CtrlVar.Inverse,"HessianVectorBased") && isfield(CtrlVar.Inverse.HessianVectorBased,"Bounds") && CtrlVar.Inverse.HessianVectorBased.Bounds=="-BoxTransform-"
                CtrlVar.Inverse.BoxTransform=true;
            else
                CtrlVar.Inverse.BoxTransform=false;
            end

        case "-MatlabOptimisation-HessianBased-"

            CtrlVar.Inverse.RieszMapGradient=false;                          % It would be wrong to combine Riesz and Cholesky mappings. It would be doing the metric-transform twice
            CtrlVar.Inverse.CholeskyMappingOfCostFunctionAndGradient=false;  % MATLAB fmincon does NOT use/know the metric, but this can only be done if there are no box constraints!
            CtrlVar.Inverse.BoxTransform=false;                              % MATLAB fmincon deals with box constraints.

        otherwise
            error("case not found")
    end


    if  CtrlVar.Inverse.TestDirectAdjoint.isTrue || CtrlVar.Inverse.TestAdjoint.isTrue

    
        CtrlVar.Inverse.RieszMapGradient=false;
        CtrlVar.Inverse.CholeskyMappingOfCostFunctionAndGradient=false;
        fprintf("In this run the gradient and/or the Hessian will be tested against finite-differences.\n")
        fprintf("\tTherefore the Riesz mappting is disabled.\n")
        fprintf("\tSetting: 'CtrlVar.Inverse.RieszMapGradient=false;'\n")
    end


end

%%

if isfield(CtrlVar,'AdaptMeshInterval')

    fprintf(' Note: CtrlVar.AdaptMeshInterval no longer used. Use CtrlVar.AdaptMeshRunStepInterval instead.\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')

end


if isfield(CtrlVar,'RefineCriteria')

    fprintf(' Note: CtrlVar.RefineCriteria no longer used. Use CtrlVar.ExplicitMeshRefinementCriteria instead.\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')

end


if isfield(CtrlVar,'RefineCriteriaWeights')

    fprintf(' Note: CtrlVar.RefineCriteriaWeights no longer used. Use CtrlVar.ExplicitMeshRefinementCriteria instead.\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')

end

if isfield(CtrlVar,'DefineOceanSurfaceAtEachTimeStep')

    fprintf(' Note: CtrlVar.DefineOceanSurfaceAtEachTimeStep no longer used.\n')
    fprintf('       Use CtrlVar.GeometricalVarsDefinedEachTransienRunStepByDefineGeometry instead.\n')
    fprintf('       For example: CtrlVar.GeometricalVarsDefinedEachTransienRunStepByDefineGeometry="S".\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')

end


if isfield(CtrlVar,'InDiagnosticRunsDefineIceGeometryAtEveryRunStep')

    fprintf(' Note: CtrlVar.InDiagnosticRunsDefineIceGeometryAtEveryRunStep no longer used.\n')
    fprintf('       Use CtrlVar.GeometricalVarsDefinedEachDiagnosticRunStepByDefineGeometry instead.\n')
    fprintf('       For example: CtrlVar.GeometricalVarsDefinedEachDiagnosticRunStepByDefineGeometry="sbSB".\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')

end

if isfield(CtrlVar,'ATStimeStepTarget')
    fprintf(' Note: CtrlVar.ATStimeStepTarget no longer used.\n')
    fprintf('       Use CtrlVar.ATSdtMax instead.\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')
end

if isfield(CtrlVar,'UaOutputsDt')
    fprintf(' Note: CtrlVar.UaOutputsDt no longer used.\n')
    fprintf('       Use CtrlVar.DefineOutputsDt instead.\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')
end

if isfield(CtrlVar.Inverse.TestAdjoint,'FiniteDifferenceType')
    fprintf(' Note: CtrlVar.Inverse.TestAdjoint.FiniteDifferenceType no longer used.\n')
    fprintf('       Use CtrlVar.TestAdjointFiniteDifferenceType instead.\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')
end


if isfield(CtrlVar,"InfoLevelAdjoint")
    fprintf(' Note: CtrlVar.InfoLevelAdjoint no longer used.\n')
    fprintf('       Use CtrlVar.InfoLevelInverse instead.\n')
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')
end

if isfield(CtrlVar.Inverse,"MatlabOptimisationParameters")
    fprintf(' Note: CtrlVar.Inverse.MatlabOptimisationParameters no longer used.\n')
    fprintf("       Use \t CtrlVar.Inverse.MatlabOptimisationHessianParameters \n ")
    fprintf("        or \t CtrlVar.Inverse.MatlabOptimisationGradientParameters \n ")
    fprintf("        instead. \n")
    error('Ua:CtrlVarValidityCheck','CtrlVar not valid')
end



if ~isfield(CtrlVar,"StartTime")  || isnan(CtrlVar.StartTime)
    CtrlVar.StartTime=CtrlVar.time;
end

CtrlVar.time=CtrlVar.StartTime ;


if ~isfield(CtrlVar,"EndTime")  || isnan(CtrlVar.EndTime)
    CtrlVar.EndTime=CtrlVar.TotalTime;
end

if isnan(CtrlVar.TotalTime)
    CtrlVar.TotalTime=CtrlVar.EndTime;
end


if CtrlVar.TimeDependentRun
    if isnan(CtrlVar.StartTime)

        fprintf(" The variable  CtrlVar.StartTime needs to be defined. Do this in DefineInitialInputs.m \n")
        error('Ua:CtrlVarValidityCheck','CtrlVar not valid')

    end


    if isnan(CtrlVar.EndTime)

        fprintf(" The variable  CtrlVar.EndTime needs to be defined. Do this in DefineInitialInputs.m \n")
        error('Ua:CtrlVarValidityCheck','CtrlVar not valid')

    end


end



%% Parallel options: Make sure to run off parallel options if there is no pool open

if ( CtrlVar.Parallel.uvAssembly.spmd.isOn ...
        || CtrlVar.Parallel.uvhAssembly.spmd.isOn ...
        ||  CtrlVar.Parallel.Distribute ...
        || CtrlVar.Parallel.uvhAssembly.parfor.isOn ...
        || CtrlVar.Parallel.uvAssembly.parfeval.isOn ...
        || CtrlVar.Parallel.hAssembly.parfor.isOn ...
        || CtrlVar.Parallel.LSFAssembly.parfor.isOn)

    poolobj = gcp('nocreate');  % check if parpool exists, but do not create one if it does not exist already



    if isempty(poolobj)


        fprintf("\n ======= No parallel pool is open. To run %ca using parallel options, a parallel pool must be opened ahead of a call to %ca.\n",218,218)
        fprintf(" ======= Parallel options are turned off.\n")

        CtrlVar.Parallel.uvhAssembly.parfor.isOn=false;
        CtrlVar.Parallel.uvhAssembly.spmd.isOn=false;
        CtrlVar.Parallel.uvhAssembly.spmd.nWorkers=[];

        CtrlVar.Parallel.uvAssembly.spmd.isOn=false;
        CtrlVar.Parallel.uvAssembly.parfeval.isOn=false;

        CtrlVar.Parallel.uvAssembly.spmd.nWorkers=[];

        CtrlVar.Parallel.isTest=false;

        CtrlVar.Parallel.hAssembly.parfor.isOn=false ;
        CtrlVar.Parallel.LSFAssembly.parfor.isOn=0;

        CtrlVar.Parallel.Distribute=false;


    end


end

if isfield(CtrlVar,"LevelSetMethodAutomaticallyDeactivateElementsRunStepInterval")

    fprintf(" The variable CtrlVar.LevelSetMethodAutomaticallyDeactivateElementsRunStepInterval is no longer used")
    fprintf(" This interval is now determined by mesh adapt variables. See: Ua2D_DefaultParameters.m \n ")
    error("CtrlVarValidityCheck:ParameterNoLongerUsed"," The variable CtrlVar.LevelSetMethodAutomaticallyDeactivateElementsRunStepInterval is no longer used")

end

if isfield(CtrlVar,"ThicknessBarrierMassBalanceFeedbackCoeffLin")

    fprintf(" The variable CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffLin had been renamed to CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffLin. \n")
    CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffLin=CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffLin;

end

if isfield(CtrlVar,"ThicknessBarrierMassBalanceFeedbackCoeffQuad")

    fprintf(" The variable CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffQuad had been renamed to CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffQuad. \n")
    CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffQuad=CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffQuad;

end

if isfield(CtrlVar,"ThicknessBarrierMassBalanceFeedbackCoeffCubic")

    fprintf(" The variable CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffCubic had been renamed to CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffCubic. \n")
    CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffCubic=CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffCubic;

end

if CtrlVar.ForwardTimeIntegration=="-uv-h-" && CtrlVar.FlowApproximation=="SSHEET"

    fprintf("-------------> WARNING: The combination: \n")
    fprintf(" CtrlVar.ForwardTimeIntegration=%s \n", CtrlVar.ForwardTimeIntegration)
    fprintf(" CtrlVar.FlowApproximation=%s \n", CtrlVar.FlowApproximation)
    fprintf("\t is not recommended. \n")
    fprintf("Instead solve transient flow in the SSHEET approximaton set: \n ")
    fprintf('CtrlVar.ForwardTimeIntegration=="-uvh-" \n')
    fprintf("This does a fully implicit solve with respect to h and provides uv as well.\n")
    warning("CtrlVarValidityCheck:SSHEET","parameter combination not recommended, see above. \n")

end


if contains(lower(CtrlVar.Inverse.Regularize.Field),'cov')

    fprintf("The cov regularisation has now been disabled. This was not used by anyone, and the Matern optons is much better anyhow. \n ")
    error("CtrlVarValidityCheck:InvalidInputs","cov regularisation no longer suppoerted")

end


% (13 Oct 2026) CtrlVar.LevelSetEvolution is compared case-independently; any spelling of "-prescribed-" is normalised.
if isfield(CtrlVar,'LevelSetEvolution') && strcmpi(CtrlVar.LevelSetEvolution,"-prescribed-")
    CtrlVar.LevelSetEvolution="-prescribed-";
end
% (14 Oct 2026) Predictive activation without a positive ReleaseAlpha can increase the number of non-linear iterations.
if isfield(CtrlVar,'ActiveSet') && isfield(CtrlVar.ActiveSet,'PredictiveActivation') && CtrlVar.ActiveSet.PredictiveActivation && isfield(CtrlVar.ActiveSet,'ReleaseAlpha') && CtrlVar.ActiveSet.ReleaseAlpha<=0
    fprintf(' Note: CtrlVar.ActiveSet.PredictiveActivation=true is best used together with CtrlVar.ActiveSet.ReleaseAlpha>0 (default 1e-3). With ReleaseAlpha=0 it may increase the number of non-linear iterations.\n')
end
% (15 Oct 2026) CtrlVar.uvhMinimisationQuantity and CtrlVar.uvMinimisationQuantity have been removed; the force residual is always used.
for fld=["uvhMinimisationQuantity","uvMinimisationQuantity"]
    if isfield(CtrlVar,fld)
        if string(CtrlVar.(fld))~="Force Residuals"
            fprintf(' Note: CtrlVar.%s is no longer used. The force residual is always used as the merit function in the line search.\n',fld)
        end
        CtrlVar=rmfield(CtrlVar,fld);
    end
end
% (13 Oct 2026) CtrlVar.LevelSetMinIceThickness is no longer used. Downstream of calving fronts the ice thickness is set to CtrlVar.ThickMin.
if isfield(CtrlVar,'LevelSetMinIceThickness')
    fprintf(' Note: CtrlVar.LevelSetMinIceThickness is no longer used, and is ignored. Downstream of calving fronts the ice thickness is set to CtrlVar.ThickMin=%g.\n',CtrlVar.ThickMin)
    CtrlVar=rmfield(CtrlVar,'LevelSetMinIceThickness');
end

% (10 Oct 2026) Automated time stepping based on the time-discretisation error
if ~isfield(CtrlVar,'AdaptiveTimeSteppingMethod')
    CtrlVar.AdaptiveTimeSteppingMethod="iteration-based";
end
if isfield(CtrlVar,'ATSTimeDiscretisationError') && isfield(CtrlVar.ATSTimeDiscretisationError,'Use') && isequal(CtrlVar.ATSTimeDiscretisationError.Use,true) ...
        && string(CtrlVar.AdaptiveTimeSteppingMethod)~="error-estimate"
    CtrlVar.AdaptiveTimeSteppingMethod="error-estimate";
    fprintf(' Note: CtrlVar.ATSTimeDiscretisationError.Use is no longer used. As it was set to true, CtrlVar.AdaptiveTimeSteppingMethod has been set to "error-estimate".\n')
end
if ~ismember(string(CtrlVar.AdaptiveTimeSteppingMethod),["iteration-based","error-estimate"])
    error('CtrlVarValidityCheck:AdaptiveTimeSteppingMethod','Unknown value of CtrlVar.AdaptiveTimeSteppingMethod: %s. Use "iteration-based" or "error-estimate".',string(CtrlVar.AdaptiveTimeSteppingMethod))
end
if string(CtrlVar.AdaptiveTimeSteppingMethod)=="error-estimate"
    if ~(isfield(CtrlVar,'TimeDiscretisationErrorEstimate') && isfield(CtrlVar.TimeDiscretisationErrorEstimate,'Use') && CtrlVar.TimeDiscretisationErrorEstimate.Use)
        CtrlVar.TimeDiscretisationErrorEstimate.Use=true;
        fprintf(' Note: CtrlVar.AdaptiveTimeSteppingMethod="error-estimate" requires the time-discretisation error estimate, and CtrlVar.TimeDiscretisationErrorEstimate.Use has been set to true.\n')
    end
    if abs(CtrlVar.theta-0.5)>1e-10
        fprintf(' Note: The time-discretisation error estimate is only available for theta=0.5. The time step is then based on the number of non-linear iterations only.\n')
    end
end

if isfield(CtrlVar,'MinNumberOfNewlyIntroducedActiveThicknessConstraints')
    warning('Ua:CtrlVarValidityCheck:MinNumberOfNewlyIntroducedActiveThicknessConstraints',...
        'The field CtrlVar.MinNumberOfNewlyIntroducedActiveThicknessConstraints is no longer used (removed 9 Oct 2026). Small updates of the active set are no longer discarded.')
end


%% (7 Dec 2026) basal melt due to frictional heating: so far only in the uvh solver
if isfield(CtrlVar,"BasalFrictionalMelt") && isfield(CtrlVar.BasalFrictionalMelt,"isOn") && CtrlVar.BasalFrictionalMelt.isOn
    if ~contains(CtrlVar.ForwardTimeIntegration,"-uvh-")
        error("CtrlVarValidityCheck:BasalFrictionalMelt","CtrlVar.BasalFrictionalMelt.isOn=true is so far only implemented for CtrlVar.ForwardTimeIntegration=""-uvh-"" (here ""%s""). Without this check the frictional melt would be ignored.",CtrlVar.ForwardTimeIntegration)
    end
    if CtrlVar.BasalFrictionalMelt.LatentHeat<=0 || CtrlVar.BasalFrictionalMelt.StressToPa<=0 || CtrlVar.BasalFrictionalMelt.Fraction<0
        error("CtrlVarValidityCheck:BasalFrictionalMelt","CtrlVar.BasalFrictionalMelt: LatentHeat and StressToPa must be positive, and Fraction non-negative.")
    end
    % (7 Dec 2026) inverse problem: implemented for the inversion for A, B and C with dh/dt data (-nodal-integral- method; the other
    % methods stop in EvaluateJhdotAndDerivatives.m)
end
end
