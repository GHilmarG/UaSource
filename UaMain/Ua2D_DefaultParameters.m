
function CtrlVar=Ua2D_DefaultParameters


%%
% CtrlVar=Ua2D_DefaultParameters
%
%  sets the fields of the CtrlVar to their default values
%
%


%%
%  
%  Most likely when running Ua, only a fairly limited number of the parameters listed below need to be set/changed. 
%  Changing the parameter values from their default values should be done by the user in `DefineInitialUserInput.m'. 
%  That user m-file should be located in a separate run-directory, together with all the other user m-files


%%
CtrlVar.WhoAmI="Ua2D CtrlVar" ; 
%%
CtrlVar.Experiment='UaDefaultRun';

%% Types of run
% 
%

CtrlVar.TimeDependentRun=0 ;  % either [0|1].  
                              % If true (i.e. set to 1) then the run is a forward transient one, if not then velocities based on the current geometry are
                              % calculated. This field is not longer required. Easier and more logical is to set CtrlVar.ForwardTimeIntegration="-uv-" ;
    

CtrlVar.InverseRun=0;         % if true then a surface-to-bed inversion is to be performed.
                              % (in an inverse run the value of CtrlVar.TimeDependentRun is irrelevant)
                              
CtrlVar.Restart=0;            % If true then the run is a restart run. Note that this variable applies to both forward and inverse runs.
                              % For example setting:
                              %       CtrlVar.InverseRun=1; CtrlVar.Restart=1;
                              % results in a restart of an inverse run. (make sure a corresponding restart file does exist, see below.)
                              %
%% Controlling total (model) run time and run steps
%
% The runs stops once either:
% 
%   CtrlVar.TotalNumberOfForwardRunSteps 
% 
% has been reached 
%
% or,  model time is larger than
%
%   CtrlVar.EndTime
%
%
% A "RunStep" is basically one solve of the system.
% 
% In a transient run (CtrlVar.TimeDependentRun=1) this is also the number of time steps and the number of solves for velocity
% and thickness. In a time independent run (CtrlVar.TimeDependentRun=0) this will be the number of velocity solves.
%
% Typically in a transient run where CtrlVar.TimeDependentRun=1, the parameter CtrlVar.TotalNumberOfForwardRunSteps is set to
% some sufficiently large value so the the model can run until the prescribed end time (CtrlVar.EndTime) has been reached.
% However, initially it might be good to set this to some small value to test if the solve can do a few solves ahead of
% submitting a longer run.
%
% In a time-independent run (CtrlVar.TimeDependentRun=0), this is usually set to some small value, for example
% CtrlVar.TotalNumberOfForwardRunSteps=1, as one typically may want to solve for velocities for a given (unchanging)
% geometry.
%
% However, if in a time-independent run, one is, for example, interested in manually changing some other input variables (e.g.
% geometry, A and C) one could then set CtrlVar.TotalNumberOfForwardRunSteps to some larger value.
%

                              
CtrlVar.TotalNumberOfForwardRunSteps=1;   % maximum number of forward run steps.  In a transient run this will be the maximum number of time steps.
                                          % In a non-transient (stationary) run, this will be the maximum number of diagnostic calculations.
                                          % (Typically, the number of forward run steps in a non-transient run will be 1, and the user must make sure to set 
                                          % the value accordingly, i.e.  CtrlVar.TotalNumberOfForwardRunSteps=1;)
                                          % In a restart run, TotalNumberOfForwardRunSteps is the total number of run steps done within that restart run, i.e.
                                          % not the total accumulated number of forward run steps.
                                          
CtrlVar.UseUserDefinedRunStopCriterion=false ;  
                    

%% Further controls over the solution algorithm
%
% Note: The user will generally not need to set these options, and they are set automatically based on whether the run is a
% transient run or not.
% 
%
% In a transient run one can either solve for uvh simultaneously, which is refereed to as a fully implicit approach
%
%   CtrlVar.ForwardTimeIntegration="-uvh-" ;  implies a time-dependent run whereby velocities (uv) and thickness (h) are
%                                             solved for simultaneously. This is the most common approach and the recommended
%                                             option for a transient simulations. Here the momentum and the mass conservation
%                                             equations are solved in a single solution step. This is sometimes referred to
%                                             as a fully-implicit approach, or as a monolithic scheme.
%
%   CtrlVar.ForwardTimeIntegration="-uv-" ;   implies that only the velocities are solved for. i.e. here only the
%                                             momentum="-uv-" equations are solved. This is in principle not a transient
%                                             solution as the thickness is not evolved. However, the user might be interested
%                                             in changing some other fields at each runstep, and the user might think of this
%                                             as a transient run.
%
%
%  These two above options, i.e. "-uvh-"  and "-uv-" are the only options that are recommended for general use. There are
%  some other options that have been implemented, but they are not recommended.
%
%  CtrlVar.ForwardTimeIntegration="-uv-h-" ;  implies that only the velocities (uv) and the ice thickness (h) are solved for
%                                             in a staggered manner, whereby the velocities are solved for a given thickness,
%                                             and then the thickness is evolved forward in time. Here the momentum and the
%                                             mass conservation equations are solved in separate solution steep. This is
%                                             often referred to as a semi-implicit approach, or as a staggered scheme and
%                                             also as a partitioned scheme. This is not a recommended approach as
%                                             (unsurprisingly) this is a slower and less robust solution algorithm.
%
%                                             More information about the semi-implicit "-uv-h-" is provided in the m-file:
%                                             uvhSemiImplicit.m
%
% 
%  By default these variables are set internally as follows;
% 
% if CtrlVar.ForwardTimeIntegration=="" 
%     if  CtrlVar.TimeDependentRun
%         CtrlVar.ForwardTimeIntegration="-uvh-";
%     else
%         CtrlVar.ForwardTimeIntegration="-uv-";
%     end
%  end
% 
%  
%%

CtrlVar.ForwardTimeIntegration="" ; % "-uvh-" , "-uv-h-" , "-uv-" , "-h-" ; 
CtrlVar.MustBe.ForwardTimeIntegration=["-uvh-","-uv-h-","-uv-","-h-","-phi-",""] ; % "-uvh-" , "-uv-h-" , "-uv-" , "-h-" ; 



%% Ice flow approximation
CtrlVar.FlowApproximation="SSTREAM" ;  % any of ['SSTREAM'|'SSHEET'|'Hybrid']  
                                       % Note, both SSTREAM and SSHEET are implemented.
                                       % But Hybrid is still in development and should not be used for the time being.
CtrlVar.MustBe.FlowApproximation=["SSTREAM","SSHEET","Hybrid","SSTREAM-rho","uvhPrescribed"] ;  
%% Slope of vertical axis of the coordinate system with respect to gravity

CtrlVar.alpha=0 ; 

%% Sliding law
%
% Several sliding laws can be defined. These include *Weertman* (power-law relationship
% between basal drag and velocity, i.e. u=C tau^m ) and *Coulomb* friction (basal drag equal a constant times
% effective pressure, i.e. tau = mu N).  When using Coulomb friction define mu in
% DefineSlipperiness.m instead of C.
%
% The other sliding laws are all just different ways of combining Weertman and Coulomb.
%
% If the drag calculated using Weertman law is TauW and that calculated using Coulomb law
% is TauC, while Tau is the drag used, then
%
% *Tsai:*   Tau=min(TauC,TauW)
%
% *Cornford:*  1/Tau^m = 1/TauC^m + 1/TauW^m
%
% *Umbi:*  1/Tau = 1/TauC + 1/TauW
%
% *Joughin:*  Tau = TauW (U/(U+V0))^(1/m), with a threshold speed V0
%
% The *Budd* sliding law is a simple extension of the Weertman sliding law where:
%
% u = C tau^m/N^q
%
% The effective pressure is currently only calculated using a 'zeroth-order' hydrology
% model, where N=rho g (h-h_f) where h_f is the flotation thickness. 
%
% Names and aliases (26 Oct 2026; defined in SlidingLawCode.m, which this list must match):
%   "Weertman" ("-W-"), "Budd" ("-B-", "W-N0"), "Coulomb" ("-C-"), "Tsai" ("minCW-N0"), "Cornford" ("rpCW-N0"), "Umbi" ("rCW-N0"),
%   "Joughin" ("rCW-v0"). The former aliases "W", "B" and "C" are no longer accepted.
CtrlVar.SlidingLaw="Weertman" ;
CtrlVar.MustBe.SlidingLaw=["Weertman","-W-","Budd","-B-","W-N0","Coulomb","-C-","Tsai","minCW-N0","Cornford","rpCW-N0","Umbi","rCW-N0","Joughin","rCW-v0"]  ;
%% Boundary conditions
CtrlVar.UpdateBoundaryConditionsAtEachTimeStep=0;  % if true, `DefineBoundaryConditions.m' is called at the beginning of each time step to update the boundary conditions.
% otherwise boundary conditions are only updated at the beginning of the run (also at the beginning or a restart run).
% Note that whenever the finite-element mesh is modified (for example during mesh refinement),
% the boundary conditions are updated through a call to DefineBoundaryConditions.m

CtrlVar.BCsRowSubsetSelection=false;  % Checks if the boundary conditions (as defined by the user) contain some redundancy, and if so, eliminates it.
                                      % Internally, the boundary conditions are represented as a constraint matrix 
                                      %
                                      % Aeq x = b
                                      %
                                      % The matrix Aeq should have full row rank. It is really up to the user to make sure the BCs are in this sense consistent.
                                      % However, it can be a bit tricky to ensure that this is the case for complicated BCs involving multiple links/ties etc.
                                      % 
                                      % By setting
                                      %
                                      % CtrlVar.BCsRowSubsetSelection=true; 
                                      %
                                      % Aeq will be modified using a row-subset selection algorithm. This does involve a qr decomposition of Aeq, but since Aeq is
                                      % usually quite small, (few rows) this is fast. However, the best approach is for the user to make sure that this is not required.  
                                      %
                                      %
                                      %

CtrlVar.BCsWeights=1;     % test parameter, do not change
CtrlVar.LinFEbasis=false;  % test parameter, do not change
%

%% Ensuring flotation 
%
% Where the ice is afloat the upper and lower surfaces (s and b), the ocean surface (S) and bedrock (B) and ice density (rho) and
% ocean density (rhow) become interlinked.
%
% Generally, s and b are always calculated from h, B and S given rho and rhow. This is done internally at various different
% stages. Note that s and b, as returned by the user in DefineGeometry.m, will be recalculated to ensure flotation, while ensuring
% that the ice thickness, h, is not affected.
%
% 
% It is possible to change the default behavior and calculate h and b from s, B and S.
CtrlVar.Calculate.Geometry="bs-FROM-hBS" ; % {"bs-FROM-hBS" ; "bh-FROM-sBS" }




%% Manually updating geometry in the course of a run.
% By default DefineGeometry is only called at the beginning of a run, and after
% any mesh modifications such as re-meshing. 
%
% However, it is possible to force additional `manual' updates to geometry
% in a forward run. A `manual' update is simply a call to DefineGeometry.m where the 
% geometry is then defined by the user.
%
% The geometrical variables are: s, b, B and S.
%
% To specify which geometrical variables should be updated/modified set the following
% stings accordingly: 
%
CtrlVar.GeometricalVarsDefinedEachDiagnosticRunStepByDefineGeometry="";  
CtrlVar.GeometricalVarsDefinedEachTransienRunStepByDefineGeometry="";
%
% Possible values for these stings are any combinations of  "-s-b-S-B-rho-rhow-g-".  
%
% Examples: 
%
%   CtrlVar.GeometricalVarsDefinedEachTransienRunStepByDefineGeometry="-S-";
%
%  forces an update of the ocean surface, S, within each time step. This could, for example, be used to specify a time varying ocean surface
%  elevation due to tides. Hence, DefineGeometry will be called at each transient with FieldsToBeDefined='S'
%
%   CtrlVar.GeometricalVarsDefinedEachDiagnosticRunStepByDefineGeometry="-s-b-S-B-rho-rhow-g-";  
%
% forces all geometrical variables, i.e. upper ice surface (s), lower ice surface (b), ocean surface (S), and bedrock (B) to be defined in each
% diagnostic run step through a call to DefineGeometry with FieldsToBeDefined='-s-b-S-B-rho-rhow-g-'
%
% The default option is not to modify any geometrical variables manually within a run step. 
%
%%
CtrlVar.TestForRealValues=1;

CtrlVar.IgnoreComplexPart=1;  % it is possible that when solving an asymmetrical system,
                              % numerical errors cause the solution to no longer be real.
                              % In that case, set to true to simply ignore complex part.
%% Element type
%
% The options are: linear, quadratic, or cubic Lagrangian triangle elements
CtrlVar.TriNodes=3 ;  % Possible values are 3, 6, 10 node (linear/quadratic/cubic)
CtrlVar.MustBe.TriNodes=[3,6,10] ;  % Possible values are 3, 6, 10 node (linear/quadratic/cubic)
%% Control on transient runs
% Once either the number of time steps or total time modeled reaches prescribed values
% the run stops.
%
% Either prescribe  (old approach):
%
%   CtrlVar.time     
%   CtlrVar.TotalTime
%
% or (new and recommended):
%
%   CtrlVar.StartTime
%   CtrlVar.EndTime
%
%
% If CtrlVar.StartTime and CtrlVar.EndTime are specified, then
% CtrlVar.time=CtrlVar.StartTime at the beginning of the run, and
% CtrlVar.TotalTime=CtrlVar.EndTime
%

CtrlVar.StartTime=nan;
CtrlVar.EndTime=nan;


CtrlVar.time=nan;               % this is how, in older versions of Ua, the start time was set. Now this value is set internally as based on other inputs.
CtrlVar.TotalTime=nan;          % maximum model time

CtrlVar.dt=1;                    % time step (usually overwritten by user by defining dt in the DefineInitialUserInputFile
CtrlVar.dtmin=1e-12;             % for numerical reasons the time step should always be larger than some very small value

CtrlVar.InitialDiagnosticStep=0; % Start a transient run with an initial diagnostic step, even if the step is a restart step.
                                 % Irrespective of the value of this variable, an initial diagnostic step is always performed at the beginning of a transient run if it is not a restart run.
                                 % An initial diagnostic step is therefore done at the beginning of a transient run if:
                                 % 1) so demanded by the user, i.e. if the user sets CtrlVar.InitialDiagnosticStep=1, and
                                 % 2) at always at the start of an implicit uvh transient run which is not a
                                 %    restart run.
                                 % However, unless demanded by the user, no initial diagnostic step is done at the beginning of a transient restart run.

CtrlVar.InitialDiagnosticStepAfterRemeshing=0 ; % Forces a diagnostic calculation after re-meshing.
                                                % Note: a diagnostic calculation is always done after global re-meshing
                                                % irrespective of the value of this parameter. However, after local re-meshing,
                                                % and provided CtrlVar. LocalAdaptMeshSmoothingIterations=0, a diagnostic calculation is
                                                % not performed unless this parameter is set to true.
%% Restart option
CtrlVar.Restart=0;                       % either 0/false or 1/true.  Set to 1 for a restart run. (This also work for inverse runs. See below.)
CtrlVar.WriteRestartFile=1;              % if true, a restart file is written
CtrlVar.WriteRestartFileInterval=100;    % restart file written at this time-step interval  (note, these are run steps, not model time)
CtrlVar.ResetTime=0 ;                    % set to 1 to reset (model) time at start of restart run
CtrlVar.RestartTime=NaN;                 % if ResetTime is true, then this is the model time at the start of the restart run
CtrlVar.ResetTimeStep=0;                 % true if time step should be reset to the dt value given in the Ua2D_InitialUserInputFile
CtrlVar.ResetRunStepNumber=0;            % if true, RunStepNumber is set to zero at the beginning of a restart run. 
CtrlVar.NameOfRestartFiletoRead='Ua2D_Restartfile.mat';
CtrlVar.NameOfRestartFiletoWrite='Ua2D_Restartfile.mat';

%%
CtrlVar.SaveAdaptMeshFileName=[];          % file name for saving adapt mesh. If left empty, no file is written

%% Plotting
%
% Most plotting is typically done by the user using his/her own version of the m-file 
%
%   DefineOutputs.m
%
% or in a separate post-processing step.
%
% However, some basic plots can be generated directly from within Ua.
%

CtrlVar.doplots=1;          % if true then plotting during runs by Ua are allowed, set to 0 to suppress all plots
CtrlVar.PlotXYscale=1000;     % used to scale x and y axis of some of the figures, only used for plotting purposes
CtrlVar.PlotWaitBar=1;      % a waitbar is plotted
CtrlVar.doAdaptMeshPlots=1; % if true and if CtrlVar.doplots true also, then do some extra plotting related to adapt meshing
CtrlVar.PlotOceanLakeNodes=0;        % Shows which nodes are considered a part of the `ocean' and which are within `lakes' that have no connection the ocean
CtrlVar.PlotMeltNodes=0;

                           % (if spatial units are in meters, setting this to 1000 produces xy axis with the units km)
CtrlVar.PlotsXaxisLabel="x" ; 
CtrlVar.PlotsYaxisLabel="y" ; %
CtrlVar.MinSpeedWhenPlottingVelArrows=0;    % when plotting vel arrows with smaller speed are scaled so that their speed its
                                            % equal to this value  (setting this to a large value makes all arrows
                                            % equally long)

CtrlVar.BoundaryConditionsFixedNodeArrowScale=1;  % Determines the size of arrows indicating boundary conditions when plotting boundary conditions. 
                                                  % The arrows are automatically scaled with respect to mesh size, but if they are
                                                  % too small or too large this parameter can be used to affect their size. 
                                                 
                                                  
CtrlVar.PlotSUPGparameter=0;                                                   
CtrlVar.PlotPosition=[100 100 1000 1000];
CtrlVar.Plot.Units.xDistance="m" ; 
CtrlVar.Plot.Units.yDistance="m" ; 
CtrlVar.Plot.Units.zDistance="m" ; 
CtrlVar.Plot.Units.Time="yr" ; 
CtrlVar.Plot.Units.Stress="kPa" ; 

%% Plotting mesh
% The mesh can be plotted within Ua by setting CtrlVar.PlotMesh=1, or by calling 
% either PlotFEmesh or PlotMuaMesh (see help PlotFEmesh)
CtrlVar.PlotMesh=0;        % If true then FE mesh is shown every time a new mesh is generated
CtrlVar.WhenPlottingMesh_PlotMeshBoundaryCoordinatesToo=0; 
CtrlVar.PlotBCs=0;         % If true then boundary conditions are shown at the beginning of the run
CtrlVar.PlotNodes=0;       % If true then nodes are plotted when FE mesh is shown
CtrlVar.PlotLabels=0 ;     % If true elements and nodes are labeled with their respective numbers
CtrlVar.LabelNodes=0;      % Nodal labels are plotted
CtrlVar.LabelElements=0;   % Element labels are plotted
CtrlVar.PlotNodesSymbol='o';
CtrlVar.PlotNodesSymbolSize=3;
CtrlVar.MeshColor='k'; CtrlVar.NodeColor='k';


%% Numerical variables related to transient runs
% In general there should be no need to ever change these values except for test purposes
%
% Transient runs can be done either (fully) implicitly, or semi-implicitly
% In a (fully) implicit approach, the time-integration is done implicitly with respect to both velocities and thickness.
% In a semi-implicit approach, the time-integration is done implicitly with respect to thickness, and explicitly with respect to velocities.
%
% There are currently two fully-implicit time-stepping methods implemented: The 'theta' and the 'supg' methods.
%
% The 'theta' method uses a weighted sum of the values at the beginning and the end of a time step.
% The weighting is controlled by CtrlVar.theta and depending on the value of theta different types of
% approximations are obtained: 0,1/2,1 gives forward Euler, Lax-Wendroff and backwards Euler, respectively.
% The 'supg' method is a Streamline-Upwind Petrov-Galerkin method. The supg-method uses the same
% weighting as the 'theta' method, but the test function for the mass-conservation equation is different.
%
% The default time-stepping method is: Fully implicit Streamline-Upwind Petrov-Galerkin with theta=0.5 (Lax Wendroff).
%
%

CtrlVar.uvhImplicitTimeSteppingMethod="SUPG"; % 
CtrlVar.uvhSemiImplicitTimeSteppingMethod="SUPG"; % 'Galerkin'|'supg'

CtrlVar.MustBe.uvhImplicitTimeSteppingMethod="SUPG"; % 'theta'|'supg' actually at the moment I've disabled the theta method...
CtrlVar.MustBe.uvhSemiImplicitTimeSteppingMethod=["TG3","Galerkin","SUPG"] ;   


CtrlVar.SUPG.beta0=1 ; % parameter related to the SUPG method.
CtrlVar.theta=0.5;    % theta=0 is forward Euler, theta=1 is backward Euler, theta=1/2 is Lax-Wendroff and is most accurate
% Note: An additional time-stepping method is the Third-Order Taylor-Galerkin (TG3) method.
% It has not been fully tested but seems to work very well for fully implicit transient calculation.
% This option that can be obtained by setting:
% CtrlVar.TG3=1 ;  CtrlVar.Test1=1;  CtrlVar.Test0=0;   CtrlVar.theta=0.5;  
% and using the fully-implicit time-stepping option (CtrlVar.Implicituvh=1)); 




CtrlVar.TG3=0 ; % if true, the prognostic steps uses a third-order Taylor-Galerkin method
                % currently only implemented for periodic boundary conditions                         
           
  
%% Explicit estimation 
%
% In a transient run u, v and h can estimated explicitly ahead of an implicit uvh
% calculation.  If the explicit estimate is a good starting point, then the number of
% non-linear uvh iterations is reduced. One can either use second-order Adams-Bashforth
% method for a variable time step, or calculate dh/dt explicitly from flux convergence and
% then set h1=h0+dt dh/dt.   Generally both method work fine and the Adams-Bashforth
% method used to be the default approach. However, experience has shown that occasionally
% the Adams-Bashforth extrapolation appears to give rise to a bad starting points for the
% uvh NR iteration with a loss of convergence. The "-dhdt-" option is arguably better in
% the sense that one calculates dh/dt directly from the velocity field, rather than using
% an estimate of dh/dt from the two previous solutions.
CtrlVar.ExplicitEstimationMethod="-Adams-Bashforth-thickness-only-" ; % ["-Adams-Bashforth-","-Adams-Bashforth-thickness-only-","-dhdt-","-no extrapolation-"] ;
                                                                          % (12 Oct 2026) default changed from "-Adams-Bashforth-" to "-Adams-Bashforth-thickness-only-":
                                                                          % the thickness is extrapolated, the velocities start from their values at the start of the time step.
                                                                          % In tests this reduced the number of non-linear iterations by 12-23% at the same time steps.

% (10 Oct 2026) Estimate of the local time-discretisation error of the ice thickness in each time step, see TimeDiscretisationErrorEstimate.m.
% If used, F.hTimeDiscretisationErrorEstimate holds the estimate (a nodal field, in m), and norms are stored as time series in RunInfo.Forward.
% atol and rtol are only used in the scaled norm (rms of e./(atol+rtol*|h|)). Only available for theta=0.5.
CtrlVar.TimeDiscretisationErrorEstimate.Use=false;
CtrlVar.TimeDiscretisationErrorEstimate.atol=1;        % m
CtrlVar.TimeDiscretisationErrorEstimate.rtol=1e-3;
CtrlVar.TimeDiscretisationErrorEstimate.InfoLevel=1;   % if >=1, one line with the estimate is printed in each time step
CtrlVar.TimeDiscretisationErrorEstimate.MaskBand="switched";   % ["switched","active"]: the estimate is not used next to nodes whose constraint state
                                                                % changed within the last three time steps ("switched"), or next to all active nodes ("active")
CtrlVar.TimeDiscretisationErrorEstimate.Accumulate=false;                  % if true, the estimate is also accumulated over time steps in F.hTimeDiscretisationErrorAccumulated
CtrlVar.TimeDiscretisationErrorEstimate.ResetAccumulatedAtRestart=false;   % if true, the accumulated estimate is reset at a restart (otherwise it is continued)
CtrlVar.MustBe.ExplicitEstimationMethod=["-Adams-Bashforth-","-Adams-Bashforth-thickness-only-","-dhdt-","-no extrapolation-"] ;

%% Numerical Regularization Parameters  (note: these are not related to inverse modeling regularization)
% Note: Some of those parameters have physical dimensions and these values may have to be
%       adjusted to the specific situation. 
CtrlVar.SpeedZero=1e-4;     % needs to be larger than 0 but should also be much smaller than any velocities of interest.
CtrlVar.EpsZero=1e-10;      % needs to be larger than 0 but should also be much smaller than any effective strain rates of interest.

CtrlVar.etaZero=10; %  Minimum value for the effective viscosity  
%                      For Glens flow law the effective viscosity is 0.5 A^(-1/n) e^((1-n)/n)
%                      where e is the effective strain rate.  The effective
%                      strain rate on glaciers is usually around 10^(-4) to
%                      10^(-2) 1/yr.  A save lower estimate for the effective viscosity would then be
%                      taking A for temperate ice and strain rates of 1 (1/yr).
%                      giving:
%                      n=3 ; eps=1 ; 0.5*AGlenVersusTemp(0)^(-1/n) *181 eps^((1-n)/n) =181
%                      So setting etaZero=10 kPa/yr would not affect the effective viscosity
%                      in all realistic cases.  However, this might
%                      sometimes need to me adjusted. Before May-2023 the
%                      default value was etaZero=0, ie no lower limit on
%                      the effective viscosity, but this did occasionally
%                      cause numerical convergence issues.
%
%                      Whatever value for etaZero is selected, the value should be small compared to 
%                      the smallest eta values based on direct use of Glen's flow law. 
%                      This can be tested by calculating the effective
%                      viscosity values and plotting a histogram and making
%                      and inspecting the distribution and how it is
%                      affected by the value of etaZero, e.g.
%
%   etaInt=calcStrainRatesEtaInt(CtrlVar,MUA,F.ub,F.vb,F.AGlen,F.n); figure ; histogram((log10(etaInt(:))),Normalization="probability") ; hold on ; xline(log10(CtrlVar.etaZero),'r',LineWidth=2)
%   
%

CtrlVar.Czero=0 ;           % must be much smaller than C. 
CtrlVar.Nzero=1e-20    ;    % lower value for effective pressure 

%% Constraints on viscosity and slipperiness
% These constraints are always enforced, but only really of any importance when inverting for A and/or C.
% (Using SIA or the hybrid approximation Cmin MUST be set to 0, or at least to a value much less than Czero!)
%
switch lower(CtrlVar.FlowApproximation)
    case 'sstream'
        CtrlVar.Cmin=1e-20;       
    otherwise
        CtrlVar.Cmin=0; 
end
CtrlVar.Cmax=1e50;
CtrlVar.AGlenmin=1e-20;
CtrlVar.AGlenmax=1e20;

% New fields to make the clipping to min AGlen and min C smooth

CtrlVar.CminWidthRelative     = 1e-10 ;
CtrlVar.AGlenminWidthRelative = 1e-10 ;
%% Non-linear iteration-loop parameters
% The non-linear system is considered solved once the residuals are smaller than 
%
%   CtlrVar.NLtol
%
% and the normalized chances in u,h and \lambda smaller than du, dh and dl.
%
% The most (arguably even the only) important number is NLtol.
% NLtol is a tolerance on the norm of the solution residuals, i.e. the resulting residuals once the solution is
% plugged back into the equation. So NLtol should ALWAYS be set to a small value (for example <1e-10)
%
% The CtrlVar.du/dh/dl are tolerances for the chance in u,h, and \lambda, respectively, between subsequent non-linear iteration steps.
% Although one would expect these to go to zero with increasing iteration number, these are not very reliable
% estimates of the actual error.  Generally set du and dh to not too large value, but do not focus too much on those numbers
% (The error in solving the boundary conditions is always checked internally.)
%
% Note: there is no need to put any constrains on the Lagrange variables used to
% enforce the BCs because 1) the BCs are currently always linear, and 2) it is
% always checked internally that the BCs have been solved correctly. In fact, it
% can be a bad idea to enforce a limit on this change because sometimes the
% change in lambda between non-linear iteration steps is just a direct response
% to how the primary variables (u,v,h) change.  The norm of these changes can
% then be large despite the BCs being exactly fulfilled.)
%


%% uvh Solver and Convergence criteria
% The default uvh solver approach is to use Newton iteration. As there is no natural cost function of the uvh problem, this
% is not a minimization problem, but a root-finding problem. This option is selected by setting
%
%   CtrlVar.uvhSolver="Root-Finding Newton";  
%
% It is also possible to reformulate the problem as a Gauss-Newton problem, whereby the residuals are minimized in at
% least-squares sense. This is a proper minimisation problem with a natural cost function. This second option can be selected
% by setting
%
%   CtrlVar.uvhSolver="uvh_GaussNewton_fsolve";
%
% This minimisation problem is then solved using functions from the MATLAB minimisation toolbox. For some reason (We have
% some ideas as to why this is) this approach is much slower, and therefore should not be used. 
%

CtrlVar.uvhSolver="Root-Finding Newton";  %  {"Root-Finding Newton","uvh_GaussNewton_fsolve"}


% The non-linear uvh loop (and the outer uv-h iteration) is considered to have converged if (see uvhResidualsCriteria.m):
%
%  1) the force residual (rForce) is below:
CtrlVar.uvhDesiredForceTolerance=1e-15;
% (1 Nov 2026) The uvh convergence criteria depend on rForce only. The previous fields CtrlVar.uvhDesiredWorkAndForceTolerances,
% CtrlVar.uvhDesiredWorkOrForceTolerances, CtrlVar.uvhAcceptableWorkAndForceTolerances and CtrlVar.uvhAcceptableWorkOrForceTolerances are
% no longer used (if set, their force entries are taken over, with a warning, see CtrlVarValidityCheck.m).

% 2) If the iteration stagnates, or the step length in the backtracking becomes smaller than
CtrlVar.uvhExitBackTrackingStepLength=1e-3;
% while at the same time rForce is below:
CtrlVar.uvhAcceptableForceTolerance=1e-6;

% 3) If the uvh iteration has stalled (stagnation, failed backtracking or too many iterations) with rForce above the desired force
% tolerance, but below this value, then the time step is not reduced. If thickness constraints are used, the active set is
% updated and the iteration is continued from the current iterate with the same time step. The time step is reduced only if
% the residual is above this value, or if the active set can not be changed.
CtrlVar.uvhStalledForceTolerance=1e-6;


% (1 Nov 2026) The convergence criteria of the uv solve depend on rForce only (the previous fields CtrlVar.uv*WorkAndForceTolerances
% and CtrlVar.uv*WorkOrForceTolerances are no longer used, see CtrlVarValidityCheck.m). The acceptable tolerance is used after a very short
% backtracking step, failed backtracking or stagnation, as in the uvh solver:
CtrlVar.uvDesiredForceTolerance=1e-15;
CtrlVar.uvExitBackTrackingStepLength=1e-10;
CtrlVar.uvAcceptableForceTolerance=1e-15;   % (kept strict, unlike uvh: uv solves are also used in inverse runs, where the adjoint requires a converged forward solution)

% (1 Nov 2026) The convergence criteria of the h solve depend on rForce only (previously also on rWork; the previous fields
% CtrlVar.h*WorkAndForceTolerances and CtrlVar.h*WorkOrForceTolerances are no longer used, see CtrlVarValidityCheck.m):
CtrlVar.hDesiredForceTolerance=1e-10;
CtrlVar.hExitBackTrackingStepLength=1e-4;
CtrlVar.hAcceptableForceTolerance=1e-6;
CtrlVar.hSolverMaxIterations=50;

% (8 Oct 2026) The convergence of the outer iteration of the semi-implicit -uv-h- solver (CtrlVar.ForwardTimeIntegration="-uv-h-")
% is judged using the same cost function and the same tolerances as for the implicit -uvh- solver, ie
% CtrlVar.uvhDesiredForceTolerance (see uvhResidualsCriteria.m).
% The previous parameter CtrlVar.uv2h.uvTolerance is no longer used.

CtrlVar.uv2h.MaxIterations=15;
CtrlVar.uv2h.DivergenceFactor=1e3;   % (31 Oct 2026) the uv-h outer iteration is stopped as diverged if its residual grows by more than this factor above its smallest value (uvhSemiImplicit.m) % The maximum number of (outer) iterations in the semi-implicit -uv-h- solver
                               % The  -uv-h- solver solves for uv and h repeatedly. The iterations required for the uv solve and the h solver are referred
                               % to as "inner" iterations, and the repeated solve of uv and h as the outer iteration. 

CtrlVar.LevelSetSolverMaxIterations=100;
% (1 Nov 2026) The convergence criteria of the level-set solve depend on rForce only (previously also on rWork; the previous
% fields CtrlVar.LSF*WorkAndForceTolerances and CtrlVar.LSF*WorkOrForceTolerances are no longer used, see CtrlVarValidityCheck.m):
CtrlVar.LSFDesiredForceTolerance=1e-12;     % (1 Nov 2026) desired tolerance in the normal case (rForce after one Newton iteration is about 1e-13)
CtrlVar.LSFExitBackTrackingStepLength=1e-3;
CtrlVar.LSFAcceptableForceTolerance=1e-10;  % (1 Nov 2026) acceptable tolerance with poor progress (as in the uvh solver)



% (15 Oct 2026) CtrlVar.uvhMinimisationQuantity and CtrlVar.uvMinimisationQuantity have been removed. The uv and uvh solvers always use the force
% residual as the merit function in the line search (NewtonLineSearch.m). The work residual is still calculated and used in the convergence criteria.
%% Line search of the uv and uvh Newton-Raphson solvers (NewtonLineSearch.m, 15 Oct 2026)
CtrlVar.NewtonLineSearch.Method="rLineminUa3";         % line search of the uv and uvh Newton-Raphson solvers: "rLineminUa3" (logic of the previous rLineminUa2.m,
                                                    % without unnecessary evaluations of the residual), "NewtonLineSearch" (backtracking with the Armijo condition, see
                                                    % NewtonLineSearch.m; the following parameters apply to this method only), or "rLineminUa2" (previous implementation).
CtrlVar.NewtonLineSearch.ArmijoParameter=0.25;      % a step gamma is accepted if r(gamma) <= r(0)+ArmijoParameter*gamma*slope(0) (Armijo condition).
                                                    % With slope(0)=-2 r(0), 0.25 requires the full step to halve r. (1e-4 resulted in more iterations.)
CtrlVar.NewtonLineSearch.GammaMin=1e-3;             % smallest step length tried
CtrlVar.NewtonLineSearch.MaxBacktrackingSteps=15;   % maximum number of backtracking steps
CtrlVar.NewtonLineSearch.Extrapolation=false;       % if true, step lengths larger than one are tried if the full Newton step gives a large reduction
CtrlVar.NewtonLineSearch.MaxExtrapolationSteps=3;   % maximum number of extrapolation steps
CtrlVar.NewtonLineSearch.ExtrapolationFactor=2;     % factor by which the step length is increased in each extrapolation step
CtrlVar.NewtonLineSearch.RefinementSteps=2;         % after backtracking, at most this number of refinement steps (minimum of a parabola) are done, 0 for none
CtrlVar.NewtonLineSearch.RefinementRatio=0.5;       % a further refinement step is only done if the previous one reduced r at least by this factor
CtrlVar.hMinimisationQuantity="Force Residuals";     % used in SSHEET/SIA when solving implicitly for h
CtrlVar.LSFMinimisationQuantity="Force Residuals";     


% CtrlVar.uvhResidualNormalisation="lumped";  % The uvh residuals can be normalized together as a one vector ("lumped"), 
                                            % or individually as blocks ("blockwise") whereby the u, v and h residuals 
                                            % all have their own normalization. 


CtrlVar.uvhResidualNormalisation="blockwise";   % the new blockwise uvh-residual calculation
CtrlVar.uvhResidualRoundOffFloorFactor=1;       % (8 Oct 2026) Factor c in the estimate of the round-off floor of rForce, see
                                                % uvhResidualRoundOffFloor.m. The force tolerances are replaced by max(tolerance,floor),
                                                % because for small time steps the floor (which grows as 1/dt^2) can exceed the tolerance.
CtrlVar.uvhResidualNormalisationTauFloor=0.01;  % (8 Oct 2026) Floor, in units of stress (kPa), on the normalisation of the uv residuals
                                                % when CtrlVar.uvhResidualNormalisation="blockwise". The uv reference scale is
                                                % max(actual, tauFloor*sqrt(2)*||M*1||), where M is the mass matrix, so that it does not
                                                % vanish for h=0 and/or zero surface slope. Should be small compared to typical stresses.
                                                % This number may need to be changed if one is using different physical units, however this only kicks in if thickness is
                                                % very small, or zero, so it is unlikely that this number is otherwise of any importance. 

CtrlVar.MustBe.hMinimisationQuantity=["Force Residuals","Work Residuals"]; 
CtrlVar.MustBe.LSFMinimisationQuantity=["Force Residuals","Work Residuals"]; 
CtrlVar.MustBe.uvhResidualNormalisation=["lumped","blockwise"]; 

CtrlVar.uvh.SUPG.tau="taus" ; % {'tau1','tau2','taus','taut'}  
CtrlVar.Tracer.SUPG.tau="taus";

CtrlVar.uvh.SUPG.tauMultiplier=1 ; 
CtrlVar.Tracer.SUPG.tauMultiplier=1 ; 

% Options related to the Gauss-Newton formulation:
CtrlVar.uvhFsolve.CheckGradients=false;
CtrlVar.uvhFsolve.Display="iter";

CtrlVar.uvhFsolve.MaxIterations=150;
CtrlVar.uvhFsolve.StepTolerance=1e-12 ;
CtrlVar.uvhFsolve.OptimalityTolerance=1e-20;          % fsolve's first-order optimality is absolute and depends on the scaling of J, so it is not used as the main stopping criterion
CtrlVar.uvhFsolve.ForceTolerance=1e-8;                % [] : set to CtrlVar.uvhDesiredForceTolerance. Convergence if norm(f)^2 is below this value
%%  Newton-Raphson, modified Newton-Raphson, Picard Iteration
%
% When solving the non-linear system (forward model) the recommended option is is
% to use the full Newton-Raphson method
%
% One can also use the modified Newton-Raphson or the Picard iteration.
%
% Modified Newton-Raphson only evaluates the left-hand side (the stiffness
% matrix) if certain criteria are fulfilled. This will reduced time spend with
% matrix assembly but also reduced the rate of convergence. Depending on the
% problem using the modified NR method may, or may not, lead to an overall
% reduction in computational time.
%
% When using the modified Newton-Raphson method, there are two criteria that
% determine if the left-hand side is updated or not: 1) interval and 2)
% (residual) reduction criteria. The interval criteria determines the number of
% iterations between updates. (The matrix is always updated at the beginning of
% the non-linear iteration.) The reduction criteria forces re-assembly if the
% reduction in last iteration was not greater than a given fraction.
%
% Note:Most of the following parameters related to the NR iteration do, in general,
% not to be modified and the default values should in most situation be OK.
CtrlVar.ModifiedNRuvIntervalCriterion=1;  % interval between matrix updates, always a positive integer number.
CtrlVar.ModifiedNRuvReductionCriterion=0.5; % fractional reduction forcing an update
% (15 Oct 2026) Reuse of the Jacobian (modified Newton) in the uvh solver. Unlike the classical modified Newton method, the Jacobian and its
% decomposition are only reused in the final iterations of a solve, once the previous step was a full Newton step that reduced the residual by
% at least the factor ModifiedNRuvhReductionCriterion (ie in the region of quadratic convergence). A step with the reused Jacobian is only
% accepted if it reduces the residual by at least the factor ModifiedNRuvhAcceptCriterion, or meets the convergence criteria; otherwise a full
% Newton step is done instead. ModifiedNRuvhIntervalCriterion is the maximum number of Newton steps with the same Jacobian (1: always update,
% ie off; 2: at most one step with the reused Jacobian after each update; etc).
CtrlVar.ModifiedNRuvhIntervalCriterion=1;
CtrlVar.ModifiedNRuvhReductionCriterion=1e-2;
CtrlVar.ModifiedNRuvhAcceptCriterion=0.1;

%% (15 Oct 2026) Saving the state of uvh Newton-Raphson iterations, and testing the Jacobian (see SaveuvhNewtonState.m and TestuvhJacobian.m)
CtrlVar.uvhSaveNewtonSystem.Save=false;                  % if true, the state of selected Newton-Raphson iterations is saved to a file, so that the
                                                         % Jacobian can be tested afterwards with TestuvhJacobian(FileName)
CtrlVar.uvhSaveNewtonSystem.Iterations=[1 2 3];          % Newton-Raphson iterations (within each uvh solve) to be saved ([] for all)
CtrlVar.uvhSaveNewtonSystem.RunSteps=[];                 % run steps in which states are saved ([] for all)
CtrlVar.uvhSaveNewtonSystem.MaxStates=100;               % maximum number of states saved
CtrlVar.uvhSaveNewtonSystem.FileName="uvhNewtonStates.mat";
CtrlVar.uvhTestJacobian.Test=false;                      % if true, the Jacobian is tested (TestuvhJacobian.m) in selected Newton-Raphson iterations,
                                                         % and a summary is printed

%% (16 Oct 2026) Linear solver for the systems solved in ABfgPreEliminate.m (eg in the uv and uvh Newton-Raphson iterations)
CtrlVar.LinearSolver.Type="MATLAB";                       % "MATLAB": decomposition/mldivide (UMFPACK), or "PARDISO": Intel oneMKL PARDISO through
% pardisoMex (see UaPardisoSolve.m), usually much faster, but requires the MKL runtime library
CtrlVar.LinearSolver.PARDISO.Library="";                  % full path to the MKL runtime library mkl_rt (eg ...\Library\bin\mkl_rt.3.dll, as installed
                                                          % with pip install mkl); if empty, the environment variable UA_MKL_RT is used
CtrlVar.LinearSolver.PARDISO.ThreadingLayer="TBB";        % "TBB" (multithreaded) or "SEQUENTIAL"; the OpenMP layer of MKL can not be used within MATLAB
CtrlVar.LinearSolver.PARDISO.BackwardErrorTolerance=1e-12;   % (24 Nov 2026) if the normwise backward error of the solution,
                                                          % max ||A x-b||_1/(||A||_1 ||x||_1+||b||_1), is larger, the analysis is repeated
                                                          % (nonsymmetric systems), and if that does not help, decomposition is used instead.
                                                          % Replaces ResidualTolerance (relative residual, 1e-10), which is not scale invariant
                                                          % and could not be reached for badly scaled systems by any solver (see UaPardisoSolve.m)
CtrlVar.LinearSolver.PARDISO.CheckAllSolves=false;   % (5 Dec 2026) if false, the backward error is checked for the first solve with each factorisation only (see UaPardisoSolve.m)
CtrlVar.LinearSolver.PARDISO.MinimumSize=10000;          % systems with fewer unknowns are solved with mldivide (the analysis by PARDISO would cost
                                                          % more than it saves); diagonal systems are always solved directly
CtrlVar.LinearSolver.PARDISO.StructuralPattern=true;     % use the structural sparsity pattern of the mesh (MUA.uvAssemblyPattern,
                                                          % MUA.uvhAssemblyPattern) as the fixed pattern: normally one analysis per mesh and type of system
% Setting for example:
% CtrlVar.ModifiedNRuvIntervalCriterion=10;     
% CtrlVar.ModifiedNRuvReductionCriterion=0.95;
% will cause the matrix only to be updated every 10-th non-linear iteration, unless
% the fractional reduction r/r0 over previous iteration was less than 0.95.
%


CtrlVar.NRitmax=50;       % maximum number of NR iteration
CtrlVar.iarmmax=10;       % maximum number of backtracking steps in NR and Picard iteration
CtrlVar.NRitmin=1;        % minimum number of NR iteration
CtrlVar.NewtonAcceptRatio=0.5;  % accepted reduction in NR without going into back-stepping
CtrlVar.NewtonBacktrackingBeta=1e-4;  %  affects the Amarijo exit criteria in the back-stepping
CtrlVar.LineSearchAllowedToUseExtrapolation=0; % If true, backtracking algorithm may start with an extrapolation step.
CtrlVar.BacktrackingGammaMin=1e-10;  % smallest step-size in Newton/Picard backtracking as a fraction of the full Newton/Picard step.



%% Backtracking parameters  -line search 
% Parameters affecting the backtracking algorithm
CtrlVar.BackTrackBeta=0.1 ;               % beta in the ArmijoGoldstein exit condition
CtrlVar.BackTrackMaxIterations=50 ;       % this is plenty
CtrlVar.BackTrackMaxExtrapolations=50  ;  % if set to zero no extrapolation is done (i.e. pure backtracking)
CtrlVar.BackTrackExtrapolationRatio=2.5 ; % ratio between new and old step size in each extrapolation step
CtrlVar.BackTrackMinXfrac=1e-10 ;         % exit backtracking if pos. of minimum is changing by less than this fraction of initial step 
CtrlVar.BackTrackMaxFuncSame=3 ;          % exit backtracking if this many evaluations of cost function resulted in no further decrease of cost function
    
% Limit stepsize based on quadratic/cubic interpolation to these lower/upper
% limits withing the current lower/upper range.
CtrlVar.BackTrackGuardLower=0.25;
CtrlVar.BackTrackGuardUpper=0.95;

% Backtracking continues even if target has been reached if last reduction in
% ratio is smaller than:
CtrlVar.BackTrackContinueIfLastReductionRatioLessThan=0.5;  
% The ratio is CurrentValue/LastValue, so smaller ratio means greater reduction.                  
% Note: The initial target is CtrlVar.NewtonAcceptRatio, and
% after that target=f(0)+CtrlVar.BackTrackBeta slope step 
% CurrentValue/InitalValue < CtrlVar.NewtonAcceptRatio
% unless some other exit criteria are reached. 

%% Lin equation solver parameters
%
% Linear symmetrical solver is either Matlab \ operator, or Augmented Lagrangian
% Solver (ALS)
% 
%
% The MATLAB \ operator sometimes fails for indefinite block matrices. For
% that reason the default linear solver is Augmented Lagrangian Solver (ALS)
%
% ALS uses an outer iteration and the inner problem is solved direction. Usually
% only a few outer iterations are required.
%
% For asymmetrical indefinite block-structured systems the ALS method is almost
% always better than the default MATLAB backslash operator. ALS is an iterative
% method with an inner and outer iteration. Convergence depends on
% ALSpower. If ALS does not converge then tying a smaller ALSpower
% usually does the trick.
%
CtrlVar.SymmSolver='Auto';   %   {'Backslash','Uzawa','AugmentedLagrangian'}
CtrlVar.AsymmSolver='Auto';  %   {'Backslash','Uzawa','AugmentedLagrangian'}
CtrlVar.ALSIterationMin=3;     CtrlVar.ALSIterationMax=25;   CtrlVar.ALSpower=5;  % ALS parameters
CtrlVar.LinSolveTol=1e-8;   % Residual when solving linear system.
                            % If the standard MATLAB backslash algorithm is used, default MATLAB values apply and this number is not used
                            % For indefinite block-structured systems of the type [A B' ; B 0] [x;y]=[f;g]
                            % the relative residual is defined in standard way as: 
                            % Residual=norm([A B' ; B sparse(m,m)]*[x;y]-[f ; g])/norm([f;g]);   
                            % A value of 1e-8 is arguably already a relatively small number, in many cases 1e-6 would be considered acceptable
CtrlVar.Solve.LUvector=false; % LU factorisation done using vector format, consider setting to true if memory an issue                            
CtrlVar.TestKApeSolve=true;  % tests if KApe Solve is accurate
%% Internal variables related to matrix assembly
% These variables are only for testing purposes. Do not change from default
% values.

%% Number of integration points and/or quadrature rule degree
%
%
% For Ua 2020 and older: 
CtrlVar.niph=[] ;  % number of integration points for uvh in implicit runs, and for the h-solver in semi-implicit runs
CtrlVar.nip=[] ;   % number of integration points for the uv solver
                   % Possible Nr of integration points: 1, 3, 4, 6, 7, 9, 12, 13, 16, 19, 28, 37. 
                   % integration points improves convergence of the Newton-Raphson iteration.

% For Ua 2021 and later: 
CtrlVar.QuadRules2021=true ;        % Use the new quad rules implemented in 2021
                                    % This option allows for greater flexibility in selecting quad points.
CtrlVar.QuadratureRuleDegree=[] ;   % leaving empty means automated selection
                                    % Default values are:
                                    %
                                    % degree=4 for 3-nod linear elements
                                    % degree=8 for 6-nod quadratic elements
                                    % degree=10 for 10-nod cubic elements


                             
%% Level of information given during a run
% A number of variables affect the information given during a run.
% Generally the higher the number, the more information is given.
% 
% Depending on info levels, figures might be plotted as well. However, this is only done
% if corresponding plotting logicals such as CtrlVar.doplots, CtrlVar.doAdaptMeshPlot, etc, are also true.
%
% Further description of what information is provided depending on the values of the info parameters is provided below. 
% 
% If you, for example set,
%
%    CtrlVar.InfoLevelNonLinIt=5 ; 
%
% and provided that furthermore
%
%   CtrlVar.doplots=1
%
% several figures will be produced showing the change in velocity and ice thickness (if solving uvh) during each time increment.
% and also a figure showing the values calculated as a part of the back-tracking step.
%
%

CtrlVar.InfoLevel=1;        % Overall level of information (forward runs)  
CtrlVar.InfoLevelInverse=1; % Overall level of information (inverse runs). 
                            % Note: generally good to combine with CtrlVar.InfoLevelNonLinIt=0;
                            % CtrlVar.InfoLevel=0; to suppress information related to the forward step. 
                            

CtrlVar.InfoLevelNonLinIt=1; 
%
%
% The level of information giving about the non-linear iteration is determined
% by the variable 
%
%   CtrlVar.InfoLevelNonLinIt 
%
% Higher values give more information
%
%   0  : no information on non-linear step printed.
%   1  : basic convergence information at end of non-linear step.
%  >1  : detailed info on residuals given at the end of non-linear step.
% >=2  : info on backtracking step as well.
% >=5  : plots change in velocities and ice thickness over each uvh time step, and basal drag vectors
% >=10 : calculates/plots additional info on residuals as a function of step size within line search, and rate of convergence
% >=100 : plots residual vectors
%
%
% The level of information giving about adaptive meshing is determined by the
% variable 
%
%   CtrlVar.InfoLevelAdaptiveMeshing
%
% Some plots are generated if the value is >=5, but only if the logical variables
%
%   CtrlVar.doplots
%   CtrlVar.doAdaptMeshPlots
%
% are both true.
%
%   0   : no information on adaptive meshing printed.
% >=10  : plots showing mesh before and at the end of each mesh adaption.
% >=100 : Further plots on changes in mesh during an adapt mesh iteration produced. 
%
%
%
CtrlVar.InfoLevelAdaptiveMeshing=1;  % Information related to adapt meshing
                                     %  1   : default basic information
                                     % 10   : additional plots, e.g showing element to be deactivated, refine or coarsened.
                                     % But plots are only produced if additionally  CtrlVar.doplots=true ; 

CtrlVar.InfoLevelLinSolve=0;  % If the linear solver does not converge (it sometimes uses a inner and outer loop to deal with indefinite systems)
                              % then increasing this number will give further information. G

CtrlVar.ThicknessConstraintsInfoLevel=1 ;
CtrlVar.hInfoLevel=1;         % Infolevel for the h solve when using semi-implicit uv/h approach
CtrlVar.InfoLevelThickMin=0 ; % if >=1 prints out info related to resetting thickness to min thick
                              % if >=10, plots locations of min thickness within mesh

CtrlVar.InfoLevelBackTrack=1;   % Controls information given during backtracking.
                                % As with other info parameters, higher values provide more information
                                % 10   : 
                                % 100  : plots evaluated function values along the backtracking direction 
                                % 1000 : plots backtracking with further additional values calculated at regular intervals along the step, and prints detailed info about backtracking

CtrlVar.InfoLevelCPU=0;  % if 10 or higher then some info on CPU time usage is given
CtrlVar.StandartOutToLogfile=false ; % if true standard output is directed to a logfile
% name of logfile is  $Experiment.log



%% Inversion
% 
% Inversion can currently be done for A and C. 
% 
% One can invert for either A or C individually, or both.
%
% The default option is to invert for log(A) and log(C) simultaneously.
%
% The objective function $J$ (i.e. the function to be minimized) has the form
%
% $$ J=  I + R  $$ 
%
% where I is a misfit term, and R a regularization term.
%
%
% The misfit term is:
%
% 
% $$I= (1/{\cal{A}})   \int  \left (((u-u_{\mathrm{Meas}})/u_{\mathrm{Errors}})^2 + ((v-v_{\mathrm{Meas}})/v_{\mathrm{Errors}})^2) \right ) dx dy = 0$$
% 
% where 
%
% $${\cal A} = \int dx dy$$  
% 
% 
%
% and the regularization term can be either on the form (Bayesian)
%
% $$ R= (C-C_{prior}) K_C^{-1} (C-C_{prior})  +  (A-A_{prior}) K_A^{-1} (A-A_{prior})  $$
%
% where  $K_C$  and   $K_A$  are covariance matrices, or (Tikhonov)
%
% $$ R= (1/Area)  \int (  g_s^2 (\nabla (p-p_{\mathrm{prior}}))^2  + g_a^2 (p-p_{\mathrm{prior}})^2) \; dx dy $$
%
% where $p$ is $A$ or $log(A)$ , $C$ or $log(C)$
%
% There are number of different minimization methods implemented. Although the
% methodology behind the inversion is rigorous, in practice when working with
% real data the inversions sometimes get stuck in some local minimum. The
% different Optimisation methods implemented use slightly different search
% directions, and switching methods may help getting out of a local minimum as
% seen by one particular method. (When using synthetic data this is hardly ever
% an issue).
%
%
% Ua has some inbuilt Optimisation methods and these are used by default. However, if the matlab Optimisation toolbox is installed, the
% matlab routines can be used instead.
%
% Note #1: Some parameter combinations can be inconsistent. For example inverting
% for A only and applying regularization on A and C, i.e.
%
%   CtrlVar.Inverse.InvertFor='-logA-' ;
%   CtrlVar.Inverse.Regularize.Field='-logA-logC-'
%
%   CtrlVar.Inverse.DataMisfit.GradientCalculation='Adjoint' ; % {'Adjoint'}
%   CtrlVar.Inverse.InvertFor='-logA-logC-' ; % {'-C-','-logC-','-AGlen-','-logA-','-logA-logC-'}
%
% is inconsistent. Ua tries to spot these input parameter mistakes and correct
% for them, but it is better to try to keep all inputs consistent.
%
% Note #2: It is possible to invert for any combination of log(A) or A  and log(C)
% or C. So for example one can invert for log(A) and C by setting 
%
%   CtrlVar.Inverse.InvertFor='-logA-C-' ;
%
% Also one can invert for log(C) and log(A) and regularize A and C by setting
%
%
%   CtrlVar.Inverse.InvertFor='-logA-logC-' ;
%   CtrlVar.Inverse.Regularize.Field='-A-C-'
%
%
%% Inversion algorithm: 
%
% The inversion can be done using either only the gradient, or gradient and an estimate of the Hessian
% 
% The gradient calculation is exact, well as exact as a numerical method can be expected to be exact.
%
% The Hessian of the regularization term is exact, but the Hessian of the misfit term is approximated (see details in the Ua
% Compendium)
%
% The Optimisation step in the inversion can then be done using either the Matlab Optimisation toolbox, or an some Ua Optimisation
% routines.
% 
% Default is to use Hessian based Optimisation, which uses both the gradient and the Hessian approximation, or gradient-based
% minimization, which only uses the gradient and builds up an approximation of the Hessian from the gradient.
%
% The default option is Hessian-based Optimisation using the matlab Optimisation toolbox.
%
CtrlVar.Inverse.MinimisationMethod="-MatlabOptimisation-GradientBased-";      % gradient-based, MATLAB toolbox

CtrlVar.Inverse.MinimisationMethodOptions=[...
    "-MatlabOptimisation-GradientBased-"; ...        % gradient-based, MATLAB toolbox
    "-MatlabOptimisation-HessianBased-"; ...         % Hessian-based, MATLAB toolbox
    "-UaOptimisation-GradientBased-"; ...            % gradient-based, Ua Optimisation toolbox
    "-UaOptimisation-HessianBased-"; ...             % Hessian-based, Ua Optimisation toolbox
    "-UaOptimisation-HessianVectorBased-"     ];     % inexact Newton (Hessian-vector products) with preconditioned CG and a trust region, Ua Optimisation toolbox
   
% If a Hessian-based Optimisation is used, the the expressions for the Hessians can be selected as follows:


CtrlVar.Inverse.HessianCalculation="-DirectAdjoint-"; % "-FiniteDifferences-" 
CtrlVar.Inverse.HessianTerms="-all-";  % only applies for the  HessianCalculation="-DirectAdjoint-" 

CtrlVar.Inverse.HessianCalculationOptions=[...
    "-DirectAdjoint-";...
    "-FiniteDifferences-";...
    "-HVP-"] ; 

% (15 November 2026) Hessian-vector products (HVP)
%
% With CtrlVar.Inverse.HessianCalculation="-HVP-" and CtrlVar.Inverse.MinimisationMethod="-MatlabOptimisation-HessianBased-", fmincon
% (interior-point, SubproblemAlgorithm="cg") is given Hessian-vector products (HessianMultiplyFcn) instead of the full Hessian, see
% HessianMultiplyHVP.m. The Hessian is then never formed. The Hessian-vector products are calculated by HessianVectorProduct.m, from
% the sparse blocks assembled by AssembleHessianBlocks.m, and are also used by CtrlVar.Inverse.MinimisationMethod="-UaOptimisation-HessianVectorBased-".
%
%   CtrlVar.Inverse.HVP.Type="-GN-"   : Gauss-Newton Hessian (positive semi-definite)
%   CtrlVar.Inverse.HVP.Type="-full-" : full Hessian (all second-order terms), in general indefinite, default (8 Dec 2026)
%
% (8 Dec 2026) Default changed from "-GN-" to "-full-". In tests with the trust-region optimiser (-UaOptimisation-HessianVectorBased-,
% Hofsjokull, 500 m, log10 A, B and log10 C) the full Hessian converged far faster near the minimum: from the prior in 135
% iterations (5 min) to a gradient norm of 1e-4, against more than 1,400 Gauss-Newton iterations that had not converged after 18 min;
% the Gauss-Newton iteration converges only linearly near the minimum when the residuals are not small. Indefiniteness is handled
% by the trust region (Steihaug-Toint CG: negative curvature leads to a step to the trust-region boundary). Posterior covariances
% and the evidence should still use the Gauss-Newton Hessian (positive semi-definite). Set "-GN-" for the previous behaviour.
CtrlVar.Inverse.HVP.Type="-full-" ;

% (15 November 2026) Settings for CtrlVar.Inverse.MinimisationMethod="-UaOptimisation-HessianVectorBased-" (see UaOptimisationHessianVectorBased.m):
% inexact Newton with Hessian-vector products, the Newton system solved approximately with conjugate gradients preconditioned with the
% metric G (the Hessian of the regularisation term), and a trust region measured in the G norm (Steihaug-Toint). Box constraints are
% imposed through the box transform (CtrlVar.Inverse.BoxTransform=true), so the Optimisation problem is unconstrained.
CtrlVar.Inverse.HessianVectorBased.MaxInnerIterations=200;     % maximum number of CG iterations for each Newton step
CtrlVar.Inverse.HessianVectorBased.InitialTrustRegionRadius=[];   % initial trust-region radius in the G norm. Default (empty): sqrt(number of parameters)
CtrlVar.Inverse.HessianVectorBased.MaxForcingTerm=0.1;          % upper limit of the relative tolerance of the inner CG iteration (Eisenstat-Walker forcing term). (16 Nov 2026) 0.5 -> 0.1: Hessian-vector products are cheap compared with the work done once per Newton step
CtrlVar.Inverse.HessianVectorBased.GradientReductionFactor=inf;         % (3 Dec 2026) exit if the gradient norm ||g||_G has been reduced by this factor relative to the start of the call (previously fixed at 1e10). (8 Dec 2026) default 1e6 -> inf, ie not used
CtrlVar.Inverse.HessianVectorBased.GradientTolerance=0.1;              % (8 Dec 2026) converged if ||g||_G <= GradientTolerance for the last ConvergenceIterations accepted iterations (0: not used)
CtrlVar.Inverse.HessianVectorBased.DecrementTolerance=1e-3;            % (8 Dec 2026) converged if the predicted decrease of J (about half the squared Newton decrement) is <= DecrementTolerance for the last ConvergenceIterations accepted interior steps (units of J; 0: not used)
CtrlVar.Inverse.HessianVectorBased.ConvergenceIterations=3;            % (8 Dec 2026) number of consecutive accepted iterations for the two convergence criteria above
CtrlVar.Inverse.HessianVectorBased.CostFunctionRelativeTolerance=1e-6;  % (3 Dec 2026) exit if J has decreased by less than this (relative to J) over the last ...
CtrlVar.Inverse.HessianVectorBased.CostFunctionToleranceIterations=10;  % ... this number of accepted iterations. CostFunctionRelativeTolerance=0 switches this off.
CtrlVar.Inverse.HessianVectorBased.Bounds="-projected-";         % "-projected-": bounds imposed explicitly (projected Newton, no box transform), or "-BoxTransform-"
CtrlVar.Inverse.HessianVectorBased.NodalTrustRegionScaling="off";  % "off", "on" or "auto" (experimental): trust region ||s||_M<=Delta with M=G+diag(w), the weights w increased where the model fails locally (eg close to flotation). "auto": switched on once the trust region has collapsed
CtrlVar.Inverse.HessianVectorBased.AutoCollapseFactor=1e-2;    % "auto": the trust region is considered collapsed if Delta < AutoCollapseFactor * (largest Delta in the run)
CtrlVar.Inverse.HessianVectorBased.AutoActivationRadius=[];    % "auto": at activation Delta is set to AutoActivationRadius * (largest Delta in the run), [] keeps Delta (default, 16 Nov 2026: faster in the nx50 tests)
CtrlVar.Inverse.HessianVectorBased.RestrictedPreconditioner="auto";   % with variables at bounds: "exact" (factorise G restricted to the free variables), "approximate" (restriction of the factorisation of G), "auto" (approximate if at most 5% of the variables are at bounds)

% (16 Nov 2026) Maximum wall-clock time (seconds) of the inverse iterations, for -UaOptimisation-GradientBased- and -UaOptimisation-HessianVectorBased-.
% The inversion stops after the first iteration that ends after this time. The wall-clock time at the end of each iteration (from the
% start of the inverse iterations of the run) is stored in RunInfo.Inverse.ElapsedTime.
CtrlVar.Inverse.MaxWallClockTime=inf;
CtrlVar.Inverse.HessianVectorBased.LocalisationFraction=0.01;    % model failure considered local if this fraction of the variables accounts for more than LocalisationShare of the gradient mismatch
CtrlVar.Inverse.HessianVectorBased.LocalisationShare=0.5;


% Should a Riesz-mapped gradient be used?
%
% This should be set to true when using a gradient based method such as conjugated gradients, or a BFGS update.
%
% Only if we are building the Hessian directly should we not use the Riesz-mapped gradient.
%
% 
%
if contains(CtrlVar.Inverse.MinimisationMethod,"Gradient")
    CtrlVar.Inverse.RieszMapGradient=true;
elseif contains(CtrlVar.Inverse.MinimisationMethod,"HessianBased")
    CtrlVar.Inverse.RieszMapGradient=false;
end

% Should the metric (used for the Riesz-mapped gradient, and the Cholesky mapping) include the Hessian of the misfit with respect
% to direct measurements of B, ie HBobs=O' inv(Sigma) O (see BuildMetricMatrix.m)?  By default the metric is the Hessian of the
% regularisation term only. Including HBobs makes the metric closer to the Hessian of the full cost function where B is measured.
% HBobs is only added to the metric, not to the regularisation term. (The Hessian-based method includes HBobs in any case, Jpp.m.)
CtrlVar.Inverse.Metric.IncludeBobsHessian=false;


CtrlVar.Inverse.Iterations=1; % Maximum number of inverse iterations
CtrlVar.Inverse.OptimalityTolerance=1e-10; % see MATLAB documentation on the use of the fmincon function, needed for inversion using the matlab Optimisation toolbox
CtrlVar.Inverse.FunctionTolerance=1e-6 ;  % see MATLAB documentation on the use of the fmincon function, needed for inversion using the matlab Optimisation toolbox
CtrlVar.Inverse.StepTolerance=1e-30 ;  % see MATLAB documentation on the use of the fmincon function, needed for inversion using the matlab Optimisation toolbox

CtrlVar.Inverse.WriteRestartFile=1;  % always a good idea to write a restart file. 
CtrlVar.Inverse.RestartFileWriteInterval=500; % (23 Nov 2026) if > 0, an inverse restart file is also written every this many iterations during the
                                            % inversion (-UaOptimisation-HessianVectorBased- and -GradientBased-), so that a stopped run can be continued
CtrlVar.Inverse.NameOfRestartOutputFile='InverseRestart.mat';
CtrlVar.Inverse.NameOfRestartInputFile=CtrlVar.Inverse.NameOfRestartOutputFile;

CtrlVar.Inverse.SaveSlipperinessEstimateInSeperateFile=true ;
CtrlVar.Inverse.SaveAGlenEstimateInSeperateFile=true ;
CtrlVar.NameOfFileForSavingSlipperinessEstimate="C-Estimate.mat";
CtrlVar.NameOfFileForSavingAGlenEstimate="AGlen-Estimate.mat";
CtrlVar.NameOfFileForSavingBedrockEstimate="B-Estimate.mat";

%%
%
% Inversion can be done using measurements of:
% 
% * horizontal velocities (uv)
% * rate of thickness change (dh/dt).
% 
% To select which types of surface measurements to use in the inversion set: 
CtrlVar.Inverse.Measurements='-uv-' ;  % {'-uv-,'-uv-dhdt-','-dhdt-'}


%%
% It is usually better to invert for log(A) and log(C) rather than A and C.
% The default is to invert for log(A) and log(C) simultaneously.
%
% To select which types of fields to invert for set: 
CtrlVar.Inverse.InvertFor='-logA-logC-' ; % {'-C-','-logC-','-A-','-logA-'}

%%
% The gradient of the objective function is calculated using the adjoint method.

CtrlVar.Inverse.DataMisfit.GradientCalculation='Adjoint' ; % {'Adjoint'}
%
% Formulation of the velocity misfit term:
%
%   "-nodal-integral-" : (default) the velocity measurements are given at the nodes (Meas.us, Meas.vs), with diagonal error
%                        covariances (Meas.usCov, Meas.vsCov), and the misfit is evaluated as an integral over the mesh, normalised
%                        by the area of the domain.
%
%   "-points-"         : the velocity measurements are given at arbitrary locations, for example the pixel centres of a gridded
%                        product, and the modelled velocities are evaluated at those locations (the mesh is brought to the data), in
%                        the same way as for direct measurements of B. Errors are treated as uncorrelated, and there is no
%                        normalisation with the area of the domain:
%
%                           I = 1/2 sum_k ((O u)_k - u_k)^2/err_k^2 + (same for v)
%
%                        The measurements are defined using CreatePointMeasurements.m, which sets Meas.uvx, Meas.uvy, Meas.usData,
%                        Meas.vsData, Meas.usErr, Meas.vsErr and Meas.uvO. (Meas.us and Meas.vs are then not used in the misfit,
%                        but can still be defined, for example for plotting.)
%
CtrlVar.Inverse.DataMisfit.uv.Method="-nodal-integral-" ;   % {"-nodal-integral-","-points-"}
%
% Formulation of the dh/dt misfit term:
%
%   "-nodal-integral-" : (default) the dh/dt measurements are given at the nodes (Meas.dhdt), with a diagonal error covariance
%                        (Meas.dhdtCov), and the misfit is evaluated as an integral over the mesh, normalised by the area of the
%                        domain (EvaluateJhdotAndDerivatives.m).
%
%   "-points-"         : the modelled dh/dt is evaluated at the measurement locations, without averaging. Measurements defined
%                        using CreateDhdtPointMeasurements.m.
%
%   "-blocks-"         : the modelled dh/dt is averaged over square blocks (eg several pixels of a gridded product), and compared with
%                        the block averages of the measurements. Measurements defined using CreateDhdtBlockMeasurements.m.
%
%   In both "-points-" and "-blocks-" the errors are treated as uncorrelated, and there is no normalisation with the area of the
%   domain: J = 1/2 sum_k (A hdot - d)_k^2/err_k^2, see dhdtObservationMisfit.m.
%
CtrlVar.Inverse.DataMisfit.dhdt.Method="-nodal-integral-" ;   % {"-nodal-integral-","-points-","-blocks-"}

%% Inverse methodology: Select either Tikhonov or Matern 
%
% The basic difference between Tikhonov and Matern relates to how the precision matrices for the priors are defined.
% See documentation in UaCompendium for more information.
%
%
% Regularization can be applied on A and C or log(A) and log(C).


CtrlVar.Inverse.Methodology="-Tikhonov-" ; % either "-Tikhonov-" or "-Matern-"


CtrlVar.Inverse.Regularize.Field='-logAGlen-logC-' ; % {'-C-','-logC-','-AGlen-','-logAGlen-','-logAGlen-logC-'}

%% Parameters specific to Tikhonov regularization.
% See the above definition of the regularization term R in the case of
% Tikhonov regularization. The values of these parameters can be expected to be highly problem dependent. By default
% regularization is undefined.
%
% These Tikhonov regularization parameters are used by setting:
%
%   CtrlVar.Inverse.Methodology="-Tikhonov-" ;
%
%


CtrlVar.Inverse.Regularize.AGlen.gs=[];
CtrlVar.Inverse.Regularize.AGlen.ga=[];
CtrlVar.Inverse.Regularize.logAGlen.ga=[];
CtrlVar.Inverse.Regularize.logAGlen.gs=[] ;

CtrlVar.Inverse.Regularize.C.gs=[]; 
CtrlVar.Inverse.Regularize.C.ga=[];
CtrlVar.Inverse.Regularize.logC.ga=[];
CtrlVar.Inverse.Regularize.logC.gs=[] ; 


CtrlVar.Inverse.Regularize.B.gs=[];  % This is only relevant for a B inversion. Currently B inversion is being tested, do not use.
CtrlVar.Inverse.Regularize.B.ga=[];

%% Parameters specific to the use of Matern covariance for the priors.
%
% These Matern covariance parameters are used by setting:
%
%   CtrlVar.Inverse.Methodology="-Matern-" ;
%
% Note: One can not mix -Tikhonov- and -Matern- methodologies, and the same approach must be used for all inverted fields in
% a given inversion. 
%
% There is an extensive discussion of this in the UaCompendium, where it is explained how one can calculate the Matern
% parameters from the Tikhonov parameters, which is only possibly for alpha=1, and vice versa. 
%
CtrlVar.Inverse.Matern.logAGlen.alpha=[];
CtrlVar.Inverse.Matern.logAGlen.kappa=[];
CtrlVar.Inverse.Matern.logAGlen.tau=[];

CtrlVar.Inverse.Matern.logC.alpha=[];
CtrlVar.Inverse.Matern.logC.kappa=[];
CtrlVar.Inverse.Matern.logC.tau=[];

CtrlVar.Inverse.Matern.B.alpha=[];
CtrlVar.Inverse.Matern.B.kappa=[];
CtrlVar.Inverse.Matern.B.tau=[];



 %  -]
CtrlVar.Inverse.StoreSolutionAtEachIteration=0; % if true then inverse solution at each iteration is saved in the RunInfo variable.
%%



%
%%
% [----------  The following parameters are only relevant if using the
% UaOptimisation i.e. only if
% CtrlVar.Inverse.MinimisationMethod="UaOptimisation-GradientBased";         % gradient-based, Ua Optimisation toolbox
%                                   ="UaOptimisation-HessianBased";          % Hessian-based, Ua Optimisation toolbox
%
% As when using the MATLAB Optimisation toolbox, there are two basic options: 1) using the gradient  and 2) using the Hessian 
%
% When using the gradient, the Hessian information is provided through a conjugated gradient updates, and the Hessian itself is
% not calculated.  This is conceptually similar to when using the MATLAB toolbox when the Hessian information is obtained using
% the BFSG update, i.e. again the Hessian itself is never built. 
%
% When using a Hessian based inversion the Hessian is calculated or approximated. 
%
% If a Hessian-based Optimisation is used, the the expressions for the Hessian can be selected by setting the field
%
%   CtrlVar.Inverse.Hessian   (see above for options for this field)
%
%
%

CtrlVar.Inverse.UaConjugatedGradients.Armijo=1e-4;
CtrlVar.Inverse.UaConjugatedGradients.WolfeCurvature=0.2;
CtrlVar.Inverse.UaConjugatedGradients.MaxFuncEvaluationsInLineSearch=20;
CtrlVar.Inverse.UaConjugatedGradients.InfoLevel=0;
CtrlVar.Inverse.UaConjugatedGradients.DecrementTolerance=1e-10;
CtrlVar.Inverse.UaConjugatedGradients.DecrementAbsTolerance=0;
CtrlVar.Inverse.UaConjugatedGradients.DecrementRelativeTolerance=1e-10;
CtrlVar.Inverse.UaConjugatedGradients.dJTolerance=1e-10; 
CtrlVar.Inverse.UaConjugatedGradients.JTolerance=1e-10; 
CtrlVar.Inverse.UaConjugatedGradients.UpdateMethod="-ConjGrad-" ; %{'SteepestDecent','ConjGrad'}
CtrlVar.Inverse.UaConjugatedGradients.SufficientDescent=0.1; 
CtrlVar.Inverse.UaConjugatedGradients.ActiveSetPositionTolerance=1e-8;
CtrlVar.Inverse.UaConjugatedGradients.ActiveSetReleaseTolerance=0.3;


CtrlVar.Inverse.BoxTransform=false; 
CtrlVar.Inverse.BoxTransformType="softplus";      % or "logistic"
CtrlVar.Inverse.BoxTransformWidthFraction=0.1;




% cg updates. All update options appear to perform about the same, but in some test HR came out best. All cg updates are
%             considerably better than steepest decent
CtrlVar.Inverse.UaConjugatedGradients.Update="PR";
                                        % {FR|PR|HS|DY}
                                        % FR Fletcher-Reeves
                                        % PR Polak-Ribi\`ere
                                        % HS Hestenes-Stiefel
                                        % DY Dai-Yan
                                        

CtrlVar.Inverse.DecrementTolerance=1e-10;


CtrlVar.TrustRegion.nSigma=2; % Relevant if using the Ua TrustRegion algorithm. 
                              %
                              % Currently (Sept 2026) only used if CtrlVar.Inverse.MinimisationMethod="-Ua-DirectAdjointHessian-"
                              % 
                              % Sets DeltaMax. The largest trust-region step is one costing as much prior probability as a coherent shift of nSigma prior
                              % standard deviations across the whole domain, in all inverted fields jointly. Dimensionless and shared across logA, B and
                              % logC. Default 2; range 1-5.

% end, UaOptimisation parameters
% ------------]

%%
% [------  The following parameters are only relevant if using the MatlabOptimisation option 
% i.e. only if CtrlVar.Inverse.MinimisationMethod='MatlabOptimisation'
%
% Refer to the matlab documentation for further information. 
%
% The Optimisation routines used are either the MATLAB routine fminunc or
% fmincon.
%
% You will need to have the MATLAB Optimisation toolbox to be able to do this.
%  
% The Matlab Optimisation toolbox has various algorithms to choose from, each of
% which has large number of parameters.
%
% Define the algorithm and set the options defining:  
%
%
% Below are three examples that you might want to start with.
% The last one (which is the default one) uses fmincon with lbfgs update.
%
%

if license('test','Optimization_Toolbox')   % note, US spelling
    
    % A few examples of how to set parameters if using the Matlab Optimisation
    % toolbox when performing an inversion, i.e if
    % CtrlVar.Inverse.MinimisationMethod='MatlabOptimisation'
    %
    %  You can copy some of these examples into your own DefineInitialUserInput.m
    %  file and modify as needed. See Matlab documentation for further information.
    %
    

    % These are the default parameters using gradient based inversion with the MATLAB Optimisation toolbox


    % 2022-05-21: tried to fix the error with R2022a when using the gradient-based option by redefining and simplifying the
    % options, but this did not work either. Turned out this was an issue with R2022a. As of R2024b this is all working, and
    % possibly this was fixed much sooner.
    %
    % options=optimoptions("fmincon");
    % options.Algorithm="trust-region-reflective";
    % options.HessianApproximation="lbfgs";
    % options.SpecifyConstraintGradient=true;
    % CtrlVar.Inverse.MatlabOptimisationGradientParameters = options ;

    % These are the default parameters using gradient based inversion with the MATLAB Optimisation toolbox
    CtrlVar.Inverse.MatlabOptimisationGradientParameters = optimoptions('fmincon',...
        'Algorithm','interior-point',...
        'ConstraintTolerance',1e-10,...
        'HonorBounds',true,...
        'Diagnostics','on',...
        'DiffMaxChange',Inf,...
        'DiffMinChange',0,...
        'Display','iter-detailed',...
        'FunValCheck','off',...
        'MaxFunctionEvaluations',1e6,...
        'MaxIterations',CtrlVar.Inverse.Iterations,...,...
        'OptimalityTolerance',CtrlVar.Inverse.OptimalityTolerance,...
        'OutputFcn',@fminuncOutfun,...
        'PlotFcn',{@optimplotlogfval,@optimplotstepsize,@optimplotfirstorderopt},...
        'StepTolerance',CtrlVar.Inverse.StepTolerance,...
        'FunctionTolerance',CtrlVar.Inverse.FunctionTolerance,...
        'UseParallel',false,...
        'HessianApproximation',{'lbfgs',25},...
        'HessianFcn',[],...
        'HessianMultiplyFcn',[],...
        'ScaleProblem',false,...
        'SpecifyConstraintGradient',false,...
        'SpecifyObjectiveGradient',true,...
        'SubproblemAlgorithm','factorization');  
    


    % These are the default parameters using Hessian based inversion with the MATLAB Optimisation toolbox
    Hfunc=@(p,lambda) p+lambda ;  % just needs to defined here, this is then later replaced with a function that returns the Hessian estimation.
    CtrlVar.Inverse.MatlabOptimisationHessianParameters = optimoptions('fmincon',...
        'Algorithm','interior-point',...
        'ConstraintTolerance',1e-10,...
        'HonorBounds',true,...
        'Diagnostics','on',...
        'DiffMaxChange',Inf,...
        'DiffMinChange',0,...
        'Display','iter-detailed',...
        'FunValCheck','off',...
        'MaxFunctionEvaluations',1e6,...
        'MaxIterations',CtrlVar.Inverse.Iterations,...,...
        'OptimalityTolerance',CtrlVar.Inverse.OptimalityTolerance,...
        'OutputFcn',@fminuncOutfun,...
        'PlotFcn',{@optimplotlogfval,@optimplotstepsize},...
        'StepTolerance',CtrlVar.Inverse.StepTolerance,...
        'FunctionTolerance',CtrlVar.Inverse.FunctionTolerance,...
        'UseParallel',false,...
        'HessianFcn',Hfunc,...
        'HessianMultiplyFcn',[],...
        'InitBarrierParam',1e-7,...           % On a restart this might have to be reduced if objective function starts to increase
        'ScaleProblem','none',...
        'InitTrustRegionRadius',1,...         % set to smaller value if the forward problem is not converging
        'SpecifyConstraintGradient',false,...
        'SpecifyObjectiveGradient',true,...
        'SubproblemAlgorithm','cg');  % here the options are 'gc' and 'factorization', unclear which is better.


    %% it is possible to use finite-difference approximation to the Hessian. This is done my differentiating the gradient provided by the first-order adjoint.
    % This can be surprisingly fast as MATLAB uses node coloring to simultaneously solve for all independent nodal values. 
    % To use this include the part below within %[  and %] in your DefineInitialInputs.m

    %[ 
    % CtrlVar.Inverse.MinimisationMethod="-MatlabOptimisation-HessianFiniteDifferences-BandWidth5-";  
    % % You can change the
    % % BandWidth to some other value, but make sure it is not too large. 
    % % If the BandWidth is k, then 2k calls to the gradient calculation are required each time the Hessian is approximated  
    % 
    % CtrlVar.Inverse.Hessian="FiniteDifferences";
    % 
    % CtrlVar.Inverse.MatlabOptimisationHessianParameters = optimoptions('fmincon',...
    %     'Algorithm','trust-region-reflective',...
    %     'ConstraintTolerance',1e-10,...
    %     'HonorBounds',true,...
    %     'Diagnostics','on',...
    %     'DiffMaxChange',Inf,...
    %     'DiffMinChange',0,...
    %     'Display','iter-detailed',...
    %     'FunValCheck','off',...
    %     'MaxFunctionEvaluations',1e6,...
    %     'MaxIterations',CtrlVar.Inverse.Iterations,...,...
    %     'OptimalityTolerance',CtrlVar.Inverse.OptimalityTolerance,...
    %     'OutputFcn',@fminuncOutfun,...
    %     'PlotFcn',{@optimplotlogfval,@optimplotstepsize},...
    %     'StepTolerance',CtrlVar.Inverse.StepTolerance,...
    %     'FunctionTolerance',CtrlVar.Inverse.FunctionTolerance,...
    %     'UseParallel',true,...
    %     'HessianFcn',[],...     % uses finite differences, provided HessianMultiplyFcn is also empty
    %     'HessianMultiplyFcn',[],...
    %     'SpecifyConstraintGradient',false,...
    %     'SpecifyObjectiveGradient',true,...
    %     'InitBarrierParam',1e-7,...           % On a restart this might have to be reduced if objective function starts to increase
    %     'ScaleProblem','none',...
    %     'InitTrustRegionRadius',1,...         % set to smaller value if the forward problem is not converging
    %     'SubproblemAlgorithm','cg');  % here the options are 'gc' and 'factorization', unclear which is better.
    %]
 
  
end

% end, MatlabOptimisation parameters.
% ------------]

%%
% Some less-often used parameters related to inversion:
CtrlVar.Inverse.InfoLevel=1;  % Set to 1 to get some basic information on J, R and I for each iteration,


% >=100 for further info and plots
%
% In an inversion it it generally better to set other info levels to a low value. So
% consider setting:
%
%   CtrlVar.InfoLevelNonLinIt=0; CtrlVar.InfoLevel=0;

%% Comparing adjoint gradients with finite-difference gradients
%
% The derivatives obtained with the adjoint method can be compared with those obtained from brute force finite difference
% calculations.
CtrlVar.Inverse.TestAdjoint.isTrue=0;        % If true then perform a brute force calculation
CtrlVar.Inverse.TestDirectAdjoint.isTrue=0;  % Flag to test the direct-adjoint for selected columns against finite differences
% of the directional derivative of the objective function.
%
% The brute-force gradient can be calculated using first-order forward differences, second-order central differences, or
% fourth-order central differences.
CtrlVar.Inverse.TestAdjoint.FiniteDifferenceStepSize=0;
CtrlVar.Inverse.TestAdjoint.FiniteDifferenceRelStepSize=0.01;
% The finite-difference step size is calculated as:
%
%    deltaStep=CtrlVar.Inverse.TestAdjoint.FiniteDifferenceRelStepSize*abs(p0)+CtrlVar.Inverse.TestAdjoint.FiniteDifferenceStepSize;
%
% where p0 are the model parameters, i.e. A, B, C.
%
% To test the B and C gradients, it seems good to put 
%
%  CtrlVar.Inverse.TestAdjoint.FiniteDifferenceRelStepSize=0.01;
%  CtrlVar.Inverse.TestAdjoint.FiniteDifferenceStepSize=0;
%
% However, when testing B, this might not be a good choice if, for example, if B=0 in some places. Then a better approach is
% to select CtrlVar.Inverse.TestAdjoint.FiniteDifferenceStepSize, based on typical ice thickness, for example as
%  
% CtrlVar.Inverse.TestAdjoint.FiniteDifferenceRelStepSize=0.0;
%  CtrlVar.Inverse.TestAdjoint.FiniteDifferenceStepSize=0.01 hmean;  
%


CtrlVar.TestAdjointFiniteDifferenceType="central-second-order" ;
CtrlVar.MustBe.TestAdjointFiniteDifferenceType=...
    ["forward-first-order","central-second-order","forward-second-order"...
    "central-fourth-order","complex step differentiation"] ;
% {'-forward-first-order','central-second-order','forward-second-order''fourth-order'}

CtrlVar.Inverse.TestAdjoint.iRange=[] ;  % range of nodes/elements over which brute force gradient is to be calculated.
%
% if left empty, values are calculated for every node/element within the mesh. If set to for example [1,10,45] values are
% calculated for these three nodes/elements.
% 
% Note: When testing adjoint gradients, the perturbation is done with respect of nodal values and one must set
%
% 



%% Numbering of nodes and elements
CtrlVar.sweep=1;              % renumber nodes using a `sweep' plane
CtrlVar.SweepAngle=0.01;      % angle of sweep plane with respect to x axis
CtrlVar.CuthillMcKee=0;       % renumber nodes using sparse reverse Cuthill-McKee ordering


%%  Outputs
%
% For outputs Ua calls a routine called
%
%   DefineOutputs.m
%
% Write your own version of this routine to fit your own output/plotting needs and keep
% the routine into you local run directory, i.e. the directory from which you run Ua
% Start by copying the example DefineOutputs.m routine from the Ua source installation folder
% to you local run directory.
%



CtrlVar.DefineOutputsDt=0; % model time interval between calling DefineOutputs.m, output interval
% if set to zero DefineOutputs is called at every time/run step
% if set to a negative number, or NaN, DefineOutputs is never called
CtrlVar.DefineOutputsMaxNrOfCalls=NaN;  % maximum nr of calls to DefineOutputs
% Once this limit is reached, the run stops. (Setting this to 1 or some low number
% can sometimes be useful for testing/control purposes)
% NaN implies no limit to the number of calls

CtrlVar.CreateOutputsBeginningOfRun=true;   % If true, then call DefineOutputs at the beginning of a run, that is ahead of the runstep/transient loop.
CtrlVar.CreateOutputsEndOfRun=true;         % If true, then call DefineOutputs at the end of a run, that is after the runstep/transient loop



%% Obtaining information about the run, during the run.
%
% A simply way of getting information about the run from within the user m-files
% is by inspecting the fields of the CtrlVar.  The CtrlVar is given an in input
% to all such m-files.
%
% For example, the counter CtrlVar.CurrentRunStepNumber gives the current
% run-step number.
%
CtrlVar.CurrentRunStepNumber=0 ;  % This is a counter that is increased by one at each run step.

%% General Meshing Options
% There are various ways of meshing the computational domain.
%
% In almost all cases the simplest option tends to be to define the outlines of
% the computational domain in
%
%   DefineInitialUserInput
%
%
% by setting the variable
%
%   MeshBoundaryCoordinates
%
% Currently two external mesh generators can be called directly from a:
%
%   gmsh
%   mesh2d
%
% The external mesh generator "gmsh" is a well known and a well supported open
% source mesh generator (http://geuz.org/gmsh/)
%
% mesh2d is a matlab based mesh generator (see:
% https://uk.mathworks.com/matlabcentral/fileexchange/25555-mesh2d-delaunay-based-unstructured-mesh-generation)
%
% IMPORTANT:  if you write a paper based on the use of either gmsh or mesh2d, do give the proper credits. Consult the documentation of gmsh and
% mesh2d on how to do this.
%
% *By default a uses mesh2d*
%
%
% When generating the mesh from within a the procedures involved are identical, irrespective of whether it is gmsh or mesh2d wich is being
% used. In either case the outlines of the mesh are
% defined by the variable
%
%   MeshBoundaryCoordinates
%
% set in
%
%   DefineInitialUserInput.m. 
%
% This approach is quite flexible and allows for
% complicated computational domains containing holes and/or separated domains.
%
% *For examples of how to generate different type of meshes look at* *ExamplesOfMeshGeneration.m*
%
% Both when done from within a or externally, generating a FE mesh with the mesh generator `gmsh' typically involves:
%
% *             a) create an input file for gmsh (.geo)
% *             b) call gmsh for that input file (.geo). gmsh in turn generates an output file (.msh)
% *             c) read into a the resulting gmsh output file (.msh) with the mesh
% All, or some of these three steps can be done withing a.
%
% More specifically the options are:
%
% *    i)  Directly read existing gmsh output file (.msh)
% *   ii)  First run gmsh with an existing gmsh input file (.geo) and then read the resulting gmsh output file (.msh)
% *   iii) First generate gmsh input file (geo), then run gmsh for that input file, and finally read the resulting gmsh output file (.msh)
%
% Option iii is the default option, in which case a generates the gmsh input file (.geo), calls gmsh, and then reads the resulting gmsh output file with the mesh.
%
% To select between i, ii and iii set CtrlVar.GmshMeshingMode={'load .msh','mesh domain and load .msh file','create new gmsh .geo input file and mesh domain and load .msh file'}
%
% CtrlVar.GmshMeshingMode='load .msh'                                                               % option i
% CtrlVar.GmshMeshingMode='mesh domain and load .msh file'                                          % option ii
CtrlVar.GmshMeshingMode='create new gmsh .geo input file and mesh domain and load .msh file';       % option iii, which is the default option when using gmsh
%
% After having generated a FE mesh, that FE mesh can then be read in as an initial mesh at the start of other runs.
% 
CtrlVar.ReadInitialMesh=0;    % if true then read FE mesh (i.e the MUA variable) directly from a .mat file 
                              % unless the adaptive meshing option is used, no further meshing is done.
CtrlVar.ReadInitialMeshFileName='ExistingMeshFile.mat';  % read mesh file having this name 
CtrlVar.SaveInitialMeshFileName='NewMeshFile.mat';       
% By default, the mesh is always saved into a file, and that file can later be re-read.
%
% To suppress the generation of a mesh file set to empty, ie 
% 
%   CtrlVar.SaveInitialMeshFileName=[];
%
% To generate a new mesh file from, for example a result file or a restart file,  load the restart/result file and save MUA to a file 
% So for example:  load Restartfile ; save MyNewMeshFile MUA
% Now `MyNewMeshFile.mat' is a file that can be used as an initial mesh file by setting CtrlVar.ReadInitialMesh=0; CtrlVar.ReadInitialMeshFileName='MyNewMeshFile.mat';



CtrlVar.OnlyMeshDomainAndThenStop=0; % If true then only an initial global meshing is done and no further calculations.
                                     % Useful for checking if initial mesh is reasonable.
                                     % Note: This causes an exit ahead of any adapt meshing.


CtrlVar.AdaptMeshAndThenStop=0;      % Tf true, then mesh will be adapted but no further calculations performed
                                     % This will do an initial uniform global meshing (where the mesh size is based on 
                                     % CtrlVar.MeshSize, CtrlVar.MeshSizeMax and CtrlVar.MeshSizeMin) and then do adaptive meshing as well.
                                     %

%% Selecting the external mesh generator
%
% As external mesh generators one can use either `gmsh' or `mesh2d'
%

% Note that mesh2d does not support periodic boundary conditions.
%
%
%
%CtrlVar.MeshGenerator="gmsh";  % possible values: {mesh2d|gmsh}
CtrlVar.MeshGenerator="mesh2d";  % this is the default option 
CtrlVar.MustBe.MeshGenerator=["mesh2d","gmsh","UaSquareMesh"]; 
%% Options related to the use of the gmsh external mesh generator


CtrlVar.GmshInputFormat=1; % When using a to call Gmsh, the input to Gmsh as defined in Ua2D_InitialUserInput 
                           % can be given in two different ways, i.e. GmshInputFormat=1 or 2. 
                           % Format 1 is simpler
                           % Format 2 is closer to the actual input format of Gmsh (.geo) and is more
                           % flexible. See ExamplesOfMeshGeneration.m for further description and examples.

CtrlVar.GmshFile='GmshFile';  % name of gmsh input/output files (no file extensions)

CtrlVar.GmshMeshingAlgorithm=1;     % see gmsh manual
                                    % 1=MeshAdapt
                                    % 2=Automatic
                                    % 5=Delaunay
                                    % 6=Frontal
                                    % 7=bamg
                                    % 8=DelQuad (experimental)
                                    
CtrlVar.GmshVerbosityLevel=1;    % see gmsh manual, higher values give more information
CtrlVar.GmshPause=0;      % very occasionally gmsh returns an error when run from within matlab
                          % but runs OK if run outside of matlab for exactly the same problem (!).
                          % The reasons for this are not clear, possibly related to delayed writing of
                          % files and some synchronization issues. Possibly remedy is to introduced a short
                          % pause before calling gmsh. GmshPause>0 creates such a pause.
                          % The duration of the pause is measured in seconds.
                          
                          

CtrlVar.GmshBoundaryType='lines';   % (spline|lines)
CtrlVar.GmshCharacteristicLengthExtendFromBoundary=0;
CtrlVar.GmshCharacteristicLengthFromCurvature = 0 ;
CtrlVar.GmshGeoFileAdditionalInputLines{1}='   ';  % these lines are added to the gmsh .geo input file each time such a file is created

%% Options related to the use of the mesh2d external mesh generator

CtrlVar.Mesh2d.opts.kind = 'DELFRONT'  ; %  {'DELFRONT','DELAUNAY'}
CtrlVar.Mesh2d.opts.rho2 = 1.025 ;
CtrlVar.Mesh2d.opts.ref1 = 'refine' ; 
CtrlVar.Mesh2d.opts.siz1 = 1.333;
CtrlVar.Mesh2d.opts.siz2 = 1.3;
CtrlVar.Mesh2d.opts.disp = 10;

CtrlVar.Mesh2dInputFormat= 1;  % {1,2}   
                               % 1 is simple and identical to the CtrlVar.GmshInputFormat=1
                               % 2 uses the input format of mesh2d itself and if using this option one must
                               % also define the 'edge' and 'part' input fields. In this case the
                               % MeshBoundaryCoordinates become the 'points' input field in mesh2d.
CtrlVar.Mesh2d.edge=[];
CtrlVar.Mesh2d.part=[];


%% Options related to the UaSquareMesh generator
%
% The UaSquareMesh generator is a very simple meshing generator for square meshes. This is, for example, useful when
% conducting synthetic experiments using simple square-shaped geometries. All elements are of equal sizes, (unless some additional mesh
% refinements are used at a later stage).
% 
% You activate this option by setting:
%
% CtrlVar.MeshGenerator="mesh2d"
%
% The parameters used are:
%
CtrlVar.UaSquareMesh.xmin=nan ; 
CtrlVar.UaSquareMesh.xmax=nan;
CtrlVar.UaSquareMesh.ymin=nan;
CtrlVar.UaSquareMesh.ymax=nan;

CtrlVar.UaSquareMesh.nx=nan;  % subdivisions in x-direction
CtrlVar.UaSquareMesh.ny=nan;  % subdivisions in y-direction, 
                              % you can set either nx or ny to nan, (but not both), and then the nx or ny 
                              % will be calculated automatically to approximately match
                              % the resolution in both directions. 

CtrlVar.UaSquareMesh.Refine=true; % ensures that the mesh as 90 degree symmetry, otherwise it only has 180 degree symmetry. 

% The mesh generated is a square extending from x=xmin to x=xmax, and y=ymin to y=ymax, subdivided nx times in the
% x-direction, and ny times in the y-direction.
%
% The number of elements generated in this way is: nele= 2*nx*ny
% 
% The size of the elements will be (xmax-xmin)*(ymax-ymin)/(nx*ny), when measured as the leg of an isosceles right triangle.
%
% Note that while the extent of the mesh generated by UaSquareMesh does not require MeshBoundaryCoordinates, if you do
% prescribe MeshBoundaryCoordinates (a good idea), all elements outside of MeshBoundaryCoordinates will then be deleted. This will result
% in a mesh that internally regular, but external boundaries being determined by MeshBoundaryCoordinates.
%
% Furthermore, if 
% 
%  CtrlVar.LocateAndDeleteDetachedIslandsAndRegionsConnectedByOneNodeOnly=true  ; % (default option)
% 
% then all detached element islands and regions of the mesh connected by one node only are deleted. 
%
% All mesh refinements, element deactivation, mesh coarsening, etc are possible and can be combined with the use of the UaSquareMesh.
%
% UaSquareMesh only creates the initial mesh, and internally the rest of the code then simply treats the mesh as any valid FE mesh.  
%
%%

%% Controlling element sizes
% 
% if no adaptive meshing is used then the element size is given by
CtrlVar.MeshSize=10e3;                       % over-all desired element size (however if gmsh is used without adaptive meshing
                                             % only CtrlVar.MeshSizeMin and CtrlVar.MeshSizeMax are used)
                                             % 
CtrlVar.MeshSizeMin=0.1*CtrlVar.MeshSize;    % min element size
CtrlVar.MeshSizeMax=CtrlVar.MeshSize;        % max element size

CtrlVar.MaxNumberOfElements=100e3;           % max number of elements. If #elements larger then CtrlMeshSize/min/max are changed
CtrlVar.MaxNumberOfElementsUpperLimitFactor=1.3;  % if actual number of elements is larger than CtrlVar.MaxNumberOfElements by this factor
                                                  % the domain is re-meshed by modifying MeshSizeMin 
CtrlVar.MaxNumberOfElementsLowerLimitFactor=0.0;
% Note that the `MeshSize' part of the names of these variables is possibly somewhat
% misleading. These variables relate to the size of the elements not the overall
% size of the computational mesh (which is determined by
% MeshBoundaryCoordinatates).

%% Options related to the Ua mesh structure variable MUA
CtrlVar.MUA.MassMatrix=true ;       % true if the mass matrix is to be computed and stored as a part of MUA
CtrlVar.MUA.StiffnessMatrix=false ;  % true if the stiffness matrices is to be computed and stored as a part of MUA
CtrlVar.MUA.DecomposeMassMatrix=true;
CtrlVar.CalcMUA_Derivatives=1;
CtrlVar.FindMUA_Boundary=1;
CtrlVar.MUA.AssemblyPattern.uv=true;
CtrlVar.MUA.AssemblyPattern.uvh=true; 
CtrlVar.MUA.AssemblyPattern.h=true;     % (31 Oct 2026) assembly pattern for the h assembly (MassContinuityEquationAssembly.m), see AssemblyPatternCache.m
%% Pos. thickness constraints,          (-active set-)
% A minimum ice thickness can be enforced in different ways using the following methods:
%  1) `reset method' : simply resetting the thickness to min thickness at node where thickness is less than a prescribed value.
%  2) `active-set' method.
%  3) `thickness-penalty' method
%
% The active-set method is the preferred option and is arguably the only correct way of enforcing min ice thickness.
% The active-set method should therefore be used whenever possible. However, in some cases the active set method does not
% converge, in which case options 1) or 3), or combinations thereof, must be used.  If the differences between approach 1)
% and 2) are small, then using 1) allows for shortest computation times
%
% The thickness-penalty method introduces a fictitious surface mass balance term. The thickness-penalty method can be used on
% its own, but should primarily be used in combination with the active-set method to improve convergence.
%
% The default approach is to use the active set method, in combination with a thickness penalty term. 
%
% As described below, the thickness penalty term has some tunable parameters. It might generally be good to select these
% parameters in such a way that the number of nodes in the active set is not too large.
%
%
CtrlVar.ThickMin=1;                      % minimum allowed thickness without (potentially) doing something about it

% reset method, option 1
CtrlVar.ResetThicknessToMinThickness=0;  % set to 1 to reset thickness values less than ThickMin to ThickMin at each time step (Option 1, not recommended)
CtrlVar.ResetThicknessInNonLinLoop=0;    % if true, thickness in the non-linear iteration of the uvh implicit approach
                                         % is set to zero, provided CtrlVar.ResetThicknessToMinThickness is also true (usually not a good idea)

% smooth floor on the thickness in the geometrical closure, used when b and h are calculated from s, B and S (CtrlVar.Calculate.Geometry="bh-FROM-sBS", as in
% B inversions), see Calc_bh_From_sBS.m and ThicknessFloor.m. The thickness returned is then always larger than ThickMin, which means that the thickness
% reset in uv.m (Option 1) is not triggered by the geometry calculated there.
CtrlVar.ThickMinWidthRelative=0.05;     % width of the smooth floor in units of CtrlVar.ThickMin (the floor adds about 0.7 times this width at ThickMin). Set to 0 to switch the floor off.


% active-set method, option 2
CtrlVar.ThicknessConstraints=1;             % set to 1 to use the active-set method (Option 2 above, and the recommended option).
                                            % Note: A better name for this field might be: CtrlVar.ActiveSet.On


CtrlVar.ThicknessConstraintsItMax=10  ;     % maximum number of active-set iterations.
                                            % if the maximum number of active-set
                                            % iterations is reached, a warning is given,
                                            % but the calculation is not stopped. (In many
                                            % cases there is no need to wait for full
                                            % convergence of the active-set method for
                                            % each time step.)
                                            %
                                            % If set to 0, then the active set is updated
                                            % once at the beginning of the uvh step, but
                                            % no iteration is done.
                                            %
                                            % In many cases, such as long transient runs,
                                            % performing only one iteration per time step
                                            % is presumably going to be OK.
                                      
                                            
                                            

CtrlVar.MaxNumberOfNewlyIntroducedActiveThicknessConstraints=1000 ; % In any active-set iteration, this is the maximum number of added new constraints at each active-set update. 

                                                                 
CtrlVar.ActiveSet.ExcludeNodesOfBoundaryElements=false;             % This implies that the nodes of all boundary elements are not included in the active set.
CtrlVar.ActiveSet.EarlyExitOnNegativeThickness=true;   % (14 Oct 2026) If true, the uvh iteration is ended early if free (not constrained) nodes have
                                                        % non-positive thickness in two consecutive iterations, and the active set is updated. The
                                                        % momentum equations are then locally ill-posed and the iteration typically stagnates.
CtrlVar.ActiveSet.EarlyExitThickness=0;                 % (14 Oct 2026) thickness threshold for this early exit
CtrlVar.ActiveSet.PredictiveActivation=true;           % (14 Oct 2026, default true since 14 Oct 2026) If true, nodes where the explicit estimate of h at the end of the time step
                                                        % is at or below ThickMin (and h at the start above ThickMin) are activated at the start of the time step
CtrlVar.ActiveSet.PredictiveActivationMargin=0;         % (14 Oct 2026) only nodes predicted to be at least Margin*ThickMin below ThickMin are activated
CtrlVar.ActiveSet.ActivationTolerance=1e-3;             % (14 Oct 2026) Free nodes are only activated if h<ThickMin*(1-ActivationTolerance). Nodes within
                                                        % this tolerance are accepted as they are. This is the tolerance on primal feasibility (the constraint
                                                        % h>=ThickMin), and the counterpart of ReleaseAlpha, which is the tolerance on dual feasibility (the sign of
                                                        % the multipliers). Both are expressed as a fraction of ThickMin, and have the same default value.
CtrlVar.ActiveSet.ReleaseAlpha=1e-3;                    % (14 Oct 2026; 31 Oct 2026: see ReleaseRule) A constrained node is only released once, without the constraint,
                                                        % the ice there would have thickened by more than ReleaseAlpha*ThickMin since it became constrained (ReleaseRule="cumulative"),
                                                        % or within the time step (ReleaseRule="per-step"). With ReleaseAlpha=0 (the previous
                                                        % default) nodes are released as soon as the multiplier has the wrong sign, which in some
                                                        % applications (eg Greenland) leads to many releases of nodes whose multipliers are only
                                                        % negative at round-off level, and that then immediately fall below ThickMin again.
                                                        % PredictiveActivation should only be used together with ReleaseAlpha>0.
CtrlVar.ActiveSet.ReleaseRule="cumulative";             % (31 Oct 2026) "cumulative": the thickening suppressed by the constraint is accumulated over time steps
                                                        % (F.hSuppressedThickening, see UpdateSuppressedThickening.m), and the node is released once it exceeds
                                                        % ReleaseAlpha*ThickMin. This does not depend on the time step, and ice-free areas grow under any positive
                                                        % accumulation. "per-step": the previous rule (thickening within one time step), which suppresses
                                                        % accumulation rates below ReleaseAlpha*ThickMin/dt, increasingly so for small time steps.
                                                                    % The argument for doing this, is that the boundary elements are typically down stream of flow, and if they are not then
                                                                    % thickness is usually prescribed directly.
CtrlVar.ActiveSet.ReleaseCriterion="discrete";                         % (8 Oct 2026) Criterion for releasing active thickness constraints:
                                                                       %   "discrete" : sign of the discrete reaction L'*lambda at the node (recommended)
                                                                       %   "consistent-mass" : sign of the reaction mapped to a nodal field with the
                                                                       %      inverse of the consistent mass matrix (previous approach, prone to cycling).
CtrlVar.ActiveSet.DeferReleases=false;                  % (25 Oct 2026) If true, an active-set update that only releases nodes (no activations) after a converged uvh
                                                        % solve is not followed by a further solve within the time step. The solution of the last solve (with these
                                                        % nodes still at ThickMin) is accepted, and the nodes are released at the start of the next time step.
                                                        % Activations are always followed by a further solve, so h>=ThickMin is still enforced in each time step;
                                                        % only the sign condition on the multipliers lags by one time step. Only used in uvhRootFinding.m (-uvh-).
CtrlVar.ActiveSet.DeferReleasesMaxThickening=inf;       % (25 Oct 2026) Releases are only deferred if, for all released nodes, the estimated thickening within the time
                                                        % step (-ah*dt, see ActiveSetUpdate.m) is less than DeferReleasesMaxThickening*ThickMin.

% Note: A sensible paring of DeferRelease and DeferReleasesMaxThickening is 
%
% CtrlVar.ActiveSet.DeferReleases=true; 
% CtrlVar.ActiveSet.DeferReleasesMaxThickening=1; 
%
% This is a candidate for a new default option


% thickness penalty, option 3
CtrlVar.ThicknessPenalty=false;                                     % set to true for using penalty term (can be used in combination with the active set method).
                                                                    % (Note: changed to true as the default option on 1-Oct-2026, and back to false on 9-Oct-2026.
                                                                    % With the improved active-set method, ie the discrete release criterion, locking of released
                                                                    % nodes that are again below ThickMin, and the cycle fix, the active set alone converges reliably.
                                                                    % In tests (Greenland nx50 and nx100 over 1 and 10 years, RadialIceCap) runs without the penalty
                                                                    % were up to 40% faster, as the penalty increases the number of Newton iterations and thereby
                                                                    % reduces the time step, and the penalty created an artificial thin-ice layer (up to about 10 m)
                                                                    % in areas that are otherwise held at ThickMin by the active set.)

                                                                    
CtrlVar.ThicknessPenaltyMassBalanceFeedbackFunction="SoftPlus";      %The functional form of the penalty term
                                                                    % The options are: "SoftPlus", "exponential", "polynomial" 
CtrlVar.MustBe.ThicknessPenaltyMassBalanceFeedbackFunction=["SoftPlus","exponential","polynomial"]; 

%% Thickness penalty term based on the SoftPlus function  (recommended option)
% For
%
%    CtrlVar.ThicknessPenaltyMassBalanceFeedbackFunction="SoftPlus";   
%
% the penalty term has the form 
% 
% 
% $$ y = \frac{K l}{2} \, \ln \left ( 1+e^{-2(h-hmin)/l} \right ) $$
% 
%
% where K and l are parameters, and hmin=CtrlVar.ThickMin+delta with delta=max(ThickMin,deltaAbs) (see below).
%
% (9 Oct 2026) The penalty is a mass-balance RATE, ie K has units of 1/time (1/yr if time is in years). For hmin-h >> l the penalty
% is approximately K*(hmin-h), so at h=ThickMin it supplies a mass-balance rate of about K*delta. A node is held above ThickMin by
% the penalty alone if
%
%    theta*K*delta > |a|max          (theta=CtrlVar.theta)
%
% where |a|max is the magnitude of the most negative mass balance. Otherwise the active set (CtrlVar.ThicknessConstraints=1) takes
% over. Between 31 Aug and 9 Oct 2026 K was scaled with 1/dt (a per-time-step penalty). This was reverted, see
% ThicknessPenaltyMassBalanceFeedback.m.
%
% l should be small compared to delta. (9 Oct 2026) By default (l=NaN) l is calculated at runtime as l=lRel*delta, ie from the
% value of ThickMin set in the input file. With lRel=0.1 the penalty is in its linear range at h=ThickMin. If l is set explicitly,
% that value is used (a warning is given if l>delta/2).
%

CtrlVar.ThicknessPenaltyMassBalanceFeedbackSoftPlus.l=NaN;      % NaN: l=lRel*delta, calculated at runtime
CtrlVar.ThicknessPenaltyMassBalanceFeedbackSoftPlus.lRel=0.1;
CtrlVar.ThicknessPenaltyMassBalanceFeedbackSoftPlus.K=100;     % rate, units 1/time

% (8 Oct 2026) The SoftPlus penalty is centred at hmin=ThickMin+delta, with delta=max(ThickMin,deltaAbs). For ThickMin>=deltaAbs this
% is the previous hmin=2*ThickMin, but hmin does not collapse to zero for ThickMin=0. The penalty then starts to act above ThickMin
% and does some of the work the active-set method would otherwise have to do.
CtrlVar.ThicknessPenaltyMassBalanceFeedbackSoftPlus.deltaAbs=0.1;

% (8 Oct 2026) If true, the penalty is applied as a lumped nodal term (see uvhMatrixAssembly.m) that depends only on the nodal thickness,
% and nodes with thickness boundary conditions or active thickness constraints are excluded. If false, the penalty is evaluated at
% integration points, and elements containing h-constrained nodes are excluded. The nodal option is only implemented for the uvh solver.
CtrlVar.ThicknessPenaltyNodal=false;

%% Thickness penalty term based on the exponential function (not recommended, use softplus instead)
%
% For
%
%    CtrlVar.ThicknessPenaltyMassBalanceFeedbackFunction="Exponential";   
%
% the penalty term has the form 
% 
% %% K*exp(-(h-hmin)/l) %%
%
% where K and l are parameters, and hmin=CtrlVar.ThickMin
%
% Reasonable values for K and l are:
%
%    l=CtrlVar.ThickMin/10
%
% and K set so that K exp(hmin) is reasonably large compared to typical mass balance values
%
CtrlVar.ThicknessPenaltyMassBalanceFeedbackExponential.K=10;
CtrlVar.ThicknessPenaltyMassBalanceFeedbackExponential.l=CtrlVar.ThickMin/10;

%% Thickness penalty term based on polynomials   (not recommended, use softplus instead)
%
%    CtrlVar.ThicknessPenaltyMassBalanceFeedbackFunction="polynomial";   
% 
% additional mass-balance term, ab, added has the form:
%
% $$a^{\star} = a_1 (h-h_{\min}+ a_2 (h-h_{\min})^2 + a_3 (h-h_{\min})^3 $$
%
% which is added at integration points where  h<hmin.
                                                                    %
CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffLin=1000;           % a1 in the equation for the additional mass balance term 
CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffQuad=0;             % a2 in the equation for the additional mass balance term 
CtrlVar.ThicknessPenaltyMassBalanceFeedbackCoeffCubic= 0;           % a3 in the equation for the additional mass balance term 
                                                                    % The term is only applied at integration points where h < hmin. 
                                                                    %
                                                                    %
                                                                    % Note: The sign of these parameters is immaterial
                                                                    % as internally it is modified to ensure that this
                                                                    % always results in the melting of ice.
                                                                    %
                                                                    % The "Thickness Penalty" option can be used in combination with the "Thickness Constraints" option, 
                                                                    % and this may possibly
                                                                    % improve convergence and may reduce the number of active-set updates required.


                                                 
                                                 


%% Advance/Retreat mesh and automated activation/deactivation of elements
% This option allows for deactivation/activation of elements based on ice thickness.
%
% Note: this is now an outdated approach, used the more general Adapt Mesh options below.
%
% A `background' FE mesh is required. In most cases this background FE mesh will simply be the initial FE mesh
% used at the start of the calculation.
% For advancing glaciers this option must be combined with the active-set method (set CtrlVar.ThicknessConstraints=1)
%
% Note: When combined with the active-set method
% then CtrlVar.ThickMinDeactivateElements must be >= CtrlVar.ThickMin.
% It is usually good for this value to be slightly larger than CtrlVar.ThickMin
% Nodes are only included in the active set if thickness at a node < CtrlVar.ThickMin.
% If CtrlVar.ThickMinDeactivateElements>CtrlVar.ThickMin elements will be eliminated
% before all nodes of that element have (potentially) been included in the active set.
% This reduces somewhat the number of nodes in the active set from what it would otherwise be
% if CtrlVar.ThickMinDeactivateElements=CtrlVar.ThickMin.
%
% Note: Elements are only inactivated if ALL nodes have thickness <CtrlVar.ThickMinDeactivateElements
% Elements are activated once at least one of the nodes leaves the active set. It is therefore
% possible to have a new element where some of the nodes have thickness larger than CtrlVar.ThickMin.
% but less than CtrlVar.ThickMinDeactivateElements.
CtrlVar.FEmeshAdvanceRetreatBackgroundMeshFileName='BackgroundMeshfile.mat'; % This file is needed for the advance/retreat option
                                                                             % It must contain the variable `MUA_Background'
                                                                             
CtrlVar.ThickMinDeactivateElements=1.01*CtrlVar.ThickMin;% Elements where thickness at all nodes is less than this value are deactivated
CtrlVar.SelectElementsToDeactivateAlgorithm=1; % (1|2)  There are two different methods implemented for selecting
                                                % elements to be deactivated in conjunction with the FEmeshAdvanceRetreat option:
                                                % 1: Eliminate an element if none of the nodes of that element belong to an element
                                                %    where any of the nodal thicknesses are greater than CtrlVar.ThickMinDeactivateElements
                                                % 2: Eliminate elements where all the nodes are less or equal to CtrlVar.ThickMinDeactivateElements
                                                % Method 1 eliminates less (or equal) number of elements than Method 2.
                                                % Method 2 is OK for retreating cases and some advancing cases but can fail                                             
                                                % if the advance is `too quick'.

CtrlVar.MinSurfAccRequiredToReactivateNodes=0;  % If surface accumulation is larger than this, then a node is considered to have positive ice thickness
                                                % and is not eliminated.  This is important in cases where, for example, with time the ELA drops down below 
                                                % the top of a mountain peak that is not included in the current FE-mesh.
                                                % This allows for the formation of new isolated glaciated areas.
                                                % Although the default value is zero, it is presumably better to set this to a small positive value.

CtrlVar.UpdateMUAafterDeactivating=1; 
%% Uniform global mesh refinement
% Mesh can be refined at a start of a run or the start of a restart run by subdividing all triangles into four
% can be useful, for example, for an error estimation
CtrlVar.RefineMeshOnRestart=0;
CtrlVar.RefineMeshOnStart=0;
%% Adaptive mesh refinement
%
% There are two different types of mesh refinement
%
% *         local
% *         global
%
% Two different local mesh refinements are implemented
%
% *         red-green
% *         newest vertex bisection
%
% The mesh refinement method is selected by setting the value of string variable
%
%   CtrlVar.MeshRefinementMethod
%
% accordingly. 
%
% Possible values for 
%
%   CtrlVar.MeshRefinementMethod
%
% are
% 
% *         'explicit:global' 
% *         'explicit:local:red-green'
% *         'explicit:local:newest vertex bisection';
%
%
%
% Mesh refinement (both global and local) is switch on by the variable
%
%   CtrlVar.AdaptMesh
%
% So unless 
%
%   CtrlVar.AdaptMesh=1
%
% no mesh-refinement is done. 
%
% Note that none of the options listed below related to mesh refinement are
% used unless CtrlVar.AdaptMesh is set to true.
%
% 
%
%
%
% Remeshing can be based on one or more of the following
% relative refinement criteria:
%
% *         '|dhdt|'
% *         'dhdt gradient'
% *         'dhdt curvature'
% *         'thickness gradient'
% *         'thickness curvature'
% *         'upper surface gradient';
% *         'lower surface gradient';
% *         'flotation'
% *         'effective strain rates'
% *         'effective strain rates gradient';
%
% These (relative) criteria can be combined.
%
% The refinement criteria are specified by setting the variable
%
%   CtrlVar.ExplicitMeshRefinementCriteria
%
% Possible values are listed and explained in more detail below. 
%
% One can also specify directly the desired element sizes (explicit:global
% option) or the elements to be refined (explicit:local option), using the user
% m-file 
% 
%   DefineDesiredEleSizes.m
%
% Note: Adapt meshing can only be done in a combination with a forward run.
% Adapt meshing can not be done in an inverse run. Usually before starting with
% an inverse run you may find it useful to do a number of forward (time
% independent) forward runs and use those to optimize the mesh prior to start of
% any inverse runs.
%
% In addition to the above listed relative refinement criteria, one can also
% specify one type of an absolute mesh criterion based on distance from grounding
% lines.
%
% The desired sizes of elements within a given distance from any grounding lines
% can be specified through CtrlVar.MeshAdapt.GLrange
%
% CtrlVar.MeshAdapt.GLrange is an n x 2 array. Each value pair in every line
% specifies a distance from the grounding line and the desired element size
% within that distance. For example setting
%
%   CtrlVar.MeshAdapt.GLrange=[5000 1000];
%
% specifies that all elements located within 5000 meters should be 1000 m large (here
% assuming the distance unit is meters) if all elements.
%
% And setting
%
%   CtrlVar.MeshAdapt.GLrange=[5000 2000 ; 1000 500  ; 250 50];
%
% specifies that elements within 5000 meters from the grounding line should be
% at the most 2000 meters large, those within 1000 m at most 500 m larger, and
% those within 250 m, 50 meters in size. 
%
% If no such grounding-line mesh refinement is to be used, set
%
%   CtrlVar.MeshAdapt.GLrange=[];                                                    
%
% Note: This absolute mesh criterion requires the matlab function rangesearch
% which is a part of the Machine Learning Toolbox.
%
%
%
% There are various re-meshing options and cases to consider:
%
% *Element Activation:* Elements can be de-activated, and previously de-activated elements and can be re-activated. Both
% cases are considered to be a case of _element activation_ .
% 
% An example of an element activation is the option of prescribing an automated de-activation of elements where the level-set
% function is negative when using the level-set method to describe the evolution/position of glacier fronts. This can be
% activated by setting
%
%   CtrlVar.LevelSetMethodAutomaticallyDeactivateElements=true ;
%
% when using the level-set method.  (CtrlVar.LevelSetMethod=true)
%
% 
% Another example of element deactivation is when the user manually deactivates elements. This can be achieved by setting
%
%   CtrlVar.ManuallyDeactivateElements=true;
%
%
% and then specifying which elements are to be de-activated, i.e. removed from the mesh, in
%
%   DefineElementsToDeactivate.m
%
% Note that in this case, element re-activation happens if the user no-longer deletes elements from a region previously
% deleted.
%
% *Mesh Refinement:* An existing mesh can be (locally or globally) refined or coarsened. The type of mesh refinement
% performed is controlled by: 
% 
%   CtrlVar.MeshRefinementMethod
% 
% see further description below.
%
% The desired mesh sizes can be specified directly by the user in:
% 
%   DefineDesiredEleSize.m
%

% 

CtrlVar.AdaptMesh=0;                       % true if mesh adaptation is to be performed, including global mesh refinement, and local mesh refinement and coarsening. 

CtrlVar.ManuallyDeactivateElements=0;      % If true, then the user can directly select elements to be deactivated. This is done in DefineElementsToDeactivate.m
    
% Currently, adaptive meshing is potentially done provided one or more of:
%
%   CtrlVar.AdaptMesh 
%   CtrlVar.ManuallyDeactivateElements 
%   CtrlVar.LevelSetMethodAutomaticallyDeactivateElements
%
% are set to true by the user in DefineInitialInputs.m
%
% time or interval between mesh adaptation is further controlled by: 
%
%   CtrlVar.AdaptMeshRunStepInterval=1 ; % Run-step interval between mesh adaptation (zero value means this condition is always true)
%   CtrlVar.AdaptMeshTimeInterval=0    ; % Time interval between between mesh adaptation (zero value means this condition is always true)
%
% see further description below. 

CtrlVar.MeshRefinementMethod='explicit:global';    % can have any of these values:
                                                   % 'explicit:global' 
                                                   % 'explicit:local:red-green'
                                                   % 'explicit:local:newest vertex bisection';
                                                   
CtrlVar.MustBe.MeshRefinementMethod=["explicit:global","explicit:local:newest vertex bisection","explicit:local:red-green",...
    "start with explicit:global in the very first run step, afterwards do explicit:local:newest vertex bisection"];
                                                   
%  
% `explicit:global' implies a global remeshing of the whole domain. This is a
% very flexible approach  allowing for both increasing and decreasing mesh
% resolution. 
%
% 'explicit:local' implies a local adaptive mesh refinement obtained
% by splitting individual triangles up into four sub-triangles. This is often a
% very elegant way of refining the mesh, but does not allow for subsequent mesh
% coarsening.
%
%

% Sometimes when deactivating elements, one ends with isolated elements that are either not connected to the rest of the mesh, or
% only connected by one node. If those elements are afloat, it is generally better to get rid of the altogether.  As so many Ua
% users are working with ice shelves/sheets, by default such isolated element groups are eliminated. However, it is possible that
% in some cases this is not the desired behaviors, in which case this option needs to be disabled by setting the flag to false.
%
% See the documentation in LocateDetachedIslandsAndRegionsConnectedByOneNodeOnly.m for further information.

CtrlVar.LocateAndDeleteDetachedIslandsAndRegionsConnectedByOneNodeOnly=true;
CtrlVar.LocateDetachedIslandsAndRegionsConnectedByOneNodeOnly="-Islands-OneNodeOrLessConnections-" ;

% More control over how many detached element islands are kept, and how many nodes they must contained can be achieved by setting: 
CtrlVar.MinNumberOfNodesPerIslands=1 ;  %    A separated mesh region (i.e. an island) will only be contained if it contains at least this number of nodes
CtrlVar.MaxNumberOfIslands=1 ;          %    A maximum number of separated mesh regions to be kept in the computational mesh
% By default only one element island is kept. This might be fine in many simulations involving ice sheets, but would not be a good
% approach when, for example, simulating a group of glaciers. 

%% Calving :  including Level Set Method
%
% When using the level-set method, the calving fronts can evolve dynamically. The initial position of the calving fronts, and
% the calving law are defined by the user in 
% 
%   DefineCalving.m
%
% The level-set method involves solving the level-set equation:
% 
% $$\partial_t \varphi + (\mathbf{v}-\mathbf{c}) \cdot \nabla \varphi =0  $$
% 
%
% where $\varphi$ is the level-set function. Those familiar with continuum mechanics will recognize this as an evolutionary
% equation for the scalar filed $\varphi$ traveling with the velocity $(\mathbf{v}-\mathbf{c})$
% 
% Here
%
% $$\mathbf{c} = \hat{\mathbf{n}} \, c = 0$$
% 
% is the calving velocity, the scalar $c$ is the calving rate, and $\hat{\mathbf{n}}$  a unit normal to the calving front. 
%
% The general idea behind the method is to set the the initial position of the calving front to be the zero contour lines of the
% level set function $\varphi$, at the start of the run. The level-set function, $\varphi$, is then evolved over time, and the
% location of the calving front at later times is then reconstructed by finding the zero contour line of $\varphi$. 
%
% Upstream of the calving front we have
%
% $$\varphi(x,y,t) > 0 $$
%
% and downstream
%
% $$\varphi(x,y,t) < 0 $$
%
% The normal $\hat{\mathbf{n}}$ can then be expressed as
%
% $$\hat{\mathbf{n}} = \frac{\nabla \varphi}{\| \nabla \varphi \|} $$
%
%
%
% The level set function is a field of F, ie  $\varphi$=F.LSF
%
% Remember that F.LSF is a field and is defined over all nodes of the mesh, ie it is not a line or a collection of lines.
%
% The calving fronts locations are calculated by calculating the zero-levels (zero value contour lines) of F.LSF.
%
% The user initializes the level-set, ie F.LSF, by setting F.LSF < 0 downstream of calving fronts, and F.LSF > 0 upstream of
% calving fronts in DefineCalving.m. If a node happens to be exactly at a desired calving front location set F.LSF=0 over
% those nodes.
%
% One simple use of the level-set is simply to prescribe the level-set directly at any given time. This option can be
% selected by setting
%
%   CtrlVar.LevelSetMethod=true; 
%   CtrlVar.LevelSetEvolution="-prescribed-"  ;
%
% When using this option, the user can prescribe the calving front locations by setting F.LSF accordingly. In general, this
% only needs to be done if F.LSF=[] at entry to the DefineCalving.m or if the user wants to change F.LSF from its previous
% value.  Note that when mapping LSF to a new mesh when using this option (ie when  the new
% CtrlVar.LevelSetEvolution="-prescribed-") F.LSF is defined by call to DefineCalving.m and is set to empty ahead of this
% call (F.LSF=[]).  It is the responsibility of the user to define F.LSF in DefineCalving.m whenever F.LSF=[] at entry.
% 
%
% To evolve the calving fronts dynamically based on a calving law
% 
%
%   CtrlVar.LevelSetMethod=true; 
%   CtrlVar.LevelSetEvolution="-By solving the level set equation-" ;
%
% The calving rate
%
%   F.c
%
% can then be defined in 
% 
%   DefineCalving.m  
% 
% Again, remember that the calving rate, F.c, is a field just like F.LSF and defined
% everywhere within the domain.  
% 
% To, for example, define a calving rate that is directly proportional to ice thickness, set
%
%   F.c=F.h
%
% and if calving is a linear function of cliff height set
%
%   F.c= k*CliffHeight
%
% where, for example, 
%
%   CliffHeight=min((F.s-F.S),F.h).*F.rho./1000;  
% 
% and k is some number.
%
%
% If the calving rate is a function of the gradients of the level-set, the calving rate must be defined at the element
% integration points using
%
%
%   [c,dcddphidx,dcddphidy]=DefineCalvingAtIntegrationPoints(UserVar,CtrlVar,dphidx,dphidy,F) 
%
% which provies dphi/dx and dphi/dy where phi is the level-set function
%
% This is, for example, required if the calving rate is a function of velocities normal to the calving front.
%
% The user must then also return derivatives of the calving rate, c, with respect to x and y derivatives of the level set,
% ie 
% 
% $$\frac{dc}{d (d \phi/dx)}$$
%
% $$\frac{dc}{d (d \phi/dy)}$$
% 
% More details are provided in the UaCompendium
%
CtrlVar.LevelSetMethod=0; 
CtrlVar.LevelSetMethodTest=0;  %  

CtrlVar.LevelSetEvolution="-prescribed-"  ; % "-prescribed-", "-By solving the level set equation-" 
CtrlVar.LevelSetPhase="" ; 


% To ensure ice thickness downstream of the calving front (ie zero line of the level set function) is small, several
% approaches can be used. These are quite similar to the implementation of the min ice thickness.
%
% Three methods are possible: 1) reset thickness, 2) active-set approach , 3) mass-balance feedback
%
% The recommended option is to use 3), consider using 2) and 3) together, but never to use 1).
%
%
% The key advantage of using the active-set approach, ie method 2), is that then the calving fronts are sharp and thicknesses
% downstream of the calving front are guaranteed to be at min thick as they should. But this sharp transition in thickness
% can come at the cost of shorter time steps.
%
% The mass-balance feedback method, ie method 3), will not give sharp calving fronts and the thickness downstream
% of the calving front will in general go down to the min thickness over some distance. This distance can be shortened by
% increasing the mass balance feedback, which can be done by making the parameters
% 
%   CtrlVar.LevelSetMethodMassBalanceFeedbackCoeffLin 
%   CtrlVar.LevelSetMethodMassBalanceFeedbackCoeffCubic
%
% more negative. But again if the calving fronts become very sharp, we have the same risk of smal time steps as with
% the active-set method.
%

% (7 Dec 2026): New default for "getting rid" of the ice downstream of the calving front it to use the thickness constraints
% (active-set method) alone. Previously, it was using both the thickness constraints and automatically apply mass balance feedback
% as well. The new default is conceptually simpler and numerically robust. 

CtrlVar.LevelSetMethodThicknessConstraints=true;           % 1) This uses the active-set method, done as a part of the active set approach.
                                                           % Note: For this be used one must also set  CtrlVar.ThicknessConstraints=1  


CtrlVar.LevelSetMethodAutomaticallyApplyMassBalanceFeedback=false; % 2) Here an additional mass-balance term, ab,  on the form:
                                                               %         ab =  a1*(h-hmin)+a3*(hint-hmin).^3)
                                                               % is added. This is quite similar to the "penalty method", 
                                                               % but the thickness  penalty method does not have to be activated as
                                                               % well (ie no need to set  CtrlVar.ThicknessPenalty=1;  as well).
CtrlVar.LevelSetMethodMassBalanceFeedbackCoeffLin=-1;          % a1 in the above equation for ab. By increasing (greater negative) the value, 
                                                               % the time it takes to melt the ice downstream of the calving front is reduced.
                                                               % Experience from modeling Greenland and Antarctica (using units
                                                               % year and meters) suggest using -10 as a value, ie the default
                                                               % value might be on the lower side.
CtrlVar.LevelSetMethodMassBalanceFeedbackCoeffCubic=-0; 
% a3 in the above equation for ab.

% (13 Oct 2026) CtrlVar.LevelSetMinIceThickness has been removed. Downstream of calving fronts the ice thickness is set to CtrlVar.ThickMin.

% Optionally, AGlen can be set to some prescribed, usually small, value downstream of all calving fronts.
CtrlVar.LevelSetDownstreamAGlen=nan;                      % Since the value is here set to nan, there AGlen will NOT be modified
% CtrlVar.LevelSetDownstreamAGlen=10*AGlenVersusTemp(0);  % Here AGlen will be set to this numerical value downstream of all
                                                          % calving fronts. This will be done automatically and replaces 
                                                          % any values defined by the user in DefineAGlen.,

CtrlVar.LevelSetDownstream_nGlen=nan;                      % Since the value is here set to nan, there AGlen stress exponent will NOT be modified

% It is possibly to automatically deactivate elements from the uv and the uvh solution based on the value of the level set function.
% This is generally a good idea as this means that possibly large parts of the computational domain can be eliminated, resulting
% in faster solution. 
%
CtrlVar.LevelSetMethodAutomaticallyDeactivateElements=0;                    %
%CtrlVar.LevelSetMethodAutomaticallyDeactivateElementsRunStepInterval=10;   % Note this is no longer used!  now this
                                                                            % interval is controlled by the mesh adapt variables:
                                                                            %
                                                                            % CtrlVar.AdaptMeshInitial 
                                                                            % CtrlVar.AdaptMeshRunStepInterval
                                                                            % CtrlVar.AdaptMeshTimeInterval
                                                                            %
                                                                            % 

CtrlVar.LevelSetMethodSolveOnAStrip=0;
CtrlVar.LevelSetMethodStripWidth=NaN;   % This value is used to define:
                                        % 1) the width of the strip over which the LSF is solved around the zero level,
                                        % 2) the distance downstream of the calving front where elements are deactivated
                                        % Case 1 is only relevant if CtrlVar.LevelSetMethodSolveOnAStrip=true
                                        % Case 2 is only relevant if CtrlVar.LevelSetMethodAutomaticallyDeactivateElements=true



% Here are some numerical parameters and values, generally no need to change.
CtrlVar.LevelSetSolutionMethod="Newton Raphson"; 
CtrlVar.MustBe.LevelSetSolutionMethod=["Newton Raphson","Picard"] ;  
CtrlVar.LSFslope=1;  % This is the desired value of the norm of the gradient of the level-set function. Do not change unless you know exactly what you are doing.
CtrlVar.LevelSetFABCostFunction="p2q2" ; % can be ["p2q1","p2q2","p4q2","p4q4","Li2010"]

CtrlVar.LevelSetFABmu.Value=0.1 ; % This "best" value is a bit uncertain. It is expected to be on the order of unity.
                                  % The value of 0.1 was found by conducting diffusion test for a circular geometry with a circular velocity field.
                                  % It was decided that 1 is a bit too large. Possibly a value of 0.2 could be selected as well.

CtrlVar.LevelSetFABmu.Scale="-u-cl-" ; % can be ["-u-cl-","-ucl-","-constant-"]; 

CtrlVar.LevelSetTestString="" ; 
CtrlVar.LevelSetSUPGtau="taus" ; % {'tau1','tau2','taus','taut'}  

CtrlVar.LevelSetInitialisationMethod="-geo-" ;
CtrlVar.LevelSetInitialisationInterval=inf ; 


CtrlVar.LevelSetFixPointSolverApproach="PTS"  ; %  Solve the diffusion-only equation using pseudo-time stepping 

CtrlVar.CalvingLaw.Evaluation="-node-"  ; % nodal or integration-point evaluation  ["-int-","-node-"] 



CtrlVar.LevelSetInitBCsZeroLevel=true ; % use BCs to fix LSF around the zero level during (re)initialisation
CtrlVar.LSF.C=0;   % consistent/in-consistent assembly (consistent messes up the 2-nd order NR convergence)
CtrlVar.LevelSetMethodEquationForm="scalar";
CtrlVar.LevelSetInfoLevel=1;


CtrlVar.LevelSetPseudoFixPointSolverTolerance=10;
CtrlVar.LevelSetPseudoFixPointSolverMaxIterations=10;

CtrlVar.LevelSetGeometricInitialisationDistanceFactor=10;  % When using a geometrical initialization
                                                           % the (signed) distance to the calving front to each node is calculated.
                                                           % For this purpose the calving front, as described either initially by the user
                                                           % or as calculated as the zero contour of a previous level set, will need to be resampled
                                                           % sufficiently fine. This is done by using a distance (d) that is given fraction of the smallest 
                                                           % element size, as d=sqrt(2*min(MUA.EleAreas))/factor,
                                                           % where factor=CtrlVar.LevelSetGeometricInitialisationDistanceFactor


%% Controlling when and how often mesh is adapted    
%
% There are a few variables that control when and how often the mesh is adapted
%
% One can control the run-step interval between mesh adapt iterations through 
% the variable 
%
%   CtrlVar.AdaptMeshRunStepInterval
%
% One can control how many adapt iterations are performed within a run-step
% through the variables 
%
%   CtrlVar.AdaptMeshIterations 
%   CtrlVar.AdaptMeshUntilChangeInNumberOfElementsLessThan
% 
%
% To enforce adapt meshing ahead of the first runs step only, set:
%
%   CtrlVar.AdaptMeshInitial=1 ; CtrlVar.AdaptMeshRunStepInterval=inf ;
%
% This could, for example, be used to ensure that mesh is only adapted in
% the initial uv (diagnostic) calculation and not during the uvh
% (transient) solve. 
%

CtrlVar.AdaptMeshInitial=1  ;        % remesh in first run-step irrespective of the value of AdaptMeshRunStepInterval


% one can specify how often the mesh is adapted during a run by specifying:
%   a) the number of run-steps, and
%   b) the time interval
% between mesh adaptations.
%
CtrlVar.AdaptMeshRunStepInterval=1 ; % Run-step interval between mesh adaptation (zero value means this condition is always true)
CtrlVar.AdaptMeshTimeInterval=0    ; % Time interval between between mesh adaptation (zero value means this condition is always true)
%
% Mesh adaptation is only done if BOTH are true. 
%
% Example: 
%
% Mesh adaptation every 5th runstep irrespective of time:
%
%      CtrlVar.AdaptMeshRunStepInterval=5 ; CtrlVar.AdaptMeshTimeInterval=0  ;
%  
%   
% Mesh adaptation every second year irrespective of runstep number:
%
%      CtrlVar.AdaptMeshRunStepInterval=0 ; CtrlVar.AdaptMeshTimeInterval=2  ;
%  
%   
% Mesh adaptation every runstep:
%
%      CtrlVar.AdaptMeshRunStepInterval=0 ; CtrlVar.AdaptMeshTimeInterval=0  ;
%  
%   
% Mesh adaptation done only if runstep is a multiple of 5 and time a multiple of 3
%
%      CtrlVar.AdaptMeshRunStepInterval=5 ; CtrlVar.AdaptMeshTimeInterval=3  ;
%  
% Note that this option is unlikely to be what you would ever want. Hence,
% generally specify one of these options to be always true (by setting the
% respective value to 0) so that the other option controls the adapt meshing
% interval. 

CtrlVar.AdaptMeshMaxIterations=1;    % Maximum number of adapt mesh iterations within each run-step.
CtrlVar.AdaptMeshUntilChangeInNumberOfElementsLessThan=0;  
                                
CtrlVar.LocalAdaptMeshRatio=0.25;             % The maximum number of elements subdivided during each local mesh refinement step
                                              % as a fraction of the total number of elements.                              
                                              
CtrlVar.MaxRatioOfChangeInEleSizeDuringAdaptMeshing=5;   % put a strict limit on how much ele sizes change during single
CtrlVar.MinRatioOfChangeInEleSizeDuringAdaptMeshing=1/5; % adaptive meshing step to avoid excessive changes.
                                                         % This does not apply to local mesh refinement where in each adapt step
                                                         % the elements are always only refined, and then always by a factor of two.
%% Mesh refinement criteria

I=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='effective strain rates';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=0.01;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;  % One can turn each refinement criteria on or off by setting this field to true or false, respectively. 


I=I+1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='effective strain rates gradient';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=0.001/1000;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;


I=I+1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='flotation';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=0.001;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;

I=I+1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='thickness gradient';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=0.01;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;

I=I+1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='upper surface gradient';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=0.01;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;


I=I+1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='lower surface gradient';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=0.01;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;


I=I+1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='|dhdt|';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=10;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;

I=I+1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Name='dhdt gradient';
CtrlVar.ExplicitMeshRefinementCriteria(I).Scale=1/1000;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=CtrlVar.MeshSizeMin;
CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).p=[];
CtrlVar.ExplicitMeshRefinementCriteria(I).InfoLevel=1;
CtrlVar.ExplicitMeshRefinementCriteria(I).Use=false;

%% Mesh smoothing 
%
% The finite-element mesh can be `smoothed' to improve the quality of the elements. This options is available for:
% 
% # Global meshing using mesh2d 
% # Local adaptive remeshing using the 'red-green' local mesh refinement option.
% 
% Mesh smoothing is not possible using gmsh (gmsh does it own automated smoothing.)
%
% Mesh smoothing is disabled when using the 'newest vertex bisection' local mesh refinement option.
%
% Note that mesh smoothing is not needed using the 'newest vertex bisection' method, as this method 'preserves' the element quality of the
% original mesh (hence disabled). On the other hand, using the 'red-green' local mesh refinement option, mesh smoothing is usually required to avoid bad quality
% elements (hence on by default).
%
% 

CtrlVar.GlobalAdaptMeshSmoothingIterations=32;  % Maximum number of smoothing iterations when using 'mesh2d'.  
                                                % Set to zero to disable mesh-smoothing with mesh2d
                                                %
CtrlVar.LocalAdaptMeshSmoothingIterations=32;   % Maximum number of smoothing iteration using the 'red-green' local mesh refinement option. 
                                                % Set to zero to disable mesh-smoothing after red-green refinement operation.
%
%   parameters affecting the mesh smoothing operation:
CtrlVar.Smooth2.opts.vtol = +1.0E-02  ;         %  -- relative vertex movement tole-
CtrlVar.Smooth2.opts.iter = CtrlVar.GlobalAdaptMeshSmoothingIterations ; % max. number of smoothing iterations
CtrlVar.Smooth2.opts.disp = +4        ;         %  smoothing verbosity. Set to INF for quiet execution.


                                                         
%% Local mesh refinement around grounding line      
%
%
%
CtrlVar.RefineDiracDeltaWidth=100;
CtrlVar.RefineDiracDeltaOffset=0;
CtrlVar.MeshAdapt.GLrange=[];   % Example (see description above):  CtrlVar.MeshAdapt.GLrange=[5000 2000 ; 1000 500 ; 250 50];                                                 

%% Local mesh refinement around calving front
CtrlVar.MeshAdapt.CFrange=[];   % Example (see description above):  CtrlVar.MeshAdapt.CFrange=[5000 2000 ; 1000 500 ; 250 50];                                                 
%% Parameters affecting the floating mask

% (2 Nov 2026) Grounding-line transition. The grounding-line mask is G=(1+tanh((h-hf)/l))/2, where hf is the flotation thickness and l
% is the transition length, in units of thickness (m). (Previously the mask was written in terms of kH=1/l, CtrlVar.kH; that field is no
% longer used, and defining it gives an error.) In transient uvh and uv-h runs, l is a nodal field (F.lGL), evaluated once per time step
% from the state at its start,
%
%   l = min(lmax, max(lmin, c*dt*|dh/dt|)),
%
% where dh/dt is the rate of thickness change of the previous time step and dt the current time step: the transition is made wide compared
% with the change of thickness over the time step, so that the uvh Newton iteration does not stagnate when the grounding line moves through
% the mesh (see GroundingLineTransitionLength.m). In diagnostic solves and inversions, l=lmin. lmin is also used for the water-depth mask
% and for the nodal mask of the lower surface (Calc_bs_From_hBS.m).
CtrlVar.GroundingLineTransition.lmin=1;     % (m) smallest transition length (replaces 1/CtrlVar.kH)
CtrlVar.GroundingLineTransition.lmax=25;    % (m) largest transition length
CtrlVar.GroundingLineTransition.c=0.5;      % (dimensionless) factor on dt*|dh/dt|; c=0 gives l=lmin everywhere
%
% (12 Nov 2026) Rescue of a non-converged uvh solve by increasing the transition length (uvh2NotConvergent.m). If a uvh solve does not
% converge, and integration points lie within the transition of the mask (|h-hf| < k*l at the start of the time step or at the last
% iterate), l is first doubled (at most to lmax, and at most MaxIncreases times) at the nodes of these elements and the solve repeated
% with the same time step. Only if this does not converge is the time step reduced. The increased l is used for the rest of the time
% step only. If ReturnToDefault is true, a final solve with the original l is done, starting from the solution with the increased l, and
% that solution is used if it converges. (The positive feedback between grounding, basal drag and thickness at a group of integration
% points passing through the transition can fold the discrete problem if l is small, so that the Newton iteration does not find the root.)
% The rescue is on by default. If CtrlVar.GroundingLineTransition (or its field Rescue) is set as a whole in the user input, missing
% Rescue fields are filled in with the values below by CtrlVarValidityCheck.m.
CtrlVar.GroundingLineTransition.Rescue.isOn=true;            % increase l before reducing the time step
CtrlVar.GroundingLineTransition.Rescue.k=3;                 % integration points with |h-hf| < k*l are within the transition
CtrlVar.GroundingLineTransition.Rescue.MaxIncreases=5;      % at most this many doublings of l per rescue (1 m -> 2, 4, 8, 16, 25 m)
CtrlVar.GroundingLineTransition.Rescue.ReturnToDefault=true;% after convergence with the increased l, try again with the original l
                %       So if your distance units is meters, the unit of hH is 1/meters.
                %       You must make sure that kH is sufficiently large so that 1/kH corresponds to a (vertical) distance
                %       that is small compared to other distances of interest.
CtrlVar.Hh0=0;  % offset is Heaviside function when calculating GF field

%% Parameters affecting calculation of grounding line
% The grounding line position does not enter any calculations done by a. 
% The grounding line is primarily calculated for plotting purposes.
CtrlVar.GLthreshold=0.5;  % used to define position of GL with respect to the values of the Heaviside function (1 fully grounded, 0 fully floating)
CtrlVar.GLsubdivide=0;    % If 0/false the grounding line is determined based on GL.node values at corners only (using GLthreshold). If 1/true
                          % then all nodal values of 6-node and 10-node triangles are also used. This is done by splitting those into 4 and 9 triangles, respectively

%%
% Grounding/Floating mask
% The grounding/floating mask (GF) can be accessed as F.GF
% By default GF has one field, GF.nodes, with values between 0 and 1. 
% The value 0 indicates that the corresponding node is afloat, and the value 1 that it is
% grounded.
%
% Sometimes it is useful to have additional information about which nodes are strictly
% upstream/downstream of grounding lines. For node to be "strictly afloat" all the nodes of
% all the elements containing that particular node must all be afloat. For example, generally
% ocean-induced melt should only be applied to nodes that are "strictly afloat". 
%
CtrlVar.GroundingFloatingMaskContains="GF nodes only" ; 
CtrlVar.MustBe.GroundingFloatingMaskContains=["GF nodes only","GF nodes and strickly afloat/grounded nodes and elements"];

%% A and C as element or nodal variables
% AGlen and C can be either nodal or element variables.
%
% By default A and C are nodal variables.
%
%
CtrlVar.AGlenisElementBased=0; 
CtrlVar.CisElementBased=0;
CtrlVar.AutomaticallyMapAGlenBetweenNodesAndEleIfEnteredIncorrectly=1;


%% Adaptive Time Stepping Algorithm (ATSA)   (adapt time step) (automated time stepping)
% The adaptive-time-stepping algorithm is based on the idea of keeping the number of non-linear iterations
% close to a certain target (CtrlVar.ATSTargetIterations).
% This is a simple but highly effective method.  However, as the ATSA is not based on any kind of error estimates,
% it does not guarantee that errors will not accumulate, etc, and ATSA does not work for linear problems.
%
% The main idea is to aim at a time step that limits the number of non-linear iteration to a relatively small number.
% If so, then most likely the Newton-Raphson iteration is in the quadratic regime.
% Experience has shown that a target number of iterations (CtrlVar.ATSTargetIterations) within 3 to 5 is good for this purpose
%
% Time step is increased if r<1 where
%
%     r=N/M
%
%   where
%   N is the max number of non-linear iteration over last n time steps
%   M is the target number of iterations
%
%   here
%     M=CtrlVar.ATSTargetIterations
%   and
%     n=CtrlVar.ATSintervalUp
%
%   (N does not need to be specified.)
%
%  Currently the time step is only decreased if either:
%        a) the number of non-linear iterations in last time step was larger than 25
%        b) number of iterations over last n times steps were all larger than 10
%  where n=CtrlVar.ATSintervalDown
%
% There are some further modifications possible:
%  -time step is adjusted so that time interval for making transient plots (CtrlVar.TransientPlotDt) is not skipped over
%  -time step is not increased further than the target time step CtrlVar.ATStimeStepTarget
%  -time step is adjusted so that total simulation time does not exceed CtrlVar.TotalTime
%
%
%
CtrlVar.AdaptiveTimeStepping=1 ;    % Adaptive time stepping
CtrlVar.AdaptiveTimeSteppingMethod="iteration-based";   % (10 Oct 2026) ["iteration-based","error-estimate"], see AdaptiveTimeStepping.m.
                                                        % "iteration-based": time step based on the number of non-linear iterations (AdaptiveTimeSteppingIterationBased.m)
                                                        % "error-estimate" : in addition based on an estimate of the time-discretisation error of h (AdaptiveTimeSteppingWithErrorEstimate.m)
CtrlVar.ATSdtMax=1000.0;           % maximum time step size (ie dt) set by the automated-time-stepping algorithm
CtrlVar.ATSdtMin=1e-6           ;   % minimum time step size (ie dt) set by the automated-time-stepping algorithm
CtrlVar.ATStimeStepFactorUp=1.5 ;   % when time step is increased, it is increased by this factor
CtrlVar.ATStimeStepFactorDown=5  ;  % when time step is decreased, it is decreased by this factor
CtrlVar.ATStimeStepFactorDownNOuvhConvergence=10 ;  % when NR uvh iteration does not converge, the time step is decreased by this factor
CtrlVar.ATSReduceTimeStepAfterAcceptedStagnation=true ;  % (6 Dec 2026) reduce the time step after a uvh solve accepted after stagnating (rForce above the desired,
                                                         % but below the acceptable tolerances), see AdaptiveTimeSteppingIterationBased.m
CtrlVar.ATStimeStepFactorDownAfterAcceptedStagnation=2 ; % (6 Dec 2026) ... by this factor
CtrlVar.ATSintervalUp=5 ;           % number of iterations between considering increasing dt
CtrlVar.ATSintervalDown=3 ;         % number of iterations between considering decreasing dt 
CtrlVar.ATSTargetIterations=7;      % if number of non-lin iterations has been less than ATSTargetIterations for
                                    % each and everyone of the last ATSintervalUp iterations, the time step is
                                    % increased by the factor ATStimeStepFactorUp
                                    % (10 Oct 2026) default changed from 4 to 7. In tests, 7 gave about 40% shorter run times than 4,
                                    % with only small differences in the solution.

                                    % The implicit time-stepping algorithms used in Ua by default are not limited by the CFL condition.
                                    % However, if one sets theta=0, i.e. by setting CtrlVar.theta=0.0 (not recommended!!!) , we get the
                                    % explicit Euler which is (most likely) unconditionally unstable, except that because of the unwinding used
                                    % in the SUPG the algorithm might be stable if dt>CFL (as is the case in finite-difference
                                    % methods using forward Euler with upwinding). 
CtrlVar.ATSEnforceCFL=false  ;      % enforce Courant-Friedrichs-Lewy condition on time step (no need to do this in general as the forward time stepping for theta=1/2 is unconditionally stable). 
                                    % 
CtrlVar.ATSEnforceCFLfactor=1 ;     % If enforcing CFL condition, maximum time step will be factor *v*dt/dx  

% (10 Oct 2026) Parameters of the automated time stepping based on the time-discretisation error, used if
% CtrlVar.AdaptiveTimeSteppingMethod="error-estimate" (see AdaptiveTimeSteppingWithErrorEstimate.m and ATSTimeDiscretisationErrorLimit.m).
% The time step is then also limited such that the estimated local time-discretisation error of the ice thickness per unit time, scaled by
% atol+rtol*|h|, does not exceed one. atol has units of thickness per unit time (eg m/yr), rtol units of 1/time. This requires the
% time-discretisation error estimate (CtrlVar.TimeDiscretisationErrorEstimate.Use), which is switched on automatically, and is only available
% for theta=0.5.
CtrlVar.ATSTimeDiscretisationError.GovernIncreases=true;   % if true, the time step may be increased up to the accuracy-based time step when
                                                         % the convergence of the non-linear iterations is acceptable (otherwise min(dtNewton,dtAccuracy))
CtrlVar.ATSTimeDiscretisationError.ConvergenceCheckSteps=2;   % number of previous time steps over which the number of non-linear iterations
                                                             % must not exceed CtrlVar.ATSTargetIterations for the convergence to be acceptable
CtrlVar.ATSTimeDiscretisationError.atol=0.01;          % m/yr
CtrlVar.ATSTimeDiscretisationError.rtol=0;             % 1/yr
CtrlVar.ATSTimeDiscretisationError.Safety=0.85;
CtrlVar.ATSTimeDiscretisationError.MaxIncrease=2;      % largest increase of the time step (factor) due to this criterion
CtrlVar.ATSTimeDiscretisationError.MaxDecrease=5;      % largest decrease of the time step (factor) due to this criterion
CtrlVar.ATSTimeDiscretisationError.StartTime=-inf;     % the limit is only applied from this time onwards (eg to exclude an initial adjustment period)
CtrlVar.ATSTimeDiscretisationError.MinValidArea=0.1;   % the limit is only applied if the estimate is defined over at least this fraction of the area
CtrlVar.ATSTimeDiscretisationError.InfoLevel=1;
                                    % Setting to 1 limits time step to CFL, and setting it to 2 allows times step twice as large.

CtrlVar.NeverChangePrescribedTimeStep=false ; % Even if adaptive time stepping is not used, the code may still change the time step. 
                                              % For example, if the transient solution does not converge, the time step is automatically reduced.
                                              %
                                              % There might also be some slight rounding of the time step to try to make sure that
                                              %
                                              % time step is an integer  multiple of the output time step (CtrlVar.DefineOutputsDt)
                                              % This can be disabled completely by setting
                                              %
                                              % CtrlVar.NeverChangePrescribedTimeStep=true; 
                                              % 
                                              % This is, for example, possibly a good idea when conducting numerical convergence
                                              % studies with respect to dt.
                                  
%% Mass-balance geometry feedback
% If the mass balance is a function of geometry, an additional non-linearity is introduced to transient runs.
% This non-linearity can be solved in a fully consistent way using the Newton-Raphson method provided the user
% supplies the gradient of the mass balance with respect to thickness.
%
CtrlVar.MassBalanceGeometryFeedback=0;  % If the mass balance depends on geometry then
                                        % setting this parameter to either 1, 2 or 3 has the effect of 
                                        % the mass-balance being updated within the non-linear transient-loop.
                                        % In principle this parameter should always be set to 3, but in practice the
                                        % feedback can often be sufficiently well accounted for by simply updating 
                                        % mass balance at each and every time step (i.e. option 0).
                                        %  
                                        %  0 : no mass-balance geometry feedback considered within non-lin iteration loop 
                                        %      (however, as always, mass balance is updated at each time step)
                                        %
                                        %  3 : Consistent mass-balance feedback algorithm. As option 2, but with 
                                        %      the gradient of the mass-balance with respect to thickness added to the
                                        %      left-hand side of the NR system. Requires the user to supply this gradient through 
                                        %      `DefineMassBalance.m'. Doing so can lead to a drastic reduction 
                                        %      in the number of NR steps required.
                                        %
                                        %  If mass balance depends on geometry then always try to use:
                                        %  CtrlVar.MassBalanceGeometryFeedback=3
                                        %  and then also give dasdh and dabdh as return arguments in DefineMassBalance.
                                        %
                                        %  However, if there is no dependency of the mass balance on geometry, always set
                                        %  CtrlVar.MassBalanceGeometryFeedback=0
                                        %  as doing so avoids calls to DefineMassBalance.m within the non-lin loop.
                                        %

%% Basal melt due to frictional heating (7 Dec 2026)
%
% If CtrlVar.BasalFrictionalMelt.isOn=true, the basal melt rate due to frictional heating at the bed,
%
%   a_w = Fraction * StressToPa * (tau_bx*u_b + tau_by*v_b) / (rho * LatentHeat)     (ice-equivalent thickness per time)
%
% is included in the mass balance (a = a_s + a_b - a_w), evaluated within the uvh assembly at the integration points from the current
% velocities and the basal drag (BasalDrag.m, any sliding law), together with its exact derivatives with respect to u, v and h, which
% enter the uvh Jacobian. The user does not need to (and should not) include this term in DefineMassBalance.m. Floating ice has no
% basal drag and therefore no frictional melt; the grounding-line transition is that of the basal drag. All of the frictional heat
% (times Fraction) is assumed to melt ice, ie a temperate bed is assumed, without geothermal heat flux or conduction into the ice.
% Implemented in the fully implicit uvh solver (-uvh-) and in the h solver of the semi-implicit -uv-h- time integration (vectorised and
% compiled), and in the inverse problem with dh/dt data for A, B and C (gradient and Gauss-Newton Hessian, also compiled; not in the
% curvature terms of the full Hessian). Nodal values for output in F.aw.
CtrlVar.BasalFrictionalMelt.isOn=false ;
CtrlVar.BasalFrictionalMelt.LatentHeat=3.34e5 ;   % latent heat of fusion of ice, J/kg
CtrlVar.BasalFrictionalMelt.StressToPa=1000 ;     % factor converting the stress units of Ua to Pa (default units: stresses in kPa)
CtrlVar.BasalFrictionalMelt.Fraction=1 ;          % fraction of the frictional heat used for melting
CtrlVar.MustBe.MassBalanceGeometryFeedback = [0 3] ;
% (31 Oct 2026) CtrlVar.MassBalance.Evaluation has been removed: the mass balance is always evaluated at the nodes (evaluation at
% integration points, "-int-", is no longer available; see CtrlVarValidityCheck.m).

%% Sea ice/melange                                               
%
% a has some (simple) ice-melange/sea-ice physics that allow for ocean and atmospheric
% drag acting over the floating sections.non-line%
% If used, then the drag parameters are defined in 'DefineSeaIceParameters'
%
CtrlVar.IncludeMelangeModelPhysics=0;


%%

CtrlVar.MeltNodesDefinition='Node-Wise'; %  ('Edge-Wise','Element-wise','Node-Wise')


%% Parallel options:
% 
%
% The parallel profile is not modified within a. Set the properties of the local
% profile through the general MATLAB settings. See the MATLAB manual for further
% information.  For example, to change the number of local workers to 6, one can do the
% following: 
%
%   myCluster = parcluster('local') ;  
%   myCluster.NumWorkers = 6;
%   saveProfile(myCluster)
%
% Consult the MATLAB documentation for further information.
%
% Note: Generally it appears that the parfor option does not speed up the assembly.
%       However, spmd assembly can speed things up significantly. 
%
%       Solving the matrix problem using distributed arrays can lead to some speedup, but the performance gain appears highly
%       problem dependent. Generally for sparse system with very low density (typical for FE problems such as encountered
%       here), the solution is maybe only twice as fast using distributed approach. For full systems, and dense sparse system
%       the gain is greater and shows good scaling properties.
%
% The currently RECOMENDED APPROACH is to leave all parfor option off (ie set to false) and then turn spmd assembly on and
% test the performance in a short run by setting isTest=true, that is set:
% 
%   CtrlVar.Parallel.uvhAssembly.spmd.isOn=true ;        % assembly in parallel using spmd over sub-domain (domain decomposition)  
%   CtrlVar.Parallel.uvAssembly.spmd.isOn=true;          % assembly in parallel using spmd over sub-domain (domain decomposition)  
%   CtrlVar.Parallel.Distribute=false;                   % linsolve NOT done using distributed arrays
%
% As an example, using 8 workers on a domain with 610,000 Elements and 929,000 nodes, using uvh assembly resulted in a
% speedup of about 4.3, and using distributed arrays resulted in a speedup of 1.7. So here the best option would be to set 
% 
%   CtrlVar.Parallel.uvhAssembly.spmd.isOn=true ;        % assembly in parallel using spmd over sub-domain (domain decomposition)  
%   CtrlVar.Parallel.uvAssembly.spmd.isOn=true;          % assembly in parallel using spmd over sub-domain (domain decomposition)  
%   CtrlVar.Parallel.Distribute=true;                    % linsolve is done using distributed arrays
%
%
% 
%
% One can test how much of a speed-up results from using these options by setting:
%
%   CtrlVar.Parallel.isTest=true;                        % Runs both with and without parallel approach, and prints out some information on relative performance. 
%
% Then based on the results of that test, either keep the spmd on or turn off, and set the test option to false.
%
%

CtrlVar.Parallel.uvhAssembly.parfor.isOn=0;      % assembly over integration points done in parallel using parfor
CtrlVar.Parallel.uvhAssembly.spmd.isOn=0;        % assembly in parallel using spmd over sub-domain (domain decomposition)  
CtrlVar.Parallel.uvhAssembly.spmd.nWorkers=[];   % currently used as in internal variable, always set the properties of the parallel pool ahead of running Una

CtrlVar.Parallel.uvAssembly.spmd.isOn=0;         % assembly in parallel using spmd over sub-domain (domain decomposition)  
CtrlVar.Parallel.uvAssembly.parfeval.isOn=0;     % assembly in parallel using parfeval over sub-domain (domain decomposition)  

CtrlVar.Parallel.uvAssembly.spmd.nWorkers=[];  % currently used as in internal variable, always set the properties of the parallel pool ahead of running Una

CtrlVar.Parallel.isTest=false;                 % Runs both with and without parallel approach, and prints out some information on relative performance. 
                                               % Good for testing if switching on the parallel options speeds things up, and by how much.

CtrlVar.Parallel.hAssembly.parfor.isOn=false ; % this is for the SSHEET/SIA implicit transient solution  (which always is with respect to h only)

CtrlVar.Parallel.LSFAssembly.parfor.isOn=0;   

CtrlVar.Parallel.Distribute=false;                      % linear system is solved using distributed arrays. 

CtrlVar.Parallel.BuildWorkers=true;    % internal flag: the worker data for the spmd assembly (MUA.workers) may be built by UpdateMUA.m and CreateMUA.m.
                                       % (31 Oct 2026, previously false, and set to true in Ua2D.m ahead of each uv and uvh solve.) UpdateMUA.m only builds them
                                       % when needed (spmd on, a pool open, and the mesh, element type or pool changed, see MuaWorkersKey.m). AdaptMesh.m sets it
                                       % to false locally, so that no worker data are built for the intermediate meshes.
                                       % Note: is you call the uv/uvh solvers in your own code, you most likely will need to set this flag to true when using parallel assembly. 
                                   


%% Tracers
%
% If required that m-File 'TracerConservationEquation.m' can be used to
% solved the tracer conservation equation for the trace c on the form:
%
%  dc/dt + d (u c)/dx + d (v c)/dy - div (kappa grad c) = a
%
%
% (Note: dc/dt is here the local time derivative, ie not the material
% derivative)
%
% The natural boundary condition is (grad c) \cdot \norm = 0, ie free
% outflow condition
%
% It's possible to use the streamline upwind Petrov--Galerkin method
% (SUPG), also named streamline diffusion finite element method (SDFEM),
% to ensure a stable finite element solution
%
CtrlVar.Tracer.SUPG.Use=1;  
% several different definitions of the SUPG parameter can be used:
CtrlVar.Tracer.SUPG.tau='tau2' ; % {'tau1','tau2','taus','taut'}  
% tau1 : often recommended in textbooks for linear diffusion equations with
%        spatially constant non-zero advection velocity
% taut : dt/2,  'temporal' definition, independent of velocity
% taus : l/(2u) 'spatial definition', independent of time step
% tau2 : 1./(1./taut+1./taus), an 'inverse' average of taus and taut
%
% To plot these different definitions set CtrlVar.PlotSUPGparameter and CtrlVar.doplots both to true (see above).                                                  
%

%%  Phase field fracture
% This is in development, do not use!
CtrlVar.PhaseFieldFracture.Phase="-elastic-"; 
CtrlVar.PhaseFieldFracture.Formulation="-elastic-"; % I think this is a duplication, get rid of later
CtrlVar.PhaseFieldFracture.Gc=1e5;  
CtrlVar.PhaseFieldFracture.l=10e3;
CtrlVar.PhaseFieldFracture.k=1e-3; % regularization parameter
CtrlVar.PhaseFieldFracture.UpdateRatio=0.5;
CtrlVar.PhaseFieldFracture.MaxMeshRefinements=5;   % max number of mesh refinements per phi solve where phi is not updated 
CtrlVar.PhaseFieldFracture.MaxUpdates=100;           % number of updates in phi and Psi
CtrlVar.PhaseFieldFracture.RiftsAre="-thin ice above inviscid water-"; 
CtrlVar.PhaseFieldFracture.isDefineF=false; % this is true when using the drivers, temporary approach 

CtrlVar.PhaseFieldFracture.Video=false;
%%
CtrlVar.fidlog=1;  % unit number for standard output, no need to change.


%% Mapping variables from one FE mesh to another
% Remeshing during a run requires variables to be mapped from the older mesh to
% the new mesh. Both geometrical variables (s, b, S, B) and other calculated
% quantities such as ub, vb, dhdt, etc. need to be mapped.
%
% In a diagnostic run (time-independent run) geometrical variables are defined
% by calls to 'DefineGeometry.m'
%
% In a transient run one can either:
% 
% 
% # calculate s and b from h, B and S  (h is approximately conserved), or
% # calculate h and b from s, B and S  (s is approximately unchanged).
% 
% Which option is used is determined by the variable:
%
CtrlVar.MapOldToNew.Transient.Geometry="bh-FROM-sBS" ; % {"bs-FROM-hBS" ; "bh-FROM-sBS" }
%% 
% When mapping variables using interpolation, either the matlab scattered
% interpolant can be used, or the interpolation is done using the FE form
% functions
%


CtrlVar.MapOldToNew.method="ShapeAndScattered"    ; % This is the new default option as of 2 April 2023.
                                                    % The old method was based on the MATLAB scatteredinterpolant, and it was discovered that this MATLAB function sometimes
                                                    % produced bizarre results for points at the edges of the triangulation. As far as I can see, this is a MATLAB issue and
                                                    % there is noting that can be done about this except using alternative approaches not dependent on the MATLAB interpolant for
                                                    % boundary points of the triangulation. See examples and tests in the UaTest sub-folder "MappingVariablesFromMesh1toMesh2"
CtrlVar.MapOldToNew.Test=false;   %  






%% Internal variables and  temporary testing parameters
%%
CtrlVar.uvhMatrixAssembly.ZeroFields=false;
CtrlVar.uvhMatrixAssembly.Ronly=false;
CtrlVar.uvhMatrixAssembly.CompiledKernel=false;   % (25 Oct 2026) If true, the uvh assembly (uvhMatrixAssembly.m) uses the compiled element-based kernel in
                                                  % UaSource/UaCompiled (MEX files built with MATLAB Coder, parallelised over elements with OpenMP), provided the
                                                  % options and the element type are supported; otherwise the vectorised assembly is used, and the reason is printed
                                                  % once. Results are the same to round-off. Not used within spmd workers (CtrlVar.Parallel.uvhAssembly.spmd.isOn=true).
                                                  % See UaCompiled/README.md.
CtrlVar.uvAssembly.ZeroFields=false;
CtrlVar.uvMatrixAssembly.Ronly=false;
CtrlVar.uvMatrixAssembly.CompiledKernel=false;    % (30 Oct 2026) If true, the uv assembly (uvMatrixAssemblySSTREAM.m) uses the compiled element-based kernel in
                                                  % UaSource/UaCompiled, in the same way as CtrlVar.uvhMatrixAssembly.CompiledKernel for the uvh assembly. This applies
                                                  % to all uv assemblies, including those of the inverse problem (adjoint). Results are the same to round-off.
                                                  % Not used within spmd workers (CtrlVar.Parallel.uvAssembly.spmd.isOn=true). See UaCompiled/README.md.
CtrlVar.hMatrixAssembly.CompiledKernel=false;     % (31 Oct 2026) If true, the h assembly (MassContinuityEquationAssembly.m, used by the uv-h scheme and by
                                                  % MassContinuityEquation.m) uses the compiled element-based kernel in UaSource/UaCompiled, in the same way as
                                                  % CtrlVar.uvhMatrixAssembly.CompiledKernel for the uvh assembly. Results are the same to round-off. Not used if
                                                  % the matrix dFdt is requested (stability analysis). See UaCompiled/README.md.
CtrlVar.InverseMatrixAssembly.CompiledKernel=false;   % (5 Dec 2026) compiled kernels for the blocks of the Hessian of the inverse problem (Jqq, dFuvdA, dFuvdC, ...;
                                                      % see UaCompiled/InverseKernelCompiled.m, built with BuildUaCompiled.m)
CtrlVar.OnlyCalcBasalDragAndEffectiveViscosity=false ;
CtrlVar.DevelopmentVersion=false ; % Internal variable, always set to false
% (unless you want to use some untried, untested and unfinished features....)

CtrlVar.Development.Pre2025uvAssembly=false ; % the uv and uvh assembly was changed slightly in the 2025a version. The previous evaluation and be switch on by setting this flag to true.
CtrlVar.Development.Pre2025uvhAssembly=false ; % the uv and uvh assembly was changed slightly in the 2025a version. The previous evaluation and be switch on by setting this flag to true.

CtrlVar.DebugMode=false;
CtrlVar.Enforce_bAboveB=false ; % Test
CtrlVar.nargoutJGH=[];          % internal variable, do not change
CtrlVar.inUpdateFtimeDerivatives.SetAllTimeDerivativesToZero=0;
CtrlVar.inUpdateFtimeDerivatives.SetTimeDerivativesDowstreamOfCalvingFrontsToZero=0 ;
CtrlVar.inUpdateFtimeDerivatives.SetTimeDerivativesAtMinIceThickToZero=0 ;


CtrlVar.CompareCalculationsOfRatesOfThicknessChanges=false ;  % activates call to CompareCalculationsOfRatesOfThicknessChanges.m which compares dh/dt from the the transient -uvh- solve,
                                                              % with an explicit estimate and implicit estimates using the mass conservation equation alone.


CtrlVar.Try_uv_SolveIf_uvh_SolveNotConvergent=false;


 CtrlVar.uvhMakeInitialIterateFeasible=true; 
 CtrlVar.uvMakeInitialIterateFeasible=true; 
 
 CtrlVar.TestForPosDefAlongNewtonDirection=false;

%% If you want/can use the PARDISO external linear solver, and compiled assembly set:

CtrlVar.LinearSolver.Type="PARDISO";   


CtrlVar.uvMatrixAssembly.CompiledKernel=true;
CtrlVar.uvhMatrixAssembly.CompiledKernel=true;
CtrlVar.hMatrixAssembly.CompiledKernel=true;
CtrlVar.Parallel.uvAssembly.spmd.isOn=false; % the compiled assembly is parallel already
CtrlVar.Parallel.uvhAssembly.spmd.isOn=false;



end


