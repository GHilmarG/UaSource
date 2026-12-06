classdef TestUaCompiled < matlab.unittest.TestCase

    %% Regression test of the compiled assembly (UaSource/UaCompiled), uv, uvh and h, against the vectorised assembly
    %
    %   results=runtests("TestUaCompiled")                                        % all tests, about 35 s
    %   table(results)                                                            % one row per test
    %   results=runtests("TestUaCompiled","ProcedureName","testUvSlidingLaws")    % one group of tests
    %   results=runtests("TestUaCompiled","ProcedureName","testUv*")              % the uv tests only (testUvh*: uvh, testH*: h)
    %
    % What it tests, on a small synthetic state built here (no files needed: grounded and floating ice with a grounding line, a
    % patch where the thickness goes down to about ThickMin, a level-set field crossing the domain, melange fields, and
    % velocities that are not a solution, so that the residuals are not small remainders of cancelling terms):
    %
    % uvh assembly (uvhMatrixAssembly.m), tests testUvh*:
    %   - for each supported option (sliding laws with and without melange, SUPG tau options, thickness penalty functions, thickness
    %     barrier, active-set constraints, level-set and mass-balance geometry feedback, ResetThicknessToMinThickness,
    %     Enforce_bAboveB), element type (linear, quadratic, cubic) and quadrature rule (1 to 33 points), that
    %       * the compiled path is actually used (CompiledAssemblyCheck.m returns ok=true; a silent fallback to the vectorised
    %         assembly would otherwise make every comparison pass), and
    %       * the residual (momentum and thickness rows separately) and the Jacobian agree with the vectorised assembly to
    %         rounding errors (Tolerance, relative to the largest value), for the full and the residual-only assembly;
    %   - the basal drag, effective viscosity and floating mask at the integration points (OnlyCalcBasalDragAndEffectiveViscosity);
    %   - that a quadrature rule outside the compiled range (42 points) falls back to the vectorised assembly, with identical results;
    %   - one implicit uvh time step (uvh.m, Newton-Raphson): the same number of iterations, and the same solution to rounding errors.
%   - (3 Dec 2026) that the uvh Jacobian is consistent with the residual when the mass-balance geometry feedback is on
%     (CtrlVar.MassBalanceGeometryFeedback=3), for both assemblies: Taylor test with TestuvhJacobian.m, a non-linear mass balance a(h)
%     whose nodal derivatives da/dh vary within the elements, and dt=1 so that the da/dh term matters. The remainder must decrease
%     with second order in all blocks. As a check that the test is sensitive, the same test with dabdh=0 (derivative missing) must
%     give first order in the thickness rows.
    %
    % uv assembly (uvMatrixAssemblySSTREAM.m), tests testUv*:
    %   - for each sliding law with and without melange, element type and quadrature rule, that the compiled path is actually used, and
    %     that Ruv, Tint, Fext and Kuv agree with the vectorised assembly to rounding errors, with and without ZeroFields, for the full
    %     and the residual-only assembly; Ruv is a full vector and Kuv is exactly symmetric;
    %   - the fallback outside the compiled range (42 points), with identical results;
    %   - one uv solve (uv.m, Newton-Raphson): the same number of iterations, and the same solution to rounding errors;
    %   - that complex-valued input is an error (not a fallback).
    %
    % h assembly (MassContinuityEquationAssembly.m, 31 Oct 2026), tests testH*:
    %   - for each option (level-set feedback, thickness penalty at integration points and nodal, constrained nodes, mass-balance
    %     geometry feedback), SUPG tau option, element type and quadrature rule, that the compiled path is actually used, and that f0
    %     (a full vector) and K agree with the vectorised assembly to rounding errors, for the full and the residual-only assembly;
    %   - the fallback outside the compiled range (42 points) and when dFdt is requested, with identical results;
    %   - one h solve (MassContinuityEquationNewtonRaphson.m, with thickness penalty, so non-linear): the same number of iterations,
    %     and the same solution to rounding errors;
    %   - that complex-valued input is an error (not a fallback).
%   - (3 Dec 2026) that the h Jacobian is consistent with the residual when the mass-balance geometry feedback is on, for both
%     assemblies: Taylor test with TestHJacobian.m, the same non-linear mass balance and dt=1 as for uvh, on its own and together
%     with the thickness penalty (at integration points and nodal) and the level-set mass-balance feedback. The remainder must
%     decrease with second order; with dabdh=0 (derivative missing) it must drop to first order.
%   - (5 Dec 2026) the compiled kernels of the blocks of the Hessian of the inverse problem (Jqq, dFuvdA, dFuvdC, Fqq, FAA, FCC, FAuv,
%     FCuv; InverseKernelCompiled.m): the same blocks as the vectorised functions, for linear (the _n3i6 variant), quadratic and
%     cubic elements, with adjoint variables and data covariances added to the synthetic state, and the Weertman sliding law.
    %
    % All: that the MEX files are up to date (UaCompiledBuildInfo.m), testBuildInformation.
    %
    % What it does not test: changes to the physics made in the same way in both assemblies (the test checks that the two agree,
    % not that the physics is right).
    %
    % Run it after any change to the kernels (uvElementKernel.m, uvhElementKernel.m, hElementKernel.m) or the other files in UaCompiled, to the
    % functions the kernels compile (see UaCompiledBuildInfo.m, eg BasalDrag.m, SUPGtau.m), or to the vectorised assemblies
    % (uvMatrixAssemblySSTREAM.m, uvhMatrixAssembly.m, uvhAssemblyIntPointImplicitSUPG_v2.m, uvhNodalLoopSSTREAM_v2.m,
    % MassContinuityEquationAssembly.m), and after
    % rebuilding the MEX files.
    %
    % See also: README.md in UaCompiled, BuildUaCompiled, CompiledAssemblyCheck
    %
    % (26 Oct 2026; uv tests added 30 Oct 2026, h tests 31 Oct 2026)
    %%

    properties (Constant)
        Tolerance = 1e-11     % assembly: relative to the largest value of R (momentum and thickness rows separately) and of K
        ToleranceSolve = 1e-9 % one uv solve or uvh time step: relative difference of h, ub, vb
    end

    properties (TestParameter)
        SlidingLaw = {"Weertman","Budd","Coulomb","Tsai","Cornford","Umbi","Joughin"}
        Melange = struct("withoutMelange",false,"withMelange",true)
        TauOption = {"tau1","tau2","taus","taut","tau0"}
        PenaltyFunction = {"softplus","polynomial","exponential"}
        Option = {"LevelSetFeedback","ThicknessBarrier","ActiveSetConstraints","ResetThicknessToMinThickness","Enforce_bAboveB","MassBalanceGeometryFeedback"}
        HOption = {"Base","LevelSetFeedback","PenaltyAtIntegrationPoints","PenaltyNodal","ConstrainedNodes","MassBalanceGeometryFeedback"}
        TriNodes = struct("linear",3,"quadratic",6,"cubic",10)
        QuadratureDegree = struct("degree1",1,"degree2",2,"degree4",4,"degree8",8,"degree12",12)
        Kernel = struct("vectorised",false,"compiled",true)
        HJacobianOption = {"MassBalanceFeedback","PenaltyAtIntegrationPoints","PenaltyNodal","LevelSetFeedback"}
        InverseKernel = {"Jqq","dFuvdA","dFuvdC","Fqq","FAA","FCC","FAuv","FCuv"}   % (5 Dec 2026) kernels of the Hessian blocks of the inverse problem
    end

    properties
        Base   % the synthetic state on the linear mesh (built once, in TestClassSetup)
    end

    methods (TestClassSetup)

        function setupStateAndCheckMexFiles(testCase)
            for m=[testCase.MexFiles("uvh"),testCase.MexFiles("uv"),testCase.MexFiles("h"),"SparseFromCSC",testCase.InverseMexFiles()]
                testCase.assertEqual(exist(m,"file"),3, ...
                    "The MEX file "+m+" was not found. Build the MEX files with BuildUaCompiled.m (see README.md in UaCompiled).")
            end
            clear CompiledAssemblyCheck   % start from a fresh state (eg after an earlier failure)
            testCase.Base=SyntheticUvhState(3,40,[]) ;
        end

    end

    methods (Test)

        function testBuildInformation(testCase)
            [ok,Reason,Note]=UaCompiledBuildInfo("check",[testCase.MexFiles("uvh"),testCase.MexFiles("uv"),testCase.MexFiles("h"),"SparseFromCSC",testCase.InverseMexFiles()]) ;
            testCase.verifyTrue(ok,"MEX files not up to date: "+Reason)
            testCase.verifyEqual(Note,"","No build information: "+Note)
        end

        %% uvh assembly

        function testUvhSlidingLaws(testCase,SlidingLaw,Melange)
            S=testCase.Base ;
            S.CtrlVar.SlidingLaw=SlidingLaw ;
            S.CtrlVar.IncludeMelangeModelPhysics=Melange ;
            testCase.verifySameUvhAssembly(S,"sliding law "+SlidingLaw+", melange "+Melange)
        end

        function testUvhTauOptions(testCase,TauOption)
            S=testCase.Base ;
            S.CtrlVar.uvh.SUPG.tau=TauOption ;
            testCase.verifySameUvhAssembly(S,"SUPG tau option "+TauOption)
        end

        function testUvhThicknessPenalty(testCase,PenaltyFunction)
            S=testCase.Base ;
            S.CtrlVar.ThicknessPenalty=true ;
            S.CtrlVar.ThicknessPenaltyNodal=false ;
            S.CtrlVar.ThicknessPenaltyMassBalanceFeedbackFunction=PenaltyFunction ;
            testCase.verifySameUvhAssembly(S,"thickness penalty "+PenaltyFunction)
        end

        function testUvhOptions(testCase,Option)
            S=testCase.Base ;
            switch Option
                case "LevelSetFeedback"
                    S.CtrlVar.LevelSetMethod=true ;
                    S.CtrlVar.LevelSetMethodAutomaticallyApplyMassBalanceFeedback=true ;
                    S.F1.LSFMask=[] ; S.F0.LSFMask=[] ;   % computed from LSF by uvhMatrixAssembly
                case "ThicknessBarrier"
                    S.CtrlVar.ThicknessBarrier=true ;
                    S.CtrlVar.ThicknessBarrierMassBalanceFeedbackCoeffLog=1 ;
                case "ActiveSetConstraints"
                    I=find(S.F1.h<2*S.CtrlVar.ThickMin) ;
                    testCase.assertNotEmpty(I,"the synthetic state has no thin ice to constrain")
                    S.BCs.hPosNode=I ; S.BCs.hPosValue=S.CtrlVar.ThickMin+zeros(numel(I),1) ;
                case "ResetThicknessToMinThickness"
                    S.CtrlVar.ResetThicknessToMinThickness=1 ;
                    I=S.F1.h<2*S.CtrlVar.ThickMin ;
                    testCase.assertTrue(any(I),"the synthetic state has no thin ice to reset")
                    S.F1.h(I)=0.7*S.CtrlVar.ThickMin ;   % some thicknesses below ThickMin, so that the reset applies
                case "Enforce_bAboveB"
                    S.CtrlVar.Enforce_bAboveB=true ;
                case "MassBalanceGeometryFeedback"
                    % uvhMatrixAssembly then calls DefineMassBalance.m (via GetMassBalance.m), from the working folder: a temporary
                    % working folder with a DefineMassBalance.m whose mass balance depends on the thickness
                    testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
                    writelines(["function [UserVar,as,ab,dasdh,dabdh]=DefineMassBalance(UserVar,CtrlVar,MUA,F)" ; ...
                        NonlinearMassBalanceText(true)],"DefineMassBalance.m") ;   % non-linear a(h): da/dh varies within the elements
                    rehash ;
                    S.CtrlVar.MassBalanceGeometryFeedback=3 ;
            end
            testCase.verifySameUvhAssembly(S,"option "+Option)
        end

        function testUvhElementTypes(testCase,TriNodes)
            if TriNodes==3
                S=testCase.Base ;
            else
                S=SyntheticUvhState(TriNodes,40,[]) ;
            end
            testCase.verifySameUvhAssembly(S,TriNodes+"-node elements, "+S.MUA.nip+" integration points")
        end

        function testUvhQuadratureRules(testCase,QuadratureDegree)
            S=SyntheticUvhState(3,20,QuadratureDegree) ;
            testCase.verifySameUvhAssembly(S,"linear elements, quadrature degree "+QuadratureDegree+" ("+S.MUA.nip+" points)")
        end

        function testUvhBasalDragAndViscosityOnly(testCase)
            S=testCase.Base ;
            C=S.CtrlVar ; C.OnlyCalcBasalDragAndEffectiveViscosity=true ; C.MassBalanceGeometryFeedback=0 ;
            testCase.assertCompiledPathUsed(C,S.MUA,"uvh")
            out=cell(2,8) ;
            for k=1:2
                C.uvhMatrixAssembly.CompiledKernel=(k==2) ;
                [out{k,:}]=uvhMatrixAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F1,S.F1,UaLagrangeVariables,BoundaryConditions()) ;
            end
            testCase.verifyEmpty(out{2,3},"R should be empty") ; testCase.verifyEmpty(out{2,4},"K should be empty")
            Names=["taux","tauy","eta","He"] ;
            for j=5:8
                testCase.verifyLessThanOrEqual(RelDiff(out{1,j},out{2,j}),testCase.Tolerance,Names(j-4)+" at the integration points")
            end
        end

        function testUvhFallbackOutsideCompiledRange(testCase)
            S=SyntheticUvhState(3,20,14) ;   % 42 integration points, beyond the compiled range of 37
            C=S.CtrlVar ; C.uvhMatrixAssembly.CompiledKernel=true ;
            [txt,ok]=evalc("CompiledAssemblyCheck(C,S.MUA,""uvh"")") ;
            testCase.verifyFalse(ok,"the compiled path should not be used for "+S.MUA.nip+" integration points")
            testCase.verifyTrue(contains(txt,"outside the compiled range") || txt=="", ...   % "" if the message was printed earlier in this session
                "unexpected message: "+txt)
            Ca=C ; Ca.uvhMatrixAssembly.CompiledKernel=false ;
            [~,~,Ra,Ka]=uvhMatrixAssembly(S.UserVar,S.RunInfo,Ca,S.MUA,S.F0,S.F1,S.l,S.BCs) ;
            evalc("[~,~,Rb,Kb]=uvhMatrixAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.l,S.BCs);") ;
            testCase.verifyEqual(Rb,Ra,"after the fallback, R should be identical to the vectorised assembly")
            testCase.verifyEqual(Kb,Ka,"after the fallback, K should be identical to the vectorised assembly")
        end

        function testUvhNewtonSolve(testCase)
            % one implicit uvh time step (Newton-Raphson, line search, active set) with both assemblies, on a well-posed problem:
            % velocities fixed on the upstream and the lateral boundaries
            S=WithBoundaryVelocities(SyntheticUvhState(3,20,[])) ;
            S.CtrlVar.dt=0.001 ;
            C=S.CtrlVar ;
            testCase.assertCompiledPathUsed(C,S.MUA,"uvh")
            F=cell(1,2) ; RI=cell(1,2) ;
            for k=1:2
                C.uvhMatrixAssembly.CompiledKernel=(k==2) ;
                evalc("[~,RI{k},F{k}]=uvh(S.UserVar,UaRunInfo,C,S.MUA,S.F0,S.F1,S.l,S.l,S.BCs);") ;
            end
            testCase.verifyTrue(all(RI{2}.Forward.uvhConverged(1)==1),"the uvh solve with the compiled assembly did not converge")
            testCase.verifyEqual(RI{2}.Forward.uvhIterations(1),RI{1}.Forward.uvhIterations(1),"number of Newton iterations")
            for q=["h","ub","vb"]
                testCase.verifyLessThanOrEqual(RelDiff(F{1}.(q),F{2}.(q)),testCase.ToleranceSolve,q+" after one time step")
            end
        end

        function testUvhJacobianMassBalanceFeedback(testCase,Kernel)
            % (3 Dec 2026) Taylor test of the uvh Jacobian with mass-balance geometry feedback (TestuvhJacobian.m): with the exact nodal
            % derivatives the remainder decreases with second order in all blocks; with dabdh=0 the thickness rows drop to first order
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=testCase.Base ;
            if Kernel
                testCase.assertCompiledPathUsed(S.CtrlVar,S.MUA,"uvh")
            end
            Options.Directions=["h","uvh"] ;
            Options.Print=false ;
            Options.CtrlVar.MassBalanceGeometryFeedback=3 ;
            Options.CtrlVar.dt=1 ;   % so that the term dt*theta*rho*da/dh is not negligible compared with rho
            Options.CtrlVar.uvhMatrixAssembly=S.CtrlVar.uvhMatrixAssembly ;
            Options.CtrlVar.uvhMatrixAssembly.CompiledKernel=Kernel ;
            for WithDerivative=[true false]
                writelines(["function [UserVar,as,ab,dasdh,dabdh]=DefineMassBalance(UserVar,CtrlVar,MUA,F)" ; NonlinearMassBalanceText(WithDerivative)],"DefineMassBalance.m") ;
                clear DefineMassBalance
                rehash ;
                R=TestuvhJacobian(S.UserVar,S.CtrlVar,S.MUA,S.F0,S.F1,S.l,S.BCs,Options) ;
                for D=R.Directions
                    What="uvh Jacobian, mass-balance feedback, "+ternary(Kernel,"compiled","vectorised")+", direction "+D.Name+": " ;
                    if WithDerivative
                        for b=1:3
                            testCase.verifyTrue(isnan(D.Order(b)) || D.Order(b)>1.8,What+sprintf("order %g in block %i (2 expected)",D.Order(b),b))
                        end
                    else
                        testCase.verifyLessThan(D.Order(3),1.5,What+"with dabdh=0 the thickness rows should be first order (is the test sensitive?)")
                    end
                end
            end
        end

        %% uv assembly

        function testUvSlidingLaws(testCase,SlidingLaw,Melange)
            S=WithBoundaryVelocities(testCase.Base) ;
            S.CtrlVar.SlidingLaw=SlidingLaw ;
            S.CtrlVar.IncludeMelangeModelPhysics=Melange ;
            testCase.verifySameUvAssembly(S,"sliding law "+SlidingLaw+", melange "+Melange)
        end

        function testUvElementTypes(testCase,TriNodes)
            if TriNodes==3
                S=testCase.Base ;
            else
                S=SyntheticUvhState(TriNodes,40,[]) ;
            end
            testCase.verifySameUvAssembly(WithBoundaryVelocities(S),TriNodes+"-node elements, "+S.MUA.nip+" integration points")
        end

        function testUvQuadratureRules(testCase,QuadratureDegree)
            S=WithBoundaryVelocities(SyntheticUvhState(3,20,QuadratureDegree)) ;
            testCase.verifySameUvAssembly(S,"linear elements, quadrature degree "+QuadratureDegree+" ("+S.MUA.nip+" points)")
        end

        function testUvFallbackOutsideCompiledRange(testCase)
            S=WithBoundaryVelocities(SyntheticUvhState(3,20,14)) ;   % 42 integration points, beyond the compiled range of 37
            C=S.CtrlVar ; C.uvMatrixAssembly.CompiledKernel=true ; C.uvMatrixAssembly.Ronly=false ;
            [txt,ok]=evalc("CompiledAssemblyCheck(C,S.MUA,""uv"")") ;
            testCase.verifyFalse(ok,"the compiled path should not be used for "+S.MUA.nip+" integration points")
            testCase.verifyTrue(contains(txt,"outside the compiled range") || txt=="", ...   % "" if the message was printed earlier in this session
                "unexpected message: "+txt)
            Ca=C ; Ca.uvMatrixAssembly.CompiledKernel=false ;
            [Ra,Ka,Ta,Fa]=uvMatrixAssemblySSTREAM(Ca,S.MUA,S.F1,S.BCs) ;
            evalc("[Rb,Kb,Tb,Fb]=uvMatrixAssemblySSTREAM(C,S.MUA,S.F1,S.BCs);") ;
            testCase.verifyEqual(Rb,Ra,"after the fallback, Ruv should be identical to the vectorised assembly")
            testCase.verifyEqual(Kb,Ka,"after the fallback, Kuv should be identical to the vectorised assembly")
            testCase.verifyEqual(Tb,Ta,"after the fallback, Tint should be identical to the vectorised assembly")
            testCase.verifyEqual(Fb,Fa,"after the fallback, Fext should be identical to the vectorised assembly")
        end

        function testUvNewtonSolve(testCase)
            % one uv solve (Newton-Raphson with line search, SSTREAM2dNR2.m) with both assemblies, on a well-posed problem:
            % velocities fixed on the upstream and the lateral boundaries
            S=WithBoundaryVelocities(SyntheticUvhState(3,20,[])) ;
            C=S.CtrlVar ;
            testCase.assertCompiledPathUsed(C,S.MUA,"uv")
            F=cell(1,2) ; RI=cell(1,2) ;
            for k=1:2
                C.uvMatrixAssembly.CompiledKernel=(k==2) ;
                evalc("[~,RI{k},F{k},~]=uv(S.UserVar,UaRunInfo,C,S.MUA,S.BCs,S.F1,S.l);") ;   % (uv.m requires at least four outputs)
            end
            testCase.verifyTrue(all(RI{2}.Forward.uvConverged(1)==1),"the uv solve with the compiled assembly did not converge")
            testCase.verifyEqual(RI{2}.Forward.uvIterations(1),RI{1}.Forward.uvIterations(1),"number of Newton iterations")
            for q=["ub","vb"]
                testCase.verifyLessThanOrEqual(RelDiff(F{1}.(q),F{2}.(q)),testCase.ToleranceSolve,q+" after the uv solve")
            end
        end

        function testUvComplexInputIsError(testCase)
            % complex-valued input is an error in the compiled uv assembly (the kernel is compiled for real values), not a fallback
            S=testCase.Base ;
            C=S.CtrlVar ; C.uvMatrixAssembly.CompiledKernel=true ; C.uvMatrixAssembly.Ronly=false ;
            testCase.assertCompiledPathUsed(C,S.MUA,"uv")
            F=S.F1 ; F.AGlen=complex(F.AGlen,1e-30) ;
            testCase.verifyError(@() CallUvAssembly(C,S.MUA,F,S.BCs),"uvMatrixAssemblyCompiled:ComplexInput")
        end

        %% h assembly

        function testUvhNodalTransitionLength(testCase)
            % (2 Nov 2026) nodal transition length of the grounding-line mask (F.lGL, GroundingLineTransitionLength.m): compiled against
            % vectorised uvh assembly, with a spatially varying F0.lGL, and the check that it changes the residual.
            S=SyntheticUvhState(3,20,[]) ; lGL=NodalTestLength(S) ; S.F0.lGL=lGL ; S.F1.lGL=lGL ;
            testCase.verifySameUvhAssembly(S,"nodal transition length")
            C=S.CtrlVar ; C.uvhMatrixAssembly.CompiledKernel=false ; C.uvhMatrixAssembly.Ronly=true ;
            [~,~,Ra,~]=uvhMatrixAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.l,S.BCs) ;
            S.F0.lGL=[] ; S.F1.lGL=[] ; [~,~,R0,~]=uvhMatrixAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.l,S.BCs) ;
            testCase.verifyGreaterThan(RelDiff(Ra,R0),1e-6,"the nodal transition length should change the uvh residual")
        end

        function testUvNodalTransitionLength(testCase)
            % (2 Nov 2026) nodal transition length (F.lGL): compiled against vectorised uv assembly, and the check that it changes the residual.
            S=SyntheticUvhState(3,20,[]) ; S.F1.lGL=NodalTestLength(S) ;
            testCase.verifySameUvAssembly(S,"nodal transition length")
            C=S.CtrlVar ; C.uvMatrixAssembly.CompiledKernel=false ; C.uvMatrixAssembly.Ronly=true ;
            Ra=uvMatrixAssemblySSTREAM(C,S.MUA,S.F1,S.BCs) ; S.F1.lGL=[] ; R0=uvMatrixAssemblySSTREAM(C,S.MUA,S.F1,S.BCs) ;
            testCase.verifyGreaterThan(RelDiff(Ra,R0),1e-6,"the nodal transition length should change the uv residual")
        end

        function testHOptions(testCase,HOption)
            S=testCase.Base ;
            switch HOption
                case "LevelSetFeedback"
                    S.CtrlVar.LevelSetMethod=true ;
                    S.CtrlVar.LevelSetMethodAutomaticallyApplyMassBalanceFeedback=true ;
                    S.F1.LSFMask=[] ;   % computed from LSF by MassContinuityEquationAssembly
                case "PenaltyAtIntegrationPoints"
                    S.CtrlVar.ThicknessPenalty=true ; S.CtrlVar.ThicknessPenaltyNodal=false ;
                case "PenaltyNodal"
                    S.CtrlVar.ThicknessPenalty=true ; S.CtrlVar.ThicknessPenaltyNodal=true ;
                case "ConstrainedNodes"   % no penalty in elements containing constrained nodes
                    S.CtrlVar.ThicknessPenalty=true ; S.CtrlVar.ThicknessPenaltyNodal=false ;
                    I=find(S.F1.h<2*S.CtrlVar.ThickMin) ;
                    testCase.assertNotEmpty(I,"the synthetic state has no thin ice to constrain")
                    S.BCs.hPosNode=I ; S.BCs.hPosValue=S.CtrlVar.ThickMin+zeros(numel(I),1) ;
                case "MassBalanceGeometryFeedback"   % DefineMassBalance.m in a temporary working folder, as in testUvhOptions
                    testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
                    writelines(["function [UserVar,as,ab,dasdh,dabdh]=DefineMassBalance(UserVar,CtrlVar,MUA,F)" ; ...
                        NonlinearMassBalanceText(true)],"DefineMassBalance.m") ;   % non-linear a(h): da/dh varies within the elements
                    rehash ;
                    S.CtrlVar.MassBalanceGeometryFeedback=3 ;
            end
            testCase.verifySameHAssembly(S,"option "+HOption)
        end

        function testHTauOptions(testCase,TauOption)
            S=testCase.Base ;
            S.CtrlVar.uvh.SUPG.tau=TauOption ;   % the h assembly uses the uvh SUPG options
            testCase.verifySameHAssembly(S,"SUPG tau option "+TauOption)
        end

        function testHElementTypes(testCase,TriNodes)
            if TriNodes==3
                S=testCase.Base ;
            else
                S=SyntheticUvhState(TriNodes,40,[]) ;
            end
            testCase.verifySameHAssembly(S,TriNodes+"-node elements, "+S.MUA.nip+" integration points")
        end

        function testHQuadratureRules(testCase,QuadratureDegree)
            S=SyntheticUvhState(3,20,QuadratureDegree) ;
            testCase.verifySameHAssembly(S,"linear elements, quadrature degree "+QuadratureDegree+" ("+S.MUA.nip+" points)")
        end

        function testHFallbackOutsideCompiledRange(testCase)
            S=SyntheticUvhState(3,20,14) ;   % 42 integration points, beyond the compiled range of 37
            C=S.CtrlVar ; C.hMatrixAssembly.CompiledKernel=true ;
            [txt,ok]=evalc("CompiledAssemblyCheck(C,S.MUA,""h"")") ;
            testCase.verifyFalse(ok,"the compiled path should not be used for "+S.MUA.nip+" integration points")
            testCase.verifyTrue(contains(txt,"outside the compiled range") || txt=="", ...   % "" if the message was printed earlier in this session
                "unexpected message: "+txt)
            Ca=C ; Ca.hMatrixAssembly.CompiledKernel=false ;
            [~,fa,Ka]=MassContinuityEquationAssembly(S.UserVar,S.RunInfo,Ca,S.MUA,S.F0,S.F1,S.BCs) ;
            evalc("[~,fb,Kb]=MassContinuityEquationAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.BCs);") ;
            testCase.verifyEqual(fb,fa,"after the fallback, f0 should be identical to the vectorised assembly")
            testCase.verifyEqual(Kb,Ka,"after the fallback, K should be identical to the vectorised assembly")
        end

        function testHFallbackWithdFdt(testCase)
            % if dFdt is requested (fourth output), the vectorised assembly is used, without a message
            S=testCase.Base ;
            C=S.CtrlVar ;
            testCase.assertCompiledPathUsed(C,S.MUA,"h")
            C.hMatrixAssembly.CompiledKernel=false ;
            [~,fa,Ka,Da]=MassContinuityEquationAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.BCs) ;
            C.hMatrixAssembly.CompiledKernel=true ;
            [txt,~,fb,Kb,Db]=evalc("MassContinuityEquationAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.BCs)") ;
            testCase.verifyEqual(fb,fa,"with dFdt requested, f0 should be identical to the vectorised assembly")
            testCase.verifyEqual(Kb,Ka,"with dFdt requested, K should be identical to the vectorised assembly")
            testCase.verifyEqual(Db,Da,"with dFdt requested, dFdt should be identical to the vectorised assembly")
            testCase.verifyEqual(strtrim(string(txt)),"","no message expected")
        end

        function testHNewtonSolve(testCase)
            % one h solve (MassContinuityEquationNewtonRaphson.m: Newton-Raphson with line search) with both assemblies; with the thickness
            % penalty, so that the problem is non-linear and needs several iterations
            S=SyntheticUvhState(3,20,[]) ;
            C=S.CtrlVar ; C.ThicknessPenalty=true ;
            F1=S.F1 ; F1.h=S.F0.h ;   % initial guess: the thickness at the beginning of the time step
            testCase.assertCompiledPathUsed(C,S.MUA,"h")
            h=cell(1,2) ; RI=cell(1,2) ;
            for k=1:2
                C.hMatrixAssembly.CompiledKernel=(k==2) ;
                evalc("[~,RI{k},h{k},~,~]=MassContinuityEquationNewtonRaphson(S.UserVar,UaRunInfo,C,S.MUA,S.F0,F1,S.l,S.BCs);") ;   % (requires all five outputs)
            end
            it=cellfun(@(r) r.Forward.hIterations(C.CurrentRunStepNumber),RI) ;
            testCase.verifyGreaterThan(it(1),1,"the h solve should need several Newton iterations (non-linear problem)")
            testCase.verifyEqual(it(2),it(1),"number of Newton iterations")
            testCase.verifyLessThanOrEqual(RelDiff(h{1},h{2}),testCase.ToleranceSolve,"h after the h solve")
        end

        function testHJacobianMassBalanceFeedback(testCase,Kernel,HJacobianOption)
            % (3 Dec 2026) Taylor test of the h Jacobian (MassContinuityEquationAssembly.m, the -uv-h- system) with mass-balance geometry
            % feedback (TestHJacobian.m), on its own and together with other h-dependent terms: second order with the exact nodal
            % derivatives; with dabdh=0 the remainder drops to first order
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=testCase.Base ;
            switch HJacobianOption
                case "PenaltyAtIntegrationPoints"
                    S.CtrlVar.ThicknessPenalty=true ;
                    S.CtrlVar.ThicknessPenaltyNodal=false ;
                case "PenaltyNodal"
                    S.CtrlVar.ThicknessPenalty=true ;
                    S.CtrlVar.ThicknessPenaltyNodal=true ;
                case "LevelSetFeedback"
                    S.CtrlVar.LevelSetMethod=true ;
                    S.CtrlVar.LevelSetMethodAutomaticallyApplyMassBalanceFeedback=true ;
                    S.F1.LSFMask=[] ;
                    S.F0.LSFMask=[] ;
            end
            if Kernel
                testCase.assertCompiledPathUsed(S.CtrlVar,S.MUA,"h")
            end
            Options.Print=false ;
            Options.CtrlVar.MassBalanceGeometryFeedback=3 ;
            Options.CtrlVar.dt=1 ;   % so that the term dt*theta*rho*da/dh is not negligible compared with rho
            Options.CtrlVar.hMatrixAssembly=S.CtrlVar.hMatrixAssembly ;
            Options.CtrlVar.hMatrixAssembly.CompiledKernel=Kernel ;
            for WithDerivative=[true false]
                writelines(["function [UserVar,as,ab,dasdh,dabdh]=DefineMassBalance(UserVar,CtrlVar,MUA,F)" ; NonlinearMassBalanceText(WithDerivative)],"DefineMassBalance.m") ;
                clear DefineMassBalance
                rehash ;
                R=TestHJacobian(S.UserVar,S.CtrlVar,S.MUA,S.F0,S.F1,S.BCs,Options) ;
                D=R.Directions(1) ;
                What="h Jacobian, mass-balance feedback, "+HJacobianOption+", "+ternary(Kernel,"compiled","vectorised")+": " ;
                if WithDerivative
                    testCase.verifyGreaterThan(D.Order,1.8,What+sprintf("order %g (2 expected)",D.Order))
                else
                    testCase.verifyLessThan(D.Order,1.5,What+"with dabdh=0 the remainder should be first order (is the test sensitive?)")
                end
            end
        end

        function testHComplexInputIsError(testCase)
            % complex-valued input is an error in the compiled h assembly (the kernel is compiled for real values), not a fallback
            S=testCase.Base ;
            C=S.CtrlVar ; C.hMatrixAssembly.CompiledKernel=true ;
            testCase.assertCompiledPathUsed(C,S.MUA,"h")
            F1=S.F1 ; F1.h=complex(F1.h,1e-30) ;
            testCase.verifyError(@() CallHAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,F1,S.BCs),"hMatrixAssemblyCompiled:ComplexInput")
        end

        function testInverseKernels(testCase,InverseKernel,TriNodes)
            % (5 Dec 2026) the compiled kernel of a Hessian block of the inverse problem gives the same block as the vectorised function
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=SyntheticUvhState(TriNodes,20,[]) ;
            [C,F,Psi_x,Psi_y,Meas]=InverseTestInputs(S) ;
            C.InverseMatrixAssembly.CompiledKernel=true ;
            [txt,ok]=evalc("CompiledAssemblyCheck(C,S.MUA,InverseKernel)") ;
            testCase.assertTrue(ok,"the compiled "+InverseKernel+" kernel is not used, so the comparison would test nothing. "+strtrim(string(txt)))
            Kc=InverseTestCall(InverseKernel,C,S.MUA,F,S.BCs,Psi_x,Psi_y,Meas) ;
            C.InverseMatrixAssembly.CompiledKernel=false ;
            Kv=InverseTestCall(InverseKernel,C,S.MUA,F,S.BCs,Psi_x,Psi_y,Meas) ;
            for b=1:numel(Kv)
                testCase.verifyNotEmpty(Kv{b},InverseKernel+": empty block")
                testCase.verifyLessThan(RelDiff(Kv{b},Kc{b}),testCase.Tolerance,InverseKernel+sprintf(" (TriNodes=%i, output %i): compiled and vectorised differ",TriNodes,b))
            end
        end

    end

    methods (Access=private)

        function verifySameHAssembly(testCase,S,Label)
            % compiled against vectorised h assembly: f0 and K, full and residual only
            testCase.assertCompiledPathUsed(S.CtrlVar,S.MUA,"h")
            C=S.CtrlVar ;
            C.hMatrixAssembly.CompiledKernel=false ;
            [~,fa,Ka]=MassContinuityEquationAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.BCs) ;
            [~,far]=MassContinuityEquationAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.BCs) ;
            C.hMatrixAssembly.CompiledKernel=true ;
            [~,fb,Kb]=MassContinuityEquationAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.BCs) ;
            [~,fbr]=MassContinuityEquationAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.BCs) ;
            What="h, "+Label+": " ;
            testCase.verifyFalse(issparse(fb),What+"f0 should be a full vector")
            testCase.verifyFalse(any(isnan(fb)),What+"NaN in f0")
            testCase.verifyLessThanOrEqual(RelDiff(fa,fb),testCase.Tolerance,What+"f0")
            testCase.verifyLessThanOrEqual(RelDiff(far,fbr),testCase.Tolerance,What+"f0, residual only")
            testCase.verifyLessThanOrEqual(RelDiff(Ka,Kb),testCase.Tolerance,What+"K")
        end


        function assertCompiledPathUsed(testCase,CtrlVar,MUA,Assembly)
            switch Assembly
                case "uv"  ; CtrlVar.uvMatrixAssembly.CompiledKernel=true ;
                case "uvh" ; CtrlVar.uvhMatrixAssembly.CompiledKernel=true ;
                case "h"   ; CtrlVar.hMatrixAssembly.CompiledKernel=true ;
            end
            [txt,ok]=evalc("CompiledAssemblyCheck(CtrlVar,MUA,Assembly)") ;
            testCase.assertTrue(ok,"the compiled "+Assembly+" assembly is not used, so the comparison would test nothing. "+strtrim(string(txt)))
        end

        function verifySameUvhAssembly(testCase,S,Label)
            % compiled against vectorised uvh assembly, full and residual only
            testCase.assertCompiledPathUsed(S.CtrlVar,S.MUA,"uvh")
            n=S.MUA.Nnodes ;
            for Ronly=[false true]
                C=S.CtrlVar ; C.uvhMatrixAssembly.Ronly=Ronly ;
                C.uvhMatrixAssembly.CompiledKernel=false ;
                [~,~,Ra,Ka]=uvhMatrixAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.l,S.BCs) ;
                C.uvhMatrixAssembly.CompiledKernel=true ;
                [~,~,Rb,Kb]=uvhMatrixAssembly(S.UserVar,S.RunInfo,C,S.MUA,S.F0,S.F1,S.l,S.BCs) ;
                What="uvh, "+Label+", "+ternary(Ronly,"residual only","residual and Jacobian")+": " ;
                testCase.verifyFalse(any(isnan(Rb)),What+"NaN in R")
                testCase.verifyLessThanOrEqual(RelDiff(Ra(1:2*n),Rb(1:2*n)),testCase.Tolerance,What+"R, momentum rows")
                testCase.verifyLessThanOrEqual(RelDiff(Ra(2*n+1:end),Rb(2*n+1:end)),testCase.Tolerance,What+"R, thickness rows")
                if ~Ronly
                    testCase.verifyLessThanOrEqual(RelDiff(Ka,Kb),testCase.Tolerance,What+"K")
                end
            end
        end

        function verifySameUvAssembly(testCase,S,Label)
            % compiled against vectorised uv assembly: Ruv, Tint, Fext and Kuv, with and without ZeroFields, full and residual only
            testCase.assertCompiledPathUsed(S.CtrlVar,S.MUA,"uv")
            for ZeroFields=[false true]
                for Ronly=[false true]
                    C=S.CtrlVar ; C.uvAssembly.ZeroFields=ZeroFields ; C.uvMatrixAssembly.Ronly=Ronly ;
                    C.uvMatrixAssembly.CompiledKernel=false ;
                    [Ra,Ka,Ta,Fa]=uvMatrixAssemblySSTREAM(C,S.MUA,S.F1,S.BCs) ;
                    C.uvMatrixAssembly.CompiledKernel=true ;
                    [Rb,Kb,Tb,Fb]=uvMatrixAssemblySSTREAM(C,S.MUA,S.F1,S.BCs) ;
                    What="uv, "+Label+", "+ternary(ZeroFields,"ZeroFields, ","")+ternary(Ronly,"residual only","residual and tangent matrix")+": " ;
                    testCase.verifyFalse(issparse(Rb),What+"Ruv should be a full vector")
                    testCase.verifyFalse(any(isnan(Rb)),What+"NaN in Ruv")
                    testCase.verifyLessThanOrEqual(RelDiff(Ra,Rb),testCase.Tolerance,What+"Ruv")
                    testCase.verifyLessThanOrEqual(RelDiff(Ta,Tb),testCase.Tolerance,What+"Tint")
                    testCase.verifyLessThanOrEqual(RelDiff(Fa,Fb),testCase.Tolerance,What+"Fext")
                    if Ronly
                        testCase.verifyEmpty(Kb,What+"Kuv should be empty")
                    else
                        testCase.verifyLessThanOrEqual(RelDiff(Ka,Kb),testCase.Tolerance,What+"Kuv")
                        testCase.verifyEqual(Kb,Kb.',What+"Kuv should be exactly symmetric")
                    end
                end
            end
        end

    end

    methods (Static, Access=private)

        function m=MexFiles(Assembly)
            K=Assembly+"Kernel" ;
            m=[K+"Full_mex",K+"Ronly_mex",K+"Full_n3i6_mex",K+"Ronly_n3i6_mex"] ;
        end

        function m=InverseMexFiles()
            % (5 Dec 2026) the MEX files of the inverse kernels (both variants)
            K=["Jqq","dFuvdA","dFuvdC","Fqq","FAA","FCC","FAuv","FCuv"]+"Kernel" ;
            m=[K+"_mex",K+"_n3i6_mex"] ;
        end

    end

end

%% local functions

function d=RelDiff(a,b)
% largest difference, relative to the largest absolute value of a
d=full(max(abs(a(:)-b(:))))/max(full(max(abs(a(:)))),realmin) ;
end

function s=ternary(c,a,b)
if c ; s=a ; else ; s=b ; end
end

function R=CallUvAssembly(C,MUA,F,BCs)
% (uvMatrixAssemblySSTREAM.m requires at least one output)
R=uvMatrixAssemblySSTREAM(C,MUA,F,BCs) ;
end

function f0=CallHAssembly(U,RI,C,MUA,F0,F1,BCs)
% (MassContinuityEquationAssembly.m requires at least two outputs)
[~,f0]=MassContinuityEquationAssembly(U,RI,C,MUA,F0,F1,BCs) ;
end

function S=WithBoundaryVelocities(S)
% velocities fixed (to their values in F1) on the upstream and the lateral boundaries: makes the uv problem well posed, and gives
% non-zero velocities (and so non-zero internal forces) with ZeroFields
x=S.MUA.coordinates(:,1) ; y=S.MUA.coordinates(:,2) ;
bn=find(x<1 | abs(abs(y)-25e3)<1) ;
S.BCs=BoundaryConditions() ;
S.BCs.ubFixedNode=bn ; S.BCs.ubFixedValue=S.F1.ub(bn) ; S.BCs.vbFixedNode=bn ; S.BCs.vbFixedValue=S.F1.vb(bn) ;
end

function S=SyntheticUvhState(TriNodes,nx,QuadratureDegree)
% Small synthetic state for testing the uv and uvh assembly, on a 100 km x 50 km rectangle with nx x nx/2 cells (two triangles each):
% bed from +400 m to -800 m (grounded upstream, floating downstream), thickness from 1000 m to 200 m with a patch thinning to about
% ThickMin, a level-set field crossing the domain near x=90 km, melange fields, and velocities that are not a solution. F0 differs
% slightly from F1 (thickness, velocities, mass balance), as at a time step.
CtrlVar=Ua2D_DefaultParameters() ;
CtrlVar.TriNodes=TriNodes ;
CtrlVar.QuadratureRuleDegree=QuadratureDegree ;
CtrlVar.dt=0.01 ; CtrlVar.time=0 ; CtrlVar.CurrentRunStepNumber=1 ;
CtrlVar.Parallel.uvhAssembly.spmd.isOn=false ; CtrlVar.Parallel.uvAssembly.spmd.isOn=false ;
CtrlVar.uvhMatrixAssembly.ZeroFields=false ; CtrlVar.uvhMatrixAssembly.Ronly=false ; CtrlVar.uvhMatrixAssembly.CompiledKernel=false ;
CtrlVar.uvAssembly.ZeroFields=false ; CtrlVar.uvMatrixAssembly.Ronly=false ; CtrlVar.uvMatrixAssembly.CompiledKernel=false ;
CtrlVar.hMatrixAssembly.CompiledKernel=false ;
CtrlVar.InfoLevel=0 ; CtrlVar.InfoLevelNonLinIt=0 ; CtrlVar.doplots=0 ;
CtrlVar.MUA.DecomposeMassMatrix=false ;   % not needed for the assembly (and not possible with a 1-point quadrature rule)

L=100e3 ; W=50e3 ; ny=nx/2 ;
[X,Y]=ndgrid(linspace(0,L,nx+1),linspace(-W/2,W/2,ny+1)) ;
coordinates=[X(:) Y(:)] ;
id=reshape(1:numel(X),nx+1,ny+1) ;
n1=id(1:nx,1:ny) ; n2=id(2:nx+1,1:ny) ; n3=id(2:nx+1,2:ny+1) ; n4=id(1:nx,2:ny+1) ;
connectivity=[n1(:) n3(:) n2(:) ; n1(:) n4(:) n3(:)] ;   % node order as Ua expects
if TriNodes~=3
    evalc("[coordinates,connectivity]=ChangeElementType(coordinates,connectivity,TriNodes);") ;
end
evalc("MUA=CreateMUA(CtrlVar,connectivity,coordinates);") ;

x=MUA.coordinates(:,1) ; y=MUA.coordinates(:,2) ; n=MUA.Nnodes ; xi=x/L ; eta=y/W ;
F1=UaFields ; F1.x=x ; F1.y=y ;
F1.rho=917+zeros(n,1) ; F1.rhow=1030 ; F1.g=9.81/1000 ; F1.alpha=0 ;
F1.S=zeros(n,1) ;
F1.B=400-1200*xi+100*cos(2*pi*eta) ;
h=1000*(1-0.8*xi)+50*sin(3*pi*xi).*cos(2*pi*eta) ;
thin=min(1,2*max(0,1-((x-0.9*L).^2+(y-0.25*W).^2)/(10e3)^2)) ;    % a patch where the ice thins to about ThickMin
F1.h=h.*(1-thin)+thin.*(CtrlVar.ThickMin*(1.3+0.5*sin(5*pi*xi).^2)) ;
[F1.b,F1.s]=Calc_bs_From_hBS(CtrlVar,MUA,F1.h,F1.S,F1.B,F1.rho,F1.rhow) ;
F1.ub=50+500*xi.^2+20*sin(2*pi*eta) ; F1.vb=30*sin(pi*xi).*cos(pi*eta) ; F1.ud=zeros(n,1) ; F1.vd=zeros(n,1) ;
F1.AGlen=AGlenVersusTemp(-10)*(1+0.3*xi) ; F1.n=3+zeros(n,1) ;
F1.C=0.01*(1+0.5*sin(2*pi*xi)) ; F1.m=3+zeros(n,1) ; F1.q=1+zeros(n,1) ; F1.muk=0.5+zeros(n,1) ; F1.V0=100+zeros(n,1) ;
F1.as=0.3+zeros(n,1) ; F1.ab=-1*(F1.h<F1.rhow*(F1.S-F1.B)./F1.rho) ; F1.dasdh=zeros(n,1) ; F1.dabdh=zeros(n,1) ;
F1.LSF=0.9*L-x+5e3*sin(2*pi*eta) ;
F1.uo=0.3*F1.ub ; F1.vo=0.3*F1.vb ; F1.ua=5*F1.ub+10 ; F1.va=5*F1.vb-10 ;
F1.Co=10*F1.C ; F1.mo=3+zeros(n,1) ; F1.Ca=100*F1.C ; F1.ma=3+zeros(n,1) ;
F0=F1 ; F0.h=F1.h.*(1-0.01*cos(pi*xi)) ; F0.ub=0.98*F1.ub ; F0.vb=0.97*F1.vb ; F0.as=0.9*F1.as ;
evalc("CtrlVar=SetSmoothFloorWidths(CtrlVar,F1);") ;

S=struct("UserVar",[],"RunInfo",UaRunInfo,"CtrlVar",CtrlVar,"MUA",MUA,"F0",F0,"F1",F1,"l",UaLagrangeVariables,"BCs",BoundaryConditions()) ;
end


function lGL=NodalTestLength(S)
% (2 Nov 2026) a smooth, spatially varying nodal transition length for the tests: lmin to lmin+20 m
x=S.MUA.coordinates(:,1) ; y=S.MUA.coordinates(:,2) ; xn=(x-min(x))/(max(x)-min(x)) ; yn=(y-min(y))/(max(y)-min(y)) ;
lGL=S.CtrlVar.GroundingLineTransition.lmin+20*(0.5+0.5*sin(2*pi*xn).*cos(2*pi*yn)) ;
end

function txt=NonlinearMassBalanceText(WithDerivative)
% (3 Dec 2026) body of a DefineMassBalance.m with a non-linear mass balance a(h), so that da/dh varies within the elements.
% With WithDerivative=false, dabdh is (wrongly) returned as zero, for the sensitivity check of the Jacobian test.
txt=["as=0.3+0.2*sin(F.h/150) ; dasdh=0.2/150*cos(F.h/150) ;" ; "ab=-2e-6*F.h.^2 ; dabdh=-4e-6*F.h ;" ; "end"] ;
if ~WithDerivative
    txt(2)="ab=-2e-6*F.h.^2 ; dabdh=0*F.h ;" ;
end
end


function [C,F,Psi_x,Psi_y,Meas]=InverseTestInputs(S)
% (5 Dec 2026) inputs for the inverse kernels on the synthetic state: smooth, nonzero adjoint variables, data covariances (spatially
% varying, so that the weights differ between nodes), inversion for log10(A) and log10(C), Weertman sliding, dh/dt data
C=S.CtrlVar ; F=S.F1 ; n=S.MUA.Nnodes ; x=F.x ; y=F.y ; xi=(x-min(x))/(max(x)-min(x)) ; eta=(y-min(y))/(max(y)-min(y)) ;
C.SlidingLaw="Weertman" ;
C.Inverse.InvertFor="-logAGlen-logC-" ;
C.Inverse.Measurements="-uv-dhdt-" ;
C.Inverse.TestDirectAdjoint.isTrue=false ;
Psi_x=1e-3*(1+sin(3*pi*xi).*cos(2*pi*eta)) ;
Psi_y=1e-3*(0.5+cos(2*pi*xi).*sin(pi*eta)) ;
Meas=struct() ;
Meas.us=F.ub ; Meas.vs=F.vb ; Meas.usCov=spdiags((10+5*xi).^2,0,n,n) ; Meas.vsCov=Meas.usCov ;
Meas.dhdt=zeros(n,1) ; Meas.dhdtCov=spdiags((0.5+eta).^2,0,n,n) ;
end

function K=InverseTestCall(Name,C,MUA,F,BCs,Psi_x,Psi_y,Meas)
% (5 Dec 2026) calls the vectorised function Name (which uses the compiled kernel if C.InverseMatrixAssembly.CompiledKernel=true); all
% outputs in a cell array
switch Name
    case "Jqq"
        K={Jqq(C,MUA,F,BCs,Meas)} ;
    case "dFuvdA"
        K={dFuvdA(C,MUA,F)} ;
    case "dFuvdC"
        K={dFuvdC(C,MUA,F)} ;
    case {"FAuv","FCuv"}
        f=str2func(Name) ;
        [K1,K2]=f(C,MUA,F,BCs,BCs,Psi_x,Psi_y) ;
        K={K1,K2} ;
    otherwise
        f=str2func(Name) ;
        K={f(C,MUA,F,BCs,BCs,Psi_x,Psi_y)} ;
end
end
