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
%   - (7 Dec 2026) the uvh Jacobian with the basal melt due to frictional heating (CtrlVar.BasalFrictionalMelt): second order in the
%     thickness rows with respect to u, v and h for all sliding laws (vectorised assembly), first order with the derivatives removed;
%     the compiled uvh kernel gives the same as the vectorised assembly (all sliding laws); so does the compiled Jqq kernel.
%   - (7 Dec 2026) F.aw (CalcBasalFrictionalMelt.m), and the smooth zeroth-order effective pressure (SlidingLawBeta.m, EffectivePressure.m).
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

        function testUvhJacobianBasalFrictionalMelt(testCase,SlidingLaw)
            % (7 Dec 2026) Taylor test of the uvh Jacobian with the basal melt due to frictional heating (CtrlVar.BasalFrictionalMelt.isOn,
            % vectorised assembly): with the exact derivatives (BasalFrictionalMeltRate.m) the thickness rows are second order with respect to
            % u, v and h, for each sliding law; with the derivatives set to zero (a copy of BasalFrictionalMeltRate.m in the working folder,
            % which takes precedence over the path) they drop to first order, which shows that the test is sensitive to the new terms
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=testCase.Base ;
            S.CtrlVar.SlidingLaw=SlidingLaw ;
            Options.Directions=["u","v","h"] ;
            Options.Print=false ;
            Options.CtrlVar.MassBalanceGeometryFeedback=0 ;
            Options.CtrlVar.dt=1 ;
            Options.CtrlVar.BasalFrictionalMelt=S.CtrlVar.BasalFrictionalMelt ;
            Options.CtrlVar.BasalFrictionalMelt.isOn=true ;
            Options.CtrlVar.uvhMatrixAssembly=S.CtrlVar.uvhMatrixAssembly ;
            Options.CtrlVar.uvhMatrixAssembly.CompiledKernel=false ;
            for WithDerivatives=[true false]
                if ~WithDerivatives
                    writelines(["function [aw,dawdu,dawdv,dawdh]=BasalFrictionalMeltRate(CtrlVar,taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh,u,v,rho) %#ok<INUSL>" ; ...
                        "c=CtrlVar.BasalFrictionalMelt.Fraction*CtrlVar.BasalFrictionalMelt.StressToPa/CtrlVar.BasalFrictionalMelt.LatentHeat ;" ; ...
                        "aw=c*(taux.*u+tauy.*v)./rho ;" ; "dawdu=0*aw ;" ; "dawdv=0*aw ;" ; "dawdh=0*aw ;" ; "end"],"BasalFrictionalMeltRate.m") ;
                end
                clear BasalFrictionalMeltRate
                rehash ;
                R=TestuvhJacobian(S.UserVar,S.CtrlVar,S.MUA,S.F0,S.F1,S.l,S.BCs,Options) ;
                for D=R.Directions
                    What="uvh Jacobian, basal frictional melt, sliding law "+SlidingLaw+", direction "+D.Name+": " ;
                    if WithDerivatives
                        for b=1:3
                            testCase.verifyTrue(isnan(D.Order(b)) || D.Order(b)>1.8,What+sprintf("order %g in block %i (2 expected)",D.Order(b),b))
                        end
                    else
                        testCase.verifyLessThan(D.Order(3),1.5,What+"without the derivatives the thickness rows should be first order (is the test sensitive?)")
                    end
                end
            end
            delete("BasalFrictionalMeltRate.m") ;
            clear BasalFrictionalMeltRate
            rehash ;
        end

        function testUvhBasalFrictionalMeltCompiled(testCase,SlidingLaw)
            % (7 Dec 2026) the compiled uvh kernel with the basal melt due to frictional heating (uvhElementKernel.m) gives the same residual
            % and Jacobian as the vectorised assembly, for each sliding law (the vectorised assembly is tested against finite differences in
            % testUvhJacobianBasalFrictionalMelt)
            S=testCase.Base ;
            S.CtrlVar.SlidingLaw=SlidingLaw ;
            S.CtrlVar.BasalFrictionalMelt.isOn=true ;
            S.CtrlVar.BasalFrictionalMelt.Fraction=100 ;   % enlarged, so that a difference in the new terms would be visible
            testCase.verifySameUvhAssembly(S,"basal frictional melt, sliding law "+SlidingLaw)
        end

        function testJqqKernelWithFrictionalMelt(testCase,TriNodes)
            % (7 Dec 2026) the compiled Jqq kernel with the basal frictional melt (the derivatives of a_w at the integration points as inputs)
            % gives the same block as the vectorised Jqq.m; and the frictional melt changes the block (the test is sensitive to it)
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=SyntheticUvhState(TriNodes,20,[]) ;
            [C,F,Psi_x,Psi_y,Meas]=InverseTestInputs(S) ;
            C.BasalFrictionalMelt.isOn=true ;
            C.BasalFrictionalMelt.Fraction=100 ;
            C.InverseMatrixAssembly.CompiledKernel=true ;
            [txt,ok]=evalc("CompiledAssemblyCheck(C,S.MUA,""Jqq"")") ;
            testCase.assertTrue(ok,"the compiled Jqq kernel is not used with the frictional melt. "+strtrim(string(txt)))
            Kc=InverseTestCall("Jqq",C,S.MUA,F,S.BCs,Psi_x,Psi_y,Meas) ;
            C.InverseMatrixAssembly.CompiledKernel=false ;
            Kv=InverseTestCall("Jqq",C,S.MUA,F,S.BCs,Psi_x,Psi_y,Meas) ;
            C.BasalFrictionalMelt.isOn=false ;
            K0=InverseTestCall("Jqq",C,S.MUA,F,S.BCs,Psi_x,Psi_y,Meas) ;
            testCase.verifyLessThan(RelDiff(Kv{1},Kc{1}),testCase.Tolerance,sprintf("Jqq with frictional melt (TriNodes=%i): compiled and vectorised differ",TriNodes))
            testCase.verifyGreaterThan(RelDiff(Kv{1},K0{1}),1e-6,"the frictional melt does not change Jqq, so the test is not sensitive to it")
        end

        function testFrictionalMeltKernel(testCase,TriNodes)
            % (7 Dec 2026) the compiled a_w evaluation (FrictionalMeltKernel.m) gives the same a_w and derivatives at the integration points as
            % BasalFrictionalMeltIntPoint.m, for three sliding laws (for Coulomb d aw/d C is NaN in both)
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=SyntheticUvhState(TriNodes,20,[]) ;
            [C,F]=InverseTestInputs(S) ;
            C.BasalFrictionalMelt.isOn=true ;
            Names=["aw","dawdu","dawdv","dawdh","dawdC","dawdH"] ;
            for SL=["Weertman","Budd","Coulomb"]
                C.SlidingLaw=SL ;
                C.InverseMatrixAssembly.CompiledKernel=true ;
                [txt,ok]=evalc("CompiledAssemblyCheck(C,S.MUA,""FrictionalMelt"")") ;
                testCase.assertTrue(ok,"the compiled FrictionalMelt kernel is not used. "+strtrim(string(txt)))
                clear BasalFrictionalMeltIntPoints
                AWc=BasalFrictionalMeltIntPoints(C,S.MUA,F) ;
                clear BasalFrictionalMeltIntPoints
                C.InverseMatrixAssembly.CompiledKernel=false ;
                AWv=BasalFrictionalMeltIntPoints(C,S.MUA,F) ;
                clear BasalFrictionalMeltIntPoints
                for n=Names
                    testCase.verifyEqual(isnan(AWc.(n)),isnan(AWv.(n)),SL+", "+n+": NaN pattern differs")
                    Ic=~isnan(AWv.(n)) ;
                    if any(Ic(:))
                        testCase.verifyLessThan(RelDiff(AWv.(n)(Ic),AWc.(n)(Ic)),testCase.Tolerance,sprintf("%s, %s (TriNodes=%i): compiled and vectorised differ",SL,n,TriNodes))
                    end
                end
            end
            testCase.verifyGreaterThan(max(abs(AWv.aw),[],'all'),0,"a_w is zero everywhere, so the test is not sensitive")
        end

        function testJhdotCKernel(testCase,TriNodes)
            % (7 Dec 2026) the compiled JhdotC kernel (JhdotCKernel.m) gives the same blocks as the vectorised JhdotC.m, including the C-B block
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=SyntheticUvhState(TriNodes,20,[]) ;
            [C,F,~,~,Meas]=InverseTestInputs(S) ;
            C.BasalFrictionalMelt.isOn=true ;
            C.Inverse.InvertFor="-B-logC-" ;
            C.Inverse.Measurements="-uv-dhdt-" ;
            C.InverseMatrixAssembly.CompiledKernel=true ;
            [txt,ok]=evalc("CompiledAssemblyCheck(C,S.MUA,""JhdotC"")") ;
            testCase.assertTrue(ok,"the compiled JhdotC kernel is not used. "+strtrim(string(txt)))
            clear JhdotC BasalFrictionalMeltIntPoints
            [KCq_c,KCC_c,KCB_c]=JhdotC(C,S.MUA,F,Meas) ;
            clear JhdotC
            C.InverseMatrixAssembly.CompiledKernel=false ;
            [KCq_v,KCC_v,KCB_v]=JhdotC(C,S.MUA,F,Meas) ;
            clear JhdotC BasalFrictionalMeltIntPoints
            testCase.verifyGreaterThan(norm(KCC_v,1),0,"the C-C block is zero, so the test is not sensitive")
            testCase.verifyLessThan(RelDiff(KCq_v,KCq_c),testCase.Tolerance,sprintf("JhdotC C-q block (TriNodes=%i): compiled and vectorised differ",TriNodes))
            testCase.verifyLessThan(RelDiff(KCC_v,KCC_c),testCase.Tolerance,sprintf("JhdotC C-C block (TriNodes=%i): compiled and vectorised differ",TriNodes))
            testCase.verifyLessThan(RelDiff(KCB_v,KCB_c),testCase.Tolerance,sprintf("JhdotC C-B block (TriNodes=%i): compiled and vectorised differ",TriNodes))
        end

        function testBasalFrictionalMeltOutput(testCase)
            % (7 Dec 2026) F.aw (CalcBasalFrictionalMelt.m): empty if switched off; otherwise the nodal values of
            % Fraction*StressToPa*(tau_bx u + tau_by v)/(rho LatentHeat), from the nodal basal traction; zero over floating ice
            S=testCase.Base ;
            F=CalcBasalFrictionalMelt(S.UserVar,S.CtrlVar,S.MUA,S.F1) ;
            testCase.verifyEmpty(F.aw,"F.aw should be empty with the frictional melt switched off")
            S.CtrlVar.BasalFrictionalMelt.isOn=true ;
            F=CalcBasalFrictionalMelt(S.UserVar,S.CtrlVar,S.MUA,S.F1) ;
            [tbx,tby]=CalcBasalTraction(S.CtrlVar,S.UserVar,S.MUA,S.F1,CalcNodalValues=true,CalcIntegrationPointValues=false) ;
            P=S.CtrlVar.BasalFrictionalMelt ;
            Expected=P.Fraction*P.StressToPa*(S.F1.ub.*tbx+S.F1.vb.*tby)./(S.F1.rho*P.LatentHeat) ;
            testCase.verifySize(F.aw,[S.MUA.Nnodes 1])
            testCase.verifyEqual(F.aw,Expected,"AbsTol",1e-12*max(abs(Expected)))
            hf=S.F1.rhow*(S.F1.S-S.F1.B)./S.F1.rho ;
            Floating=S.F1.h<hf-10 ;
            Grounded=S.F1.h>hf+10 ;
            testCase.assumeTrue(any(Floating) && any(Grounded),"the synthetic state should have grounded and floating ice")
            testCase.verifyLessThan(max(abs(F.aw(Floating))),1e-10*max(abs(F.aw)),"F.aw should vanish over floating ice")
            testCase.verifyGreaterThan(mean(F.aw(Grounded)),0,"F.aw should be positive (melt) over sliding grounded ice")
        end

        function testEffectivePressureSmooth(testCase)
            % (7 Dec 2026) the zeroth-order effective pressure (SlidingLawBeta.m, EffectivePressure.m) is smooth at flotation: N within
            % rho g log(2) lmin/2 of rho g max(h-hf,0)+Nzero, dN/dh consistent with N (finite differences), and continuous across flotation
            C=S0CtrlVar() ;
            h=linspace(-50,150,4001)' ;
            H=100+0*h ;
            rho=917+0*h ;
            g=9.81/1000 ;
            rhow=1030 ;
            [N,dNdh]=EffectivePressure(C,"N0",[],[],H,0*h,h,rho,rhow,g) ;
            Nhard=rho*g.*max(h-rhow*H./rho,0)+C.Nzero ;
            testCase.verifyLessThanOrEqual(max(abs(N-Nhard)),917*g*log(2)*C.GroundingLineTransition.lmin/2*(1+1e-10))
            testCase.verifyLessThan(max(abs(dNdh-gradient(N,h)))/(917*g),1e-3,"dN/dh not consistent with N")
            % on this grid (0.05 m) dN/dh/(rho g) changes by at most k*0.05/2=0.025 per grid step for lmin=1 m; the hard max jumped by 1
            testCase.verifyLessThan(max(abs(diff(dNdh)))/(917*g),0.1,"dN/dh should change continuously (no jump at flotation)")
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

        function testHBasalFrictionalMeltCompiled(testCase,SlidingLaw)
            % (7 Dec 2026) the compiled h assembly with the basal frictional melt (a_w at the integration points as inputs of hElementKernel.m)
            % gives the same f0 and K as the vectorised MassContinuityEquationAssembly.m, for each sliding law
            S=testCase.Base ;
            S.CtrlVar.SlidingLaw=SlidingLaw ;
            S.CtrlVar.BasalFrictionalMelt.isOn=true ;
            S.CtrlVar.BasalFrictionalMelt.Fraction=100 ;
            clear BasalFrictionalMeltIntPoints
            testCase.verifySameHAssembly(S,"basal frictional melt, sliding law "+SlidingLaw)
            clear BasalFrictionalMeltIntPoints
        end

        function testHJacobianBasalFrictionalMelt(testCase,Kernel)
            % (7 Dec 2026) Taylor test of the h Jacobian (-uv-h- system) with the basal frictional melt: second order with the derivative of a_w
            % with respect to h; first order with the derivatives set to zero (a copy of BasalFrictionalMeltRate.m in the working folder)
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture) ;
            S=testCase.Base ;
            if Kernel
                testCase.assertCompiledPathUsed(S.CtrlVar,S.MUA,"h")
            end
            Options.Print=false ;
            Options.CtrlVar.MassBalanceGeometryFeedback=0 ;
            Options.CtrlVar.dt=1 ;
            Options.CtrlVar.hMatrixAssembly=S.CtrlVar.hMatrixAssembly ;
            Options.CtrlVar.hMatrixAssembly.CompiledKernel=Kernel ;
            Options.CtrlVar.InverseMatrixAssembly=S.CtrlVar.InverseMatrixAssembly ;
            Options.CtrlVar.InverseMatrixAssembly.CompiledKernel=false ;   % a_w from BasalFrictionalMeltIntPoint.m, so that the copy below is used
            Options.CtrlVar.BasalFrictionalMelt=S.CtrlVar.BasalFrictionalMelt ;
            Options.CtrlVar.BasalFrictionalMelt.isOn=true ;
            Options.CtrlVar.BasalFrictionalMelt.Fraction=100 ;
            for WithDerivative=[true false]
                if ~WithDerivative
                    writelines(["function [aw,dawdu,dawdv,dawdh]=BasalFrictionalMeltRate(CtrlVar,taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh,u,v,rho) %#ok<INUSL>" ; ...
                        "c=CtrlVar.BasalFrictionalMelt.Fraction*CtrlVar.BasalFrictionalMelt.StressToPa/CtrlVar.BasalFrictionalMelt.LatentHeat ;" ; ...
                        "aw=c*(taux.*u+tauy.*v)./rho ;" ; "dawdu=0*aw ;" ; "dawdv=0*aw ;" ; "dawdh=0*aw ;" ; "end"],"BasalFrictionalMeltRate.m") ;
                end
                clear BasalFrictionalMeltRate BasalFrictionalMeltIntPoints
                rehash ;
                R=TestHJacobian(S.UserVar,S.CtrlVar,S.MUA,S.F0,S.F1,S.BCs,Options) ;
                D=R.Directions(1) ;
                What="h Jacobian, basal frictional melt, "+ternary(Kernel,"compiled","vectorised")+": " ;
                if WithDerivative
                    testCase.verifyGreaterThan(D.Order,1.8,What+sprintf("order %g (2 expected)",D.Order))
                else
                    testCase.verifyLessThan(D.Order,1.5,What+"without the derivative of a_w the remainder should be first order (is the test sensitive?)")
                end
            end
            delete("BasalFrictionalMeltRate.m") ;
            clear BasalFrictionalMeltRate BasalFrictionalMeltIntPoints
            rehash ;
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


function C=S0CtrlVar()
% (7 Dec 2026) default CtrlVar, for tests that only need the physical parameters
C=Ua2D_DefaultParameters() ;
end
