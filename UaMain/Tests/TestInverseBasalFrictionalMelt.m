classdef TestInverseBasalFrictionalMelt < matlab.unittest.TestCase
    % (7 Dec 2026) The basal melt due to frictional heating (CtrlVar.BasalFrictionalMelt) in the inverse problem: the modelled dh/dt
    % contains -a_w, which depends on u, v and C (EvaluateJhdotAndDerivatives.m, Misfit.m, Jqq.m, JhdotC.m).
    %
%   - testGradient: also checks that the Hessian-vector products (AssembleHessianBlocks.m) and the direct-adjoint Hessian
%     (CalcDirectAdjointHessian.m) agree (both without the residual-weighted second derivatives of a_w)
    %   - testGradient: the gradient of the cost function (adjoint, with the new explicit derivative with respect to C) against finite
    %     differences, for the inversion for A, C, A and C, B, B and C, A, B and C with velocity and dh/dt data (TestInverseHessianEndToEnd.m with the frictional
    %     melt switched on in its synthetic problem; only its gradient test is used, as its direct-adjoint Hessian does not include a_w)
    %   - testGaussNewtonBlocks: the Gauss-Newton blocks of the dh/dt misfit (the dh/dt part of Jqq.m and JhdotC.m) against the bilinear form
    %     sum(w (J_r d1)(J_r d2)), with J_r d the derivative of the residual at the integration points by finite differences
    %
    %   runtests("TestInverseBasalFrictionalMelt")

    methods (Test)

        function testGradient(testCase)
            Cases=["-logAGlen-" "-uv-dhdt-" ; "-logC-" "-uv-dhdt-" ; "-logAGlen-logC-" "-uv-dhdt-" ; "-B-" "-uv-dhdt-" ; "-B-logC-" "-uv-dhdt-" ; "-logAGlen-B-logC-" "-uv-dhdt-"] ;
            evalc("R=TestInverseHessianEndToEnd(Cases=Cases,BasalFrictionalMelt=true,Mutations=false) ;") ;
            for k=1:numel(R.Cases)
                testCase.verifyTrue(R.Cases(k).GradPassed,"gradient with frictional melt, invert for "+R.Cases(k).InvertFor)
                % (7 Dec 2026) the Hessian-vector products and the direct-adjoint Hessian use the same blocks, also with the frictional melt
                testCase.verifyLessThan(R.Cases(k).HVPError,1e-6,"HVP against the direct-adjoint Hessian with frictional melt, invert for "+R.Cases(k).InvertFor)
            end
        end

        function testGaussNewtonBlocks(testCase)
            % the Gauss-Newton blocks for (u,v,B,C): Jqq.m (dh/dt part), JhdotBq.m, JhdotBB.m, JhdotC.m (with the C-B block)
            S=SyntheticUvhState(3,20,[]) ;
            C=S.CtrlVar ;
            F=S.F1 ;
            MUA=S.MUA ;
            N=MUA.Nnodes ;
            C.BasalFrictionalMelt.isOn=true ;
            C.BasalFrictionalMelt.Fraction=100 ;
            C.SlidingLaw="Weertman" ;
            C.Inverse.InvertFor="-B-C-" ;
            C.Inverse.Measurements="-uv-dhdt-" ;
            C.InverseMatrixAssembly.CompiledKernel=false ;
            [F.b,F.h,F.GF]=Calc_bh_From_sBS(C,MUA,F.s,F.B,F.S,F.rho,F.rhow) ;   % geometry as in the inversion for B (s fixed)
            xi=(F.x-min(F.x))/(max(F.x)-min(F.x)) ;
            Meas=struct() ;
            Meas.us=F.ub ;
            Meas.vs=F.vb ;
            Meas.usCov=spdiags(100+0*xi,0,N,N) ;
            Meas.vsCov=Meas.usCov ;
            Meas.dhdtCov=spdiags((0.5+xi).^2,0,N,N) ;
            [~,Meas.dhdt]=dhdtExplicit([],C,MUA,F,S.BCs) ;
            C1=C ;
            C1.Inverse.Measurements="-uv-" ;
            Kd=Jqq(C,MUA,F,S.BCs,Meas)-Jqq(C1,MUA,F,S.BCs,Meas) ;
            KBq=JhdotBq(C,MUA,F,Meas,true) ;
            KBB=JhdotBB(C,MUA,F,Meas,true) ;
            [KCq,KCC,KCB]=JhdotC(C,MUA,F,Meas) ;
            H=[Kd KBq' KCq' ; KBq KBB KCB' ; KCq KCB KCC] ;
            [~,W]=ResidualIntPoints(C,MUA,F,Meas) ;
            rng(7) ;
            D=zeros(4*N,5) ;
            D(1:N,1)=randn(N,1) ;
            D(N+1:2*N,2)=randn(N,1) ;
            D(2*N+1:3*N,3)=randn(N,1) ;
            D(3*N+1:end,4)=randn(N,1).*F.C ;
            D(:,5)=randn(4*N,1) ;
            D(3*N+1:end,5)=D(3*N+1:end,5).*F.C ;
            ep=1e-5 ;
            JD=zeros(numel(W),5) ;
            for k=1:5
                JD(:,k)=(ResidualIntPoints(C,MUA,Perturbed(C,MUA,F,D(:,k),ep,N),Meas)-ResidualIntPoints(C,MUA,Perturbed(C,MUA,F,D(:,k),-ep,N),Meas))/(2*ep) ;
            end
            Ref=JD'*(W.*JD) ;
            Val=D'*H*D ;
            testCase.verifyLessThan(max(abs(Val-Ref),[],'all')/max(abs(Ref),[],'all'),1e-6,"Gauss-Newton blocks of the dh/dt misfit with frictional melt")
            % sensitivity: without the new a_w blocks for C (and the C-B coupling) the bilinear forms differ clearly
            H0=[Kd KBq' 0*KCq' ; KBq KBB 0*KCB' ; 0*KCq 0*KCB 0*KCC] ;
            testCase.verifyGreaterThan(max(abs(D'*H0*D-Ref),[],'all')/max(abs(Ref),[],'all'),1e-2,"the test is not sensitive to the C blocks")
        end

    end
end

function [r,W]=ResidualIntPoints(CtrlVar,MUA,F,Meas)
% residual of the dh/dt misfit at all integration points, and the weights w detJw/Area, as in EvaluateJhdotAndDerivatives.m
Nele=MUA.Nele ;
nod=MUA.nod ;
kHe=IntegrationPointkH(CtrlVar,MUA,F) ;
In=@(f) reshape(f(MUA.connectivity,1),Nele,nod) ;
an=In(F.as)+In(F.ab) ;
hn=In(F.h) ;
un=In(F.ub) ;
vn=In(F.vb) ;
rn=In(F.rho) ;
mn=In(Meas.dhdt) ;
wn=In(1./full(diag(Meas.dhdtCov))) ;
r=zeros(Nele,MUA.nip) ;
W=zeros(Nele,MUA.nip) ;
for Iint=1:MUA.nip
    fun=shape_fun(Iint,2,nod,MUA.points) ;
    Dx=reshape(MUA.Deriv(:,1,:,Iint),Nele,nod) ;
    Dy=reshape(MUA.Deriv(:,2,:,Iint),Nele,nod) ;
    h=hn*fun ;
    u=un*fun ;
    v=vn*fun ;
    rho=rn*fun ;
    divq=rho.*sum(Dx.*hn,2).*u+rho.*h.*sum(Dx.*un,2)+sum(Dx.*rn,2).*h.*u+rho.*sum(Dy.*hn,2).*v+rho.*h.*sum(Dy.*vn,2)+sum(Dy.*rn,2).*h.*v ;
    hdot=an*fun-divq./rho-BasalFrictionalMeltIntPoint(CtrlVar,MUA,F,fun,kHe(:,min(Iint,end))) ;
    r(:,Iint)=hdot-mn*fun ;
    W(:,Iint)=(wn*fun).*MUA.DetJ(:,Iint)*MUA.weights(Iint)/MUA.Area ;
end
r=r(:) ;
W=W(:) ;
end

function Fp=Perturbed(C,MUA,F,d,ep,N)
% perturbation of (u,v,B,C); the geometry follows B as in the inversion for B (p2F.m: s fixed)
Fp=F ;
Fp.ub=F.ub+ep*d(1:N) ;
Fp.vb=F.vb+ep*d(N+1:2*N) ;
Fp.B=F.B+ep*d(2*N+1:3*N) ;
Fp.C=F.C+ep*d(3*N+1:4*N) ;
[Fp.b,Fp.h,Fp.GF]=Calc_bh_From_sBS(C,MUA,Fp.s,Fp.B,Fp.S,Fp.rho,Fp.rhow) ;
end
