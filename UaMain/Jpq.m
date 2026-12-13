function KJpq=Jpq(CtrlVar,MUA,F,Meas,GaussNewton)

%% The part of K_pq due to the explicit dependence of the misfit on the parameters p (the data part of the mixed p-q Hessian block)
%
%   KJpq=Jpq(CtrlVar,MUA,F,Meas,GaussNewton)
%
% (7 Dec 2026) Np x 2N, rows ordered (A,B,C) as the inverted fields, columns (u,v). Non-zero only with dh/dt data: the B rows from
% JhdotBq.m (the dh/dt misfit depends on B through h), and, with the basal melt due to frictional heating (CtrlVar.BasalFrictionalMelt),
% the C rows from JhdotC.m (the dh/dt misfit then depends on C through a_w). Used by AssembleHessianBlocks.m (Hessian-vector products),
% Hess_qp.m and CalcDirectAdjointHessian.m, so that the direct-adjoint Hessian and the Hessian-vector products use the same blocks.
% GaussNewton=true leaves out the residual-weighted terms of JhdotBq.m (JhdotC.m has only Gauss-Newton terms).
%
% See also: Jpp.m, JhdotBq.m, JhdotC.m
%%

if nargin<5 || isempty(GaussNewton)
    GaussNewton=false ;
end

[isA,isB,isC]=isABC(CtrlVar) ;
N=MUA.Nnodes ;
KJpq=sparse((isA+isB+isC)*N,2*N) ;
[~,is_dhdt_meas]=is_uv_dhdt_Meas(CtrlVar) ;
if ~is_dhdt_meas
    return
end

if isB
    iB=isA*N+(1:N) ;
    KJpq(iB,:)=JhdotBq(CtrlVar,MUA,F,Meas,GaussNewton) ;
end
if isC && isfield(CtrlVar,"BasalFrictionalMelt") && CtrlVar.BasalFrictionalMelt.isOn
    iC=(isA+isB)*N+(1:N) ;
    KJpq(iC,:)=JhdotC(CtrlVar,MUA,F,Meas) ;
end

end
