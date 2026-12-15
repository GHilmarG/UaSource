function [KCq,KCC,KCB]=JhdotC(CtrlVar,MUA,F,Meas)

%% Gauss-Newton blocks of the dh/dt misfit with respect to C, due to the basal melt from frictional heating
%
%   [KCq,KCC]=JhdotC(CtrlVar,MUA,F,Meas)
%
% (7 Dec 2026) With CtrlVar.BasalFrictionalMelt.isOn the modelled dh/dt, hdot = a - a_w - div(rho v h)/rho, depends directly on C through
% a_w (BasalFrictionalMeltIntPoint.m), d hdot/d C_j = -dawdC N_j, and so the dh/dt misfit J = (1/(2 Area)) int w (hdot-hdot_obs)^2 has the
% Gauss-Newton blocks
%
%   KCq(i,[u_j v_j]) = (1/Area) int w (d hdot/d C_i)(d hdot/d [u_j v_j]) ,    KCC(i,j) = (1/Area) int w (d hdot/d C_i)(d hdot/d C_j)
%
% with d hdot/d u_j = -(kx N_j + h dN_j/dx + dawdu N_j) as in Jqq.m. KCq is N x 2N (rows C, columns u and v), KCC is N x N; both with respect
% to log10(C) if CtrlVar.Inverse.InvertFor contains logC. They are added to the C rows of K_pq and the C-C block of K_pp
% (AssembleHessianBlocks.m). The terms proportional to the residual (second derivatives of a_w) are not included, also not for the full
% Hessian. (15 Dec 2026) For the -blocks- dh/dt misfit method the same blocks are (A GC)' W (A Gq) etc, see dhdtObservationMisfit.m.
%
% KCB (7 Dec 2026, inversion for B and C): the C-B block, KCB(i,j) = (1/Area) int w (d hdot/d C_i)(d hdot/d B_j), with
% d hdot/d B_j = -dh/dB_j (S_j+dawdh N_j) + dawdH N_j (see JhdotBB.m); N x N, rows C (log10 C if inverting for logC), columns B.
%
% See also: Jqq.m, EvaluateJhdotAndDerivatives.m, BasalFrictionalMeltIntPoint.m, JhdotBq.m
%%

% (15 Dec 2026) -blocks- formulation: Gauss-Newton blocks from the Jacobians at the integration points (dhdtObservationMisfit.m),
%   KCq = (A GC)' W [A Gu  A Gv] ,  KCC = (A GC)' W (A GC) ,  KCB = (A GC)' W (A Gh diag(dh/dB) - A GH)
% with d hdot/d B_j = d hdot/d h (dh/dB_j) + d hdot/d H (dH/dB_j), dH/dB=-1 (H=S-B).
if dhdtMisfitMethod(CtrlVar)~="-nodal-integral-"
    [~,~,~,~,Mats]=dhdtObservationMisfit(CtrlVar,MUA,F,Meas,"Jacobians") ;
    N=MUA.Nnodes ;
    m=numel(Mats.w) ;
    WAGC=spdiags(Mats.w,0,m,m)*Mats.AGC ;
    KCq=[WAGC'*Mats.AGu WAGC'*Mats.AGv] ;
    KCC=Mats.AGC'*WAGC ;
    KCC=(KCC+KCC')/2 ;
    KCB=[] ;
    if contains(CtrlVar.Inverse.InvertFor,"-B-")
        [~,dhdB]=dGeometrydB(CtrlVar,F.s,F.S,F.B,F.b,F.rho,F.rhow) ;
        KCB=WAGC'*(Mats.AGh*spdiags(dhdB(:),0,N,N)-Mats.AGH) ;
    end
    if contains(lower(CtrlVar.Inverse.InvertFor),'logc')
        D=spdiags(log(10)*F.C(:),0,N,N) ;
        KCq=D*KCq ;
        KCC=D*KCC*D ;
        if ~isempty(KCB)
            KCB=D*KCB ;
        end
    end
    return
end

Nele=MUA.Nele ;
nod=MUA.nod ;
N=MUA.Nnodes ;
ndim=2 ;
Area=MUA.Area ;
if isempty(MUA.Deriv) || isempty(MUA.DetJ)
    [MUA.Deriv,MUA.DetJ]=CalcMuaMeshDerivatives(CtrlVar,MUA) ;
end
AW=BasalFrictionalMeltIntPoints(CtrlVar,MUA,F) ;   % (7 Dec 2026) cached, all integration points
% (7 Dec 2026) cached for the last state: Jpq.m and Jpp.m both need the blocks for the same state
persistent Cache
Key={AW,F.h,F.rho,F.ub,F.vb,F.C,F.B,F.S,F.s,F.b,full(diag(Meas.dhdtCov)),string(CtrlVar.Inverse.InvertFor),MUA.connectivity,MUA.Nnodes} ;
if ~isempty(Cache) && isequal(Cache.Key,Key)
    KCq=Cache.KCq ;
    KCC=Cache.KCC ;
    KCB=Cache.KCB ;
    return
end
hnod=reshape(F.h(MUA.connectivity,1),Nele,nod) ;
rhonod=reshape(F.rho(MUA.connectivity,1),Nele,nod) ;
dhdtW=1./full(diag(Meas.dhdtCov)) ;
wnod=reshape(dhdtW(MUA.connectivity,1),Nele,nod) ;

XCu=zeros(Nele,nod,nod) ;
XCv=zeros(Nele,nod,nod) ;
XCC=zeros(Nele,nod,nod) ;
NeedB=contains(CtrlVar.Inverse.InvertFor,"-B-") ;   % (7 Dec 2026) the C-B block whenever B is inverted for (not depending on nargout, so that the cache serves all callers; not isABC.m, which rejects the linear -C- used in the block tests)
XCP=zeros(Nele,nod,nod) ;
XCR=zeros(Nele,nod,nod) ;
unod=reshape(F.ub(MUA.connectivity,1),Nele,nod) ;
vnod=reshape(F.vb(MUA.connectivity,1),Nele,nod) ;
% (7 Dec 2026) compiled kernel (JhdotCKernel.m), if CtrlVar.InverseMatrixAssembly.CompiledKernel=true
UsedCompiled=false ;
if exist("InverseKernelCompiled","file")==2
    [ok,X]=InverseKernelCompiled("JhdotC",CtrlVar,MUA,{F.h,F.rho,F.ub,F.vb,dhdtW,Area,AW.dawdu,AW.dawdv,AW.dawdh,AW.dawdC,AW.dawdH,double(NeedB)}) ;
    if ok
        XCu=X{1} ; XCv=X{2} ; XCC=X{3} ; XCP=X{4} ; XCR=X{5} ;
        UsedCompiled=true ;
    end
end
if ~UsedCompiled
for Iint=1:MUA.nip
    fun=shape_fun(Iint,ndim,nod,MUA.points) ;
    Deriv=MUA.Deriv(:,:,:,Iint) ;
    Dx=reshape(Deriv(:,1,:),Nele,nod) ;
    Dy=reshape(Deriv(:,2,:),Nele,nod) ;
    detJw=MUA.DetJ(:,Iint)*MUA.weights(Iint) ;
    hint=hnod*fun ;
    rhoint=rhonod*fun ;
    wint=wnod*fun ;
    kx=sum(Dx.*hnod,2)+hint.*sum(Dx.*rhonod,2)./rhoint ;
    ky=sum(Dy.*hnod,2)+hint.*sum(Dy.*rhonod,2)./rhoint ;
    dawdu=AW.dawdu(:,Iint) ; dawdv=AW.dawdv(:,Iint) ; dawdh=AW.dawdh(:,Iint) ; dawdC=AW.dawdC(:,Iint) ; dawdH=AW.dawdH(:,Iint) ;
    Gx=kx.*fun.'+hint.*Dx+dawdu.*fun.' ;
    Gy=ky.*fun.'+hint.*Dy+dawdv.*fun.' ;
    W=wint.*detJw/Area ;
    if NeedB   % P_j = S_j + dawdh N_j (through h), R_j = dawdH N_j (through H), as in JhdotBB.m
        uint=unod*fun ; vint=vnod*fun ;
        dudx=sum(Dx.*unod,2) ; dvdy=sum(Dy.*vnod,2) ;
        drhodx=sum(Dx.*rhonod,2) ; drhody=sum(Dy.*rhonod,2) ;
        P=(Dx+(drhodx./rhoint).*fun.').*uint+dudx.*fun.'+(Dy+(drhody./rhoint).*fun.').*vint+dvdy.*fun.'+dawdh.*fun.' ;
        R=dawdH.*fun.' ;
    end
    for i=1:nod
        WCi=W.*dawdC*fun(i) ;
        for j=1:nod
            XCu(:,i,j)=XCu(:,i,j)+WCi.*Gx(:,j) ;
            XCv(:,i,j)=XCv(:,i,j)+WCi.*Gy(:,j) ;
            XCC(:,i,j)=XCC(:,i,j)+WCi.*dawdC*fun(j) ;
            if NeedB
                XCP(:,i,j)=XCP(:,i,j)+WCi.*P(:,j) ;
                XCR(:,i,j)=XCR(:,i,j)+WCi.*R(:,j) ;
            end
        end
    end
end
end

KCq=[AssembleNodalBlock(MUA,XCu,"RowCol") AssembleNodalBlock(MUA,XCv,"RowCol")] ;
KCC=AssembleNodalBlock(MUA,XCC,"RowCol") ;
KCC=(KCC+KCC')/2 ;
KCB=[] ;
if NeedB
    [~,dhdB]=dGeometrydB(CtrlVar,F.s,F.S,F.B,F.b,F.rho,F.rhow) ;
    KCB=AssembleNodalBlock(MUA,XCP,"RowCol")*spdiags(dhdB(:),0,N,N)-AssembleNodalBlock(MUA,XCR,"RowCol") ;
end

if contains(lower(CtrlVar.Inverse.InvertFor),'logc')
    D=spdiags(log(10)*F.C(:),0,N,N) ;
    KCq=D*KCq ;
    KCC=D*KCC*D ;
    if NeedB
        KCB=D*KCB ;
    end
end


Cache.Key=Key ;
Cache.KCq=KCq ;
Cache.KCC=KCC ;
Cache.KCB=KCB ;

end
