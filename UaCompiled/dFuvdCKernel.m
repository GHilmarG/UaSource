function Xmat=dFuvdCKernel(MUA,Deriv,DetJ,conn,hv,uv,vv,Cv,mv,qv,mukv,V0v,Bv,Sv,rhov,kHe,rhow,g,R) %#ok<INUSL> (Deriv)

%% Element kernel of dFuvdC.m (derivative of the uv residual with respect to C), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "dFuvdC" and "dFuvdC_n3i6"), called through InverseKernelCompiled.m
% from dFuvdC.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
% code by a loop over elements (parfor, OpenMP), with the loop over integration points inside, and the same terms written for one
% element and one integration point. The pointwise functions are called with scalar arguments.
%
% Inputs: MUA (Nele, nod, nip, points, weights), MUA.Deriv and MUA.DetJ as separate arrays, the connectivity, nodal vectors
% (Nnodes x 1; the nodal values of each element are gathered here), and R, the run-time parameters (MakeKernelParamsFlex.m).
%
% Output: Xmat, the element matrices, element-major: Xmat(:,e)=[k1(:) ; k2(:) ; ...], each k a nod x nod matrix. InverseKernelCompiled.m
% reshapes them into Nele x nod x nod arrays, in the storage order of the vectorised code, which are then assembled as there.
%
% Interpreted, this function is slow.
%%

% kHe: kH=1/l of the grounding-line mask at the integration points (Nele x nip), or a scalar (IntegrationPointkH.m). qv, mukv and V0v
% are as in dFuvdC.m (zeros if not used by the sliding law). Deriv is not used (no derivatives in this term), but kept so that all
% inverse kernels have the same first inputs.

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;
CV=R ;

N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;
ScalarkH=size(kHe,1)==1 ;
nkH=size(kHe,2) ;

Xmat=coder.nullcopy(zeros(2*nod*nod,Nele)) ;   % [kx(:) ; ky(:)], k(Inod,Jnod) = dFx/dC(e,Inod,Jnod) of dFuvdC.m (row Inod, column Jnod)

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; Cn=Cv(idx).' ; mn=mv(idx).' ; qn=qv(idx).' ; mukn=mukv(idx).' ; V0n=V0v(idx).' ;
    Bn=Bv(idx).' ; Sn=Sv(idx).' ; rhon=rhov(idx).' ;
    kx=zeros(nod,nod) ; ky=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        detJw=DetJ(e,Iint)*weights(Iint) ;
        hint=hn*fun ; uint=un*fun ; vint=vn*fun ;
        [Cint,dCeffdC]=SmoothFloor(Cn*fun,CV.Cmin,CV.CminWidth) ;
        mint=mn*fun ; qint=qn*fun ; mukint=mukn*fun ; V0int=V0n*fun ;
        Bint=Bn*fun ; Sint=Sn*fun ; Hint=Sint-Bint ; rhoint=rhon*fun ;
        hfint=rhow*Hint/rhoint ;
        if ScalarkH
            kh=kHe(1,min(Iint,nkH)) ;
        else
            kh=kHe(e,min(Iint,nkH)) ;
        end
        Heint=HeavisideApprox(kh,hint-hfint,CV.Hh0) ;
        dtaudC=BasalDragdC(CV,Heint,hint,Hint,rhoint,rhow,g,uint,vint,Cint,mint,qint,mukint,V0int) ;
        dtaudC=dtaudC(1)*dCeffdC(1) ;
        for Jnod=1:nod
            for Inod=1:nod
                kx(Inod,Jnod)=kx(Inod,Jnod)+dtaudC*uint*fun(Inod)*fun(Jnod)*detJw ;
                ky(Inod,Jnod)=ky(Inod,Jnod)+dtaudC*vint*fun(Inod)*fun(Jnod)*detJw ;
            end
        end
    end
    Xmat(:,e)=[kx(:) ; ky(:)] ;
end

end
