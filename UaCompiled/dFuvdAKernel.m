function Xmat=dFuvdAKernel(MUA,Deriv,DetJ,conn,hv,uv,vv,Av,nv,R)

%% Element kernel of dFuvdA.m (derivative of the uv residual with respect to A), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "dFuvdA" and "dFuvdA_n3i6"), called through InverseKernelCompiled.m
% from dFuvdA.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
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

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;   % upper bounds, so that the per-element arrays can be allocated statically
CV=R ;
CV.EffectiveViscosity.CalculateDerivatives=false ;   % as in dFuvdA.m (detadA is calculated regardless)

N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;

Xmat=coder.nullcopy(zeros(2*nod*nod,Nele)) ;   % [kx(:) ; ky(:)], k(Inod,Jnod) = dFx/dA(e,Inod,Jnod) of dFuvdA.m (row Inod, column Jnod)

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; An=Av(idx).' ; nn=nv(idx).' ;
    kx=zeros(nod,nod) ; ky=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        Dx=reshape(Deriv(e,1,:,Iint),1,nod) ;
        Dy=reshape(Deriv(e,2,:,Iint),1,nod) ;
        detJw=DetJ(e,Iint)*weights(Iint) ;
        hint=hn*fun ;
        [Aint,dAeffdA]=SmoothFloor(An*fun,CV.AGlenmin,CV.AGlenminWidth) ;
        nint=nn*fun ;
        exx=Dx*un.' ; eyy=Dy*vn.' ; exy=0.5*(Dx*vn.'+Dy*un.') ;
        [~,~,~,dEtadA]=EffectiveViscositySSTREAM(CV,Aint,nint,exx,eyy,exy) ;
        dEtadA=dEtadA(1)*dAeffdA(1) ;
        for Jnod=1:nod
            for Inod=1:nod
                kx(Inod,Jnod)=kx(Inod,Jnod)+hint*dEtadA*((4*exx+2*eyy)*Dx(Inod)+2*exy*Dy(Inod))*fun(Jnod)*detJw ;
                ky(Inod,Jnod)=ky(Inod,Jnod)+hint*dEtadA*((4*eyy+2*exx)*Dy(Inod)+2*exy*Dx(Inod))*fun(Jnod)*detJw ;
            end
        end
    end
    Xmat(:,e)=[kx(:) ; ky(:)] ;
end

end
