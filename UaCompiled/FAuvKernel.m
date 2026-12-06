function Xmat=FAuvKernel(MUA,Deriv,DetJ,conn,hv,uv,vv,Av,nv,Pxv,Pyv,R)

%% Element kernel of FAuv.m (mixed second derivative of the adjoint-weighted uv residual with respect to A and u, v), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "FAuv" and "FAuv_n3i6"), called through InverseKernelCompiled.m
% from FAuv.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
% code by a loop over elements (parfor, OpenMP), with the loop over integration points inside, and the same terms written for one
% element and one integration point. The pointwise functions are called with scalar arguments.
%
% Inputs: MUA (Nele, nod, nip, points, weights), MUA.Deriv and MUA.DetJ as separate arrays, the connectivity, nodal vectors
% (Nnodes x 1; the nodal values of each element are gathered here), and R, the run-time parameters (MakeKernelParamsFlex.m).
%
% Output: Xmat, the element matrices, element-major: Xmat(:,e)=[hu(:) ; hv(:)], h(Inod,Lnod) = Hu(e,Inod,Lnod) of FAuv.m (row Inod, column Lnod), before the conversion to log10(A).
% InverseKernelCompiled.m reshapes them into Nele x nod x nod arrays, in the storage order of the vectorised code.
%
% Interpreted, this function is slow.
%%

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;   % upper bounds, so that the per-element arrays can be allocated statically

N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;
Xmat=coder.nullcopy(zeros(2*nod*nod,Nele)) ;

CV=R ;
CV.EffectiveViscosity.CalculateDerivatives=true ;   % as in FAuv.m: E and detadA are needed

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; An=Av(idx).' ; nn=nv(idx).' ; Pxn=Pxv(idx).' ; Pyn=Pyv(idx).' ;
    hu=zeros(nod,nod) ; hvv=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        Dx=reshape(Deriv(e,1,:,Iint),1,nod) ;
        Dy=reshape(Deriv(e,2,:,Iint),1,nod) ;
        h=hn*fun ;
        n=nn*fun ;
        [A,dAeffdA]=SmoothFloor(An*fun,CV.AGlenmin,CV.AGlenminWidth) ;
        dudx=Dx*un.' ; dvdy=Dy*vn.' ; dudy=Dy*un.' ; dvdx=Dx*vn.' ;
        dPsixdx=Dx*Pxn.' ; dPsiydx=Dx*Pyn.' ; dPsixdy=Dy*Pxn.' ; dPsiydy=Dy*Pyn.' ;
        detJw=DetJ(e,Iint)*weights(Iint) ;
        exx=dudx ; eyy=dvdy ; exy=0.5*(dudy+dvdx) ;
        [~,E,~,detadA]=EffectiveViscositySSTREAM(CV,A,n,exx,eyy,exy) ;
        E=E(1) ; detadA=detadA(1) ;
        E1_uv=4*dudx+2*dvdy ; E2_uv=dudy+dvdx ; F1_uv=4*dvdy+2*dudx ;
        E1_P=4*dPsixdx+2*dPsiydy ; E2_P=dPsixdy+dPsiydx ; F1_P=4*dPsiydy+2*dPsixdx ;
        Stilde=detadA*dAeffdA ;
        Rtilde=-E/(2*n*A)*dAeffdA ;
        Theta=E1_uv*dPsixdx+E2_uv*dPsixdy+F1_uv*dPsiydy+E2_uv*dPsiydx ;
        K1=h*(Rtilde*Theta*E1_uv+Stilde*E1_P) ;
        K2=h*(Rtilde*Theta*E2_uv+Stilde*E2_P) ;
        K3=h*(Rtilde*Theta*F1_uv+Stilde*F1_P) ;
        for Lnod=1:nod
            for Inod=1:nod
                hu(Inod,Lnod)=hu(Inod,Lnod)+fun(Inod)*(K1*Dx(Lnod)+K2*Dy(Lnod))*detJw ;
                hvv(Inod,Lnod)=hvv(Inod,Lnod)+fun(Inod)*(K2*Dx(Lnod)+K3*Dy(Lnod))*detJw ;
            end
        end
    end
    Xmat(:,e)=[hu(:) ; hvv(:)] ;
end

end
