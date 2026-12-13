function Xmat=FAAKernel(MUA,Deriv,DetJ,conn,hv,Av,nv,uv,vv,Pxv,Pyv,R)

%% Element kernel of FAA.m (second derivative of the adjoint-weighted uv residual with respect to A), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "FAA" and "FAA_n3i6"), called through InverseKernelCompiled.m
% from FAA.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
% code by a loop over elements (parfor, OpenMP), with the loop over integration points inside, and the same terms written for one
% element and one integration point. The pointwise functions are called with scalar arguments.
%
% Inputs: MUA (Nele, nod, nip, points, weights), MUA.Deriv and MUA.DetJ as separate arrays, the connectivity, nodal vectors
% (Nnodes x 1; the nodal values of each element are gathered here), and R, the run-time parameters (MakeKernelParamsFlex.m).
%
% Output: Xmat, the element matrices, element-major: Xmat(:,e)=k(:), k(a,b) = H(e,a,b) of FAA.m (row a, column b), before the conversion to log10(A).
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
Xmat=coder.nullcopy(zeros(1*nod*nod,Nele)) ;

CV=R ;
CV.EffectiveViscosity.CalculateDerivatives=false ;   % as in FAA.m

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; An=Av(idx).' ; nn=nv(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; Pxn=Pxv(idx).' ; Pyn=Pyv(idx).' ;
    k=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        Dx=reshape(Deriv(e,1,:,Iint),1,nod) ;
        Dy=reshape(Deriv(e,2,:,Iint),1,nod) ;
        h=hn*fun ;
        n=nn*fun ;
        [A,dAeffdA,d2AeffdAdA]=SmoothFloor(An*fun,CV.AGlenmin,CV.AGlenminWidth) ;
        dudx=Dx*un.' ; dudy=Dy*un.' ; dvdx=Dx*vn.' ; dvdy=Dy*vn.' ;
        dPsi_x_dx=Dx*Pxn.' ; dPsi_x_dy=Dy*Pxn.' ; dPsi_y_dx=Dx*Pyn.' ; dPsi_y_dy=Dy*Pyn.' ;
        exx=dudx ; eyy=dvdy ; exy=0.5*(dudy+dvdx) ;
        [~,~,~,detadA,d2etadAdA]=EffectiveViscositySSTREAM(CV,A,n,exx,eyy,exy) ;
        d2etadAdA=d2etadAdA(1)*dAeffdA(1)^2+detadA(1)*d2AeffdAdA(1) ;
        Temp=h*((4*exx+2*eyy)*dPsi_x_dx+2*exy*dPsi_x_dy+(4*eyy+2*exx)*dPsi_y_dy+2*exy*dPsi_y_dx) ;
        w=d2etadAdA*Temp*(DetJ(e,Iint)*weights(Iint)) ;
        for b=1:nod
            for a=1:nod
                k(a,b)=k(a,b)+w*(fun(a)*fun(b)) ;
            end
        end
    end
    Xmat(:,e)=k(:) ;
end

end
