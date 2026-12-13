function Xmat=FCuvKernel(MUA,Deriv,DetJ,conn,hv,Bv,Sv,rhov,uv,vv,Pxv,Pyv,Cv,mv,kHe,rhow,R) %#ok<INUSL> (Deriv)

%% Element kernel of FCuv.m (mixed second derivative of the adjoint-weighted uv residual with respect to C and u, v), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "FCuv" and "FCuv_n3i6"), called through InverseKernelCompiled.m
% from FCuv.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
% code by a loop over elements (parfor, OpenMP), with the loop over integration points inside, and the same terms written for one
% element and one integration point. The pointwise functions are called with scalar arguments.
%
% Inputs: MUA (Nele, nod, nip, points, weights), MUA.Deriv and MUA.DetJ as separate arrays, the connectivity, nodal vectors
% (Nnodes x 1; the nodal values of each element are gathered here), and R, the run-time parameters (MakeKernelParamsFlex.m).
%
% Output: Xmat, the element matrices, element-major: Xmat(:,e)=[hu(:) ; hv(:)], h(Inod,Jnod) = Hu(e,Inod,Jnod) of FCuv.m (row Inod, column Jnod), before the conversion to log10(C).
% InverseKernelCompiled.m reshapes them into Nele x nod x nod arrays, in the storage order of the vectorised code.
%
% Interpreted, this function is slow.
%%

% As FCuv.m, written for the Weertman sliding law.

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;   % upper bounds, so that the per-element arrays can be allocated statically

N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;
Xmat=coder.nullcopy(zeros(2*nod*nod,Nele)) ;

CV=R ; C0=CV.Czero ; u0=CV.SpeedZero ;
ScalarkH=size(kHe,1)==1 ;
nkH=size(kHe,2) ;

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; Bn=Bv(idx).' ; Sn=Sv(idx).' ; rhon=rhov(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; Pxn=Pxv(idx).' ; Pyn=Pyv(idx).' ; Cn=Cv(idx).' ; mn=mv(idx).' ;
    hu=zeros(nod,nod) ; hvv=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        h=hn*fun ;
        hf=rhow*((Sn-Bn)*fun)/(rhon*fun) ;
        u=un*fun ; v=vn*fun ;
        [C,dCeffdC]=SmoothFloor(Cn*fun,CV.Cmin,CV.CminWidth) ;
        m=mn*fun ;
        Psix=Pxn*fun ; Psiy=Pyn*fun ;
        if ScalarkH
            kh=kHe(1,min(Iint,nkH)) ;
        else
            kh=kHe(e,min(Iint,nkH)) ;
        end
        G=HeavisideApprox(kh,h-hf,CV.Hh0) ;
        detJw=DetJ(e,Iint)*weights(Iint) ;
        s2=u^2+v^2+u0^2 ;
        ducFx=G*(-1/m)*(C+C0)^(-1/m-1)*((1/m-1)*s2^((1-m)/(2*m)-1)*u*u+s2^((1-m)/(2*m))) ;
        dvcFx=G*(-1/m)*(C+C0)^(-1/m-1)*((1/m-1)*s2^((1-m)/(2*m)-1)*v*u) ;
        ducFy=G*(-1/m)*(C+C0)^(-1/m-1)*((1/m-1)*s2^((1-m)/(2*m)-1)*u*v) ;
        dvcFy=G*(-1/m)*(C+C0)^(-1/m-1)*((1/m-1)*s2^((1-m)/(2*m)-1)*v*v+s2^((1-m)/(2*m))) ;
        lu=(Psix*ducFx+Psiy*ducFy)*dCeffdC ;
        lv=(Psix*dvcFx+Psiy*dvcFy)*dCeffdC ;
        for Jnod=1:nod
            for Inod=1:nod
                hu(Inod,Jnod)=hu(Inod,Jnod)+lu*fun(Inod)*fun(Jnod)*detJw ;
                hvv(Inod,Jnod)=hvv(Inod,Jnod)+lv*fun(Inod)*fun(Jnod)*detJw ;
            end
        end
    end
    Xmat(:,e)=[hu(:) ; hvv(:)] ;
end

end
