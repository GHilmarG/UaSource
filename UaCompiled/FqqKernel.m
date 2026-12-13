function Xmat=FqqKernel(MUA,Deriv,DetJ,conn,hv,Sv,Bv,uv,vv,Pxv,Pyv,Av,nv,Cv,mv,rhov,kHe,rhow,R)

%% Element kernel of Fqq.m (second derivative of the adjoint-weighted uv residual with respect to u and v), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "Fqq" and "Fqq_n3i6"), called through InverseKernelCompiled.m
% from Fqq.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
% code by a loop over elements (parfor, OpenMP), with the loop over integration points inside, and the same terms written for one
% element and one integration point. The pointwise functions are called with scalar arguments.
%
% Inputs: MUA (Nele, nod, nip, points, weights), MUA.Deriv and MUA.DetJ as separate arrays, the connectivity, nodal vectors
% (Nnodes x 1; the nodal values of each element are gathered here), and R, the run-time parameters (MakeKernelParamsFlex.m).
%
% Output: Xmat, the element matrices, element-major: Xmat(:,e)=[fuu(:) ; fvv(:) ; fuv(:)], f(Knod,Inod) = Fuu(e,Knod,Inod) of Fqq.m (column Knod, row Inod).
% InverseKernelCompiled.m reshapes them into Nele x nod x nod arrays, in the storage order of the vectorised code.
%
% Interpreted, this function is slow.
%%

% As Fqq.m, written for the Weertman sliding law.

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;   % upper bounds, so that the per-element arrays can be allocated statically

N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;
Xmat=coder.nullcopy(zeros(3*nod*nod,Nele)) ;

CV=R ; Eps0=CV.EpsZero ; C0=CV.Czero ; u0=CV.SpeedZero ;
ScalarkH=size(kHe,1)==1 ;
nkH=size(kHe,2) ;

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; Sn=Sv(idx).' ; Bn=Bv(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; Pxn=Pxv(idx).' ; Pyn=Pyv(idx).' ;
    An=Av(idx).' ; nn=nv(idx).' ; Cn=Cv(idx).' ; mn=mv(idx).' ; rhon=rhov(idx).' ;
    fuu=zeros(nod,nod) ; fvv=zeros(nod,nod) ; fuv=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        Dx=reshape(Deriv(e,1,:,Iint),1,nod) ;
        Dy=reshape(Deriv(e,2,:,Iint),1,nod) ;
        h=hn*fun ; B=Bn*fun ; S=Sn*fun ; H=S-B ;
        u=un*fun ; v=vn*fun ;
        Px=Pxn*fun ; Py=Pyn*fun ;
        n=nn*fun ;
        A=SmoothFloor(An*fun,CV.AGlenmin,CV.AGlenminWidth) ;
        m=mn*fun ;
        C=SmoothFloor(Cn*fun,CV.Cmin,CV.CminWidth) ;
        rho=rhon*fun ;
        hf=rhow*H/rho ;
        if ScalarkH
            kh=kHe(1,min(Iint,nkH)) ;
        else
            kh=kHe(e,min(Iint,nkH)) ;
        end
        G=HeavisideApprox(kh,h-hf,CV.Hh0) ;
        dudx=Dx*un.' ; dudy=Dy*un.' ; dvdx=Dx*vn.' ; dvdy=Dy*vn.' ;
        dPxdx=Dx*Pxn.' ; dPxdy=Dy*Pxn.' ; dPydx=Dx*Pyn.' ; dPydy=Dy*Pyn.' ;
        E_1=4*dudx+2*dvdy ; E_2=dudy+dvdx ; F_1=4*dvdy+2*dudx ;
        e_eff=sqrt(dudx^2+dvdy^2+dudx*dvdy+0.25*(dvdx+dudy)^2+Eps0^2) ;
        u_e=sqrt(u^2+v^2+u0^2) ;
        tEta=(e_eff/A)^(1/n) ;
        p3=tEta/e_eff^3 ;
        p5=p3/e_eff^2 ;
        c1=(1-n)/(8*n)*p3 ;
        c2=((1-n)*(1-3*n))/(32*n^2)*p5 ;
        tBeta=(u_e/(C+C0))^(1/m) ;
        q3=tBeta/u_e^3 ;
        q5=q3/u_e^2 ;
        b1=(1-m)/m*q3 ;
        b2=(1-m)/m*q5 ;
        Weta=h*(E_1*dPxdx+E_2*(dPxdy+dPydx)+F_1*dPydy) ;
        Wbeta=G*(u*Px+v*Py) ;
        Q1=4*dPxdx+2*dPydy ; Q2=dPxdy+dPydx ; Q3=2*dPxdx+4*dPydy ;
        detJw=DetJ(e,Iint)*weights(Iint) ;
        WC2=Weta*c2*detJw ; WC1=Weta*c1*detJw ; HC1=h*c1*detJw ;
        Nuu=(Wbeta*(b2*((1-2*m)/m*u^2+v^2+u0^2))+2*G*b1*u*Px)*detJw ;
        Nvv=(Wbeta*(b2*((1-2*m)/m*v^2+u^2+u0^2))+2*G*b1*v*Py)*detJw ;
        Nuv=(Wbeta*(((1-3*m)/m)*b2*u*v)+G*b1*(v*Px+u*Py))*detJw ;
        T=E_1*Dx+E_2*Dy ; Sq=F_1*Dy+E_2*Dx ; Ru=Q1*Dx+Q2*Dy ; Rv=Q3*Dy+Q2*Dx ;
        for Inod=1:nod
            Ti=T(Inod) ; Si=Sq(Inod) ; Rui=Ru(Inod) ; Rvi=Rv(Inod) ; dxi=Dx(Inod) ; dyi=Dy(Inod) ;
            for K=1:nod
                PP=fun(Inod)*fun(K) ;
                fuu(K,Inod)=fuu(K,Inod)+WC2*(Ti*T(K))+4*WC1*(dxi*Dx(K)+0.25*dyi*Dy(K))+HC1*(Ti*Ru(K)+T(K)*Rui)+Nuu*PP ;
                fvv(K,Inod)=fvv(K,Inod)+WC2*(Si*Sq(K))+4*WC1*(dyi*Dy(K)+0.25*dxi*Dx(K))+HC1*(Si*Rv(K)+Sq(K)*Rvi)+Nvv*PP ;
                fuv(K,Inod)=fuv(K,Inod)+WC2*(Ti*Sq(K))+WC1*(2*dxi*Dy(K)+dyi*Dx(K))+HC1*(Ti*Rv(K)+Sq(K)*Rui)+Nuv*PP ;
            end
        end
    end
    Xmat(:,e)=[fuu(:) ; fvv(:) ; fuv(:)] ;
end

end
