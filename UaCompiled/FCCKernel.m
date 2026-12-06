function Xmat=FCCKernel(MUA,Deriv,DetJ,conn,hv,Bv,Sv,rhov,Cv,mv,uv,vv,Pxv,Pyv,kHe,rhow,R) %#ok<INUSL> (Deriv)

%% Element kernel of FCC.m (second derivative of the adjoint-weighted uv residual with respect to C), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "FCC" and "FCC_n3i6"), called through InverseKernelCompiled.m
% from FCC.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
% code by a loop over elements (parfor, OpenMP), with the loop over integration points inside, and the same terms written for one
% element and one integration point. The pointwise functions are called with scalar arguments.
%
% Inputs: MUA (Nele, nod, nip, points, weights), MUA.Deriv and MUA.DetJ as separate arrays, the connectivity, nodal vectors
% (Nnodes x 1; the nodal values of each element are gathered here), and R, the run-time parameters (MakeKernelParamsFlex.m).
%
% Output: Xmat, the element matrices, element-major: Xmat(:,e)=k(:), k(a,b) = H(e,a,b) of FCC.m (row a, column b), before the conversion to log10(C).
% InverseKernelCompiled.m reshapes them into Nele x nod x nod arrays, in the storage order of the vectorised code.
%
% Interpreted, this function is slow.
%%

% kHe: kH=1/l of the grounding-line mask at the integration points (Nele x nip), or a scalar (IntegrationPointkH.m). As FCC.m, this is
% written for the Weertman sliding law.

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;   % upper bounds, so that the per-element arrays can be allocated statically

N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;
Xmat=coder.nullcopy(zeros(1*nod*nod,Nele)) ;

CV=R ; C0=CV.Czero ; u0=CV.SpeedZero ;
ScalarkH=size(kHe,1)==1 ;
nkH=size(kHe,2) ;

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; Bn=Bv(idx).' ; Sn=Sv(idx).' ; rhon=rhov(idx).' ; Cn=Cv(idx).' ; mn=mv(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; Pxn=Pxv(idx).' ; Pyn=Pyv(idx).' ;
    k=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        h=hn*fun ;
        hf=rhow*((Sn-Bn)*fun)/(rhon*fun) ;
        u=un*fun ; v=vn*fun ;
        u_e=sqrt(u*u+v*v+u0^2) ;
        [C,dCeffdC,d2CeffdCdC]=SmoothFloor(Cn*fun,CV.Cmin,CV.CminWidth) ;
        m=mn*fun ;
        Psix=Pxn*fun ; Psiy=Pyn*fun ;
        if ScalarkH
            kh=kHe(1,min(Iint,nkH)) ;
        else
            kh=kHe(e,min(Iint,nkH)) ;
        end
        G=HeavisideApprox(kh,h-hf,CV.Hh0) ;
        CC=C+C0 ;
        tBeta=(u_e/CC)^(1/m) ;
        dGbeta2dC=-G*(1/m)*tBeta/(CC*u_e) ;
        d2Gbeta2dCC=G*((1+m)/m^2)*tBeta/(CC^2*u_e) ;
        Kern=d2Gbeta2dCC*dCeffdC^2+dGbeta2dC*d2CeffdCdC ;
        w=Kern*(Psix*u+Psiy*v)*(DetJ(e,Iint)*weights(Iint)) ;
        for b=1:nod
            for a=1:nod
                k(a,b)=k(a,b)+w*(fun(a)*fun(b)) ;
            end
        end
    end
    Xmat(:,e)=k(:) ;
end

end
