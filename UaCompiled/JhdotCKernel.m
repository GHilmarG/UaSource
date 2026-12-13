function Xmat=JhdotCKernel(MUA,Deriv,DetJ,conn,hv,rhov,uv,vv,wv,Area,dawdu,dawdv,dawdh,dawdC,dawdH,NeedB,R) %#ok<INUSD>

%% Element kernel of JhdotC.m (Gauss-Newton blocks of the dh/dt misfit with respect to C, basal frictional melt), compiled (7 Dec 2026)
%
% Entry point for code generation (BuildUaCompiled.m, variants "JhdotC" and "JhdotC_n3i6"), called through InverseKernelCompiled.m from
% JhdotC.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. The same terms as the loop of JhdotC.m, for one element and one
% integration point. dawdu ... dawdH: Nele x nip, the derivatives of a_w at the integration points (BasalFrictionalMeltIntPoints.m);
% wv: 1./diag(Meas.dhdtCov); NeedB: 1 if B is inverted for (then the blocks through h (P) and H (R) for the C-B block).
%
% Output: Xmat(:,e)=[kCu(:) ; kCv(:) ; kCC(:) ; kCP(:) ; kCR(:)], each nod x nod, k(i,j): row i (C node), column j (u, v, C or B node).
%
% Interpreted, this function is slow.
%%

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;
N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;
UseB=NeedB>0 ;

Xmat=coder.nullcopy(zeros(5*nod*nod,Nele)) ;

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; rhon=rhov(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; wn=wv(idx).' ;
    kCu=zeros(nod,nod) ; kCv=zeros(nod,nod) ; kCC=zeros(nod,nod) ; kCP=zeros(nod,nod) ; kCR=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ; funR=fun.' ;
        Dx=reshape(Deriv(e,1,:,Iint),1,nod) ;
        Dy=reshape(Deriv(e,2,:,Iint),1,nod) ;
        detJw=DetJ(e,Iint)*weights(Iint) ;
        hint=hn*fun ; rhoint=rhon*fun ; wint=wn*fun ;
        drhodx=Dx*rhon.' ; drhody=Dy*rhon.' ;
        kx=Dx*hn.'+hint*drhodx/rhoint ;
        ky=Dy*hn.'+hint*drhody/rhoint ;
        Gx=kx*funR+hint*Dx+dawdu(e,Iint)*funR ;
        Gy=ky*funR+hint*Dy+dawdv(e,Iint)*funR ;
        P=zeros(1,nod) ; Rv=zeros(1,nod) ;
        if UseB
            uint=un*fun ; vint=vn*fun ;
            dudx=Dx*un.' ; dvdy=Dy*vn.' ;
            P=(Dx+(drhodx/rhoint)*funR)*uint+dudx*funR+(Dy+(drhody/rhoint)*funR)*vint+dvdy*funR+dawdh(e,Iint)*funR ;
            Rv=dawdH(e,Iint)*funR ;
        end
        W=wint*detJw/Area ;
        dC=dawdC(e,Iint) ;
        for i=1:nod
            WCi=W*dC*fun(i) ;
            for j=1:nod
                kCu(i,j)=kCu(i,j)+WCi*Gx(j) ;
                kCv(i,j)=kCv(i,j)+WCi*Gy(j) ;
                kCC(i,j)=kCC(i,j)+WCi*dC*fun(j) ;
                if UseB
                    kCP(i,j)=kCP(i,j)+WCi*P(j) ;
                    kCR(i,j)=kCR(i,j)+WCi*Rv(j) ;
                end
            end
        end
    end
    Xmat(:,e)=[kCu(:) ; kCv(:) ; kCC(:) ; kCP(:) ; kCR(:)] ;
end

end
