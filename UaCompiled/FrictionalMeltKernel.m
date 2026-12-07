function Xout=FrictionalMeltKernel(MUA,Deriv,DetJ,conn,hv,uv,vv,Cv,mv,qv,mukv,V0v,Bv,Sv,rhov,kHe,rhow,g,R) %#ok<INUSL> (Deriv, DetJ)

%% Basal melt due to frictional heating and its derivatives at all integration points, compiled with MATLAB Coder (7 Dec 2026)
%
% Entry point for code generation (BuildUaCompiled.m, variants "FrictionalMelt" and "FrictionalMelt_n3i6"), called from
% BasalFrictionalMeltIntPoints.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true (not with melange). For each element and integration
% point the same as BasalFrictionalMeltIntPoint.m: the basal drag and its derivatives (BasalDrag.m), a_w and its derivatives with respect to
% u, v and h (BasalFrictionalMeltRate.m), with respect to C (BasalDragdC.m; NaN for the Coulomb law, which does not depend on C), and with
% respect to H=S-B at fixed h (-(rhow/rho) d aw/d h for H>0, else 0).
%
% Inputs as dFuvdCKernel.m: nodal vectors (qv, mukv, V0v zeros if not used by the sliding law), kHe (Nele x nip or scalar,
% IntegrationPointkH.m), rhow, g, R (MakeKernelParamsFlex.m).
%
% Output: Xout, 6*nip x Nele, element-major: Xout(:,e)=[aw ; dawdu ; dawdv ; dawdh ; dawdC ; dawdH], each 1 x nip.
%
% Interpreted, this function is slow.
%%

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;
CV=R ;
N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
ScalarkH=size(kHe,1)==1 ;
nkH=size(kHe,2) ;
NeedC=CV.SlidingLawCode~=3 ;   % the Coulomb law does not depend on C
c=CV.BasalFrictionalMelt.Fraction*CV.BasalFrictionalMelt.StressToPa/CV.BasalFrictionalMelt.LatentHeat ;

Xout=coder.nullcopy(zeros(6*nip,Nele)) ;

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; un=uv(idx).' ; vn=vv(idx).' ; Cn=Cv(idx).' ; mn=mv(idx).' ; qn=qv(idx).' ; mukn=mukv(idx).' ; V0n=V0v(idx).' ;
    Bn=Bv(idx).' ; Sn=Sv(idx).' ; rhon=rhov(idx).' ;
    X=zeros(nip,6) ;
    for Iint=1:nip
        fun=N(:,Iint) ;
        hint=hn*fun ; uint=un*fun ; vint=vn*fun ;
        [Cint,dCeffdC]=SmoothFloor(Cn*fun,CV.Cmin,CV.CminWidth) ;
        mint=mn*fun ; qint=qn*fun ; mukint=mukn*fun ; V0int=V0n*fun ;
        Hint=Sn*fun-Bn*fun ; rhoint=rhon*fun ;
        hfint=rhow*Hint/rhoint ;
        if ScalarkH
            kh=kHe(1,min(Iint,nkH)) ;
        else
            kh=kHe(e,min(Iint,nkH)) ;
        end
        Heint=HeavisideApprox(kh,hint-hfint,CV.Hh0) ;
        deltaint=DiracDelta(kh,hint-hfint,CV.Hh0) ;
        [taux,tauy,dtauxdu,dtauxdv,dtauydu,dtauydv,dtauxdh,dtauydh]=BasalDrag(CV,2,Heint,deltaint,hint,Hint,rhoint,rhow,g,uint,vint,Cint,mint,qint,mukint,V0int,0,0,0,0,0,0,0,0) ;
        [aw,dawdu,dawdv,dawdh]=BasalFrictionalMeltRate(CV,taux(1),tauy(1),dtauxdu(1),dtauxdv(1),dtauydu(1),dtauydv(1),dtauxdh(1),dtauydh(1),uint,vint,rhoint) ;
        dawdC=NaN ;
        if NeedC
            dtaudC=BasalDragdC(CV,Heint,hint,Hint,rhoint,rhow,g,uint,vint,Cint,mint,qint,mukint,V0int) ;
            dawdC=c*dtaudC(1)*dCeffdC(1)*(uint*uint+vint*vint)/rhoint ;
        end
        dawdH=0 ;
        if Hint>eps
            dawdH=-(rhow/rhoint)*dawdh ;
        end
        X(Iint,:)=[aw dawdu dawdv dawdh dawdC dawdH] ;
    end
    Xout(:,e)=X(:) ;
end

end
