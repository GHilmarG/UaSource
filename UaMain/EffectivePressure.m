function [N,dNdh]=EffectivePressure(CtrlVar,peffModel,s,b,S,B,h,rho,rhow,g)

narginchk(10,10)

switch   peffModel

    case "N0"

        % (7 Dec 2026) smooth form, as in SlidingLawBeta.m (EffectivePressureN0): N = rho g S_k(h-hf) + Nzero, with
        % S_k(x) = max(x,0) + log(1+exp(-2k|x|))/(2k), k=1/CtrlVar.GroundingLineTransition.lmin, dN/dh = rho g (1/2+tanh(k (h-hf))/2)
        H=S-B ;
        hf=rhow.*H./rho;
        hf(hf<eps)=0;  % positive floation thickness
        Dh=h-hf;
        k=1/CtrlVar.GroundingLineTransition.lmin ;
        N=rho.*g.*(max(Dh,0)+log1p(exp(-2*k*abs(Dh)))/(2*k))+CtrlVar.Nzero ;
        dNdh=rho.*g.*(0.5+0.5*tanh(k*Dh)) ;

    case "N1"

       d=S-b;
       d(d<eps)=0 ; 

       N=g*(rho.*h-rhow.*d) ; 

       dNdh=g*rho ; 

    otherwise


        error(" peffModel?")

end





end
