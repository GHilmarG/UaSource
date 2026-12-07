function AW=BasalFrictionalMeltIntPoints(CtrlVar,MUA,F)

%% Basal melt rate due to frictional heating, and its derivatives, at all integration points (cached)
%
%   AW=BasalFrictionalMeltIntPoints(CtrlVar,MUA,F)
%
% (7 Dec 2026) Returns a structure with the Nele x nip arrays aw, dawdu, dawdv, dawdh, dawdC and dawdH (see BasalFrictionalMeltIntPoint.m
% for their definitions; dawdC is NaN for sliding laws that do not depend on C, eg Coulomb). The result is cached for the last state: in
% the inverse problem the same quantities are needed in several places for the same F (dhdtExplicit.m, EvaluateJhdotAndDerivatives.m,
% Jqq.m, JhdotC.m, JhdotBq.m, JhdotBB.m), and calculating them once instead of in each place was the main saving (5 km PIG-TWG mesh:
% about 0.56 s per evaluation). The cache is used only if all inputs are identical (isequal of stored copies of the fields and of the
% relevant CtrlVar fields).
%
% See also: BasalFrictionalMeltIntPoint.m
%%

persistent Cache

Key.nodes=MUA.Nnodes ;
Key.conn=MUA.connectivity ;
Key.points=MUA.points ;
Fields=["h","ub","vb","rho","S","B","C","m","q","muk","V0","lGL","uo","vo","Co","mo","ua","va","Ca","ma"] ;
for k=1:numel(Fields)
    if isprop(F,Fields(k)) || isfield(F,Fields(k))
        Key.(Fields(k))=F.(Fields(k)) ;
    end
end
Key.rhow=F.rhow ;
Key.g=F.g ;
Key.SlidingLaw=CtrlVar.SlidingLaw ;
Key.BasalFrictionalMelt=CtrlVar.BasalFrictionalMelt ;
Key.GroundingLineTransition=CtrlVar.GroundingLineTransition ;
Key.Scalars=[CtrlVar.Hh0 CtrlVar.Cmin CtrlVar.CminWidth CtrlVar.Czero CtrlVar.SpeedZero CtrlVar.Nzero double(CtrlVar.IncludeMelangeModelPhysics)] ;

if ~isempty(Cache) && isequal(Cache.Key,Key)
    AW=Cache.AW ;
    return
end

kHe=IntegrationPointkH(CtrlVar,MUA,F) ;
Z=zeros(MUA.Nele,MUA.nip) ;
AW.aw=Z ; AW.dawdu=Z ; AW.dawdv=Z ; AW.dawdh=Z ; AW.dawdC=Z ; AW.dawdH=Z ;
for Iint=1:MUA.nip
    fun=shape_fun(Iint,2,MUA.nod,MUA.points) ;
    try
        [aw,dawdu,dawdv,dawdh,dawdC,dawdH]=BasalFrictionalMeltIntPoint(CtrlVar,MUA,F,fun,kHe(:,min(Iint,end))) ;
    catch ME
        if ME.identifier~="SlidingLawBeta:CoulombC"
            rethrow(ME)
        end
        [aw,dawdu,dawdv,dawdh]=BasalFrictionalMeltIntPoint(CtrlVar,MUA,F,fun,kHe(:,min(Iint,end))) ;   % no C dependence (Coulomb)
        dawdC=NaN(MUA.Nele,1) ;
        dawdH=-(F.rhow./(reshape(F.rho(MUA.connectivity,1),MUA.Nele,MUA.nod)*fun)).*dawdh.*((reshape(F.S(MUA.connectivity,1)-F.B(MUA.connectivity,1),MUA.Nele,MUA.nod)*fun)>eps) ;
    end
    AW.aw(:,Iint)=aw ;
    AW.dawdu(:,Iint)=dawdu ;
    AW.dawdv(:,Iint)=dawdv ;
    AW.dawdh(:,Iint)=dawdh ;
    AW.dawdC(:,Iint)=dawdC ;
    AW.dawdH(:,Iint)=dawdH ;
end

Cache.Key=Key ;
Cache.AW=AW ;

end
