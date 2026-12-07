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

% (7 Dec 2026) the last two states are kept (in the h solver of the -uv-h- time integration F1 and F0 alternate)
for kc=1:numel(Cache)
    if isequal(Cache(kc).Key,Key)
        AW=Cache(kc).AW ;
        return
    end
end

kHe=IntegrationPointkH(CtrlVar,MUA,F) ;

% (7 Dec 2026) compiled kernel (FrictionalMeltKernel.m), if CtrlVar.InverseMatrixAssembly.CompiledKernel=true and without melange
if isfield(CtrlVar,"InverseMatrixAssembly") && isfield(CtrlVar.InverseMatrixAssembly,"CompiledKernel") && CtrlVar.InverseMatrixAssembly.CompiledKernel ...
        && ~CtrlVar.IncludeMelangeModelPhysics && exist("CompiledAssemblyCheck","file")==2
    [Use,RK,Kernel]=CompiledAssemblyCheck(CtrlVar,MUA,"FrictionalMelt") ;
    if Use
        Deriv=MUA.Deriv ;
        DetJ=MUA.DetJ ;
        if isempty(Deriv) || isempty(DetJ)
            [Deriv,DetJ]=CalcMuaMeshDerivatives(CtrlVar,MUA) ;
        end
        MUAk=struct("Nele",MUA.Nele,"nod",MUA.nod,"nip",MUA.nip,"points",MUA.points,"weights",MUA.weights(:).') ;
        Z=zeros(MUA.Nnodes,1) ;
        q=Z ; muk=Z ; V0=Z ;
        if ~isempty(F.q) ; q=F.q(:) ; end
        if ~isempty(F.muk) ; muk=F.muk(:) ; end
        if ~isempty(F.V0) ; V0=F.V0(:) ; end
        try
            Xout=feval(Kernel,MUAk,Deriv,DetJ,MUA.connectivity,F.h(:),F.ub(:),F.vb(:),F.C(:),F.m(:),q,muk,V0,F.B(:),F.S(:),F.rho(:),double(kHe),F.rhow,F.g,RK) ;
            Y=reshape(Xout,MUA.nip,6,MUA.Nele) ;
            AW.aw=reshape(Y(:,1,:),MUA.nip,MUA.Nele).' ;
            AW.dawdu=reshape(Y(:,2,:),MUA.nip,MUA.Nele).' ;
            AW.dawdv=reshape(Y(:,3,:),MUA.nip,MUA.Nele).' ;
            AW.dawdh=reshape(Y(:,4,:),MUA.nip,MUA.Nele).' ;
            AW.dawdC=reshape(Y(:,5,:),MUA.nip,MUA.Nele).' ;
            AW.dawdH=reshape(Y(:,6,:),MUA.nip,MUA.Nele).' ;
            Cache=StoreInCache(Cache,Key,AW) ;
            return
        catch ME
            CompiledAssemblyCheck(CtrlVar,MUA,"FrictionalMelt",ME) ;   % reports the failure and switches this kernel off for the session
        end
    end
end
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

Cache=StoreInCache(Cache,Key,AW) ;

end


function Cache=StoreInCache(Cache,Key,AW)
% the newest state first, at most two
New.Key=Key ;
New.AW=AW ;
if isempty(Cache)
    Cache=New ;
else
    Cache=[New Cache(1)] ;
end
end
