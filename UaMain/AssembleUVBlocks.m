function K=AssembleUVBlocks(MUA,Xuu,Xvv,Xuv,Xvu,Symmetrise)

%% Assembles a 2*Nnodes x 2*Nnodes sparse matrix [Kuu Kuv ; Kvu Kvv] from element contributions, using the uv assembly pattern
%
%   K=AssembleUVBlocks(MUA,Xuu,Xvv,Xuv,Xvu,Symmetrise)
%
% (5 Dec 2026) Each of Xuu, Xvv, Xuv and Xvu is Nele x nod x nod, in the storage order of the assembly patterns: Xuu(e,b,a) is the
% contribution of element e to row connectivity(e,a) and column connectivity(e,b) of the uu block, and similarly for the other
% blocks (row in the first field, column in the second, eg Xuv: row u, column v). This is the order used in Fqq.m and Jqq.m. With
% Symmetrise=true the result is (K+K')/2, folded into the value array (MUA.uvAssemblyPattern.perm).
%
% The uv pattern (MUA.uvAssemblyPattern, blocks in the order uu, vv, uv, vu) gives, for each contribution, its position among the
% sorted, unique nonzeros (see AssemblyPatternCache.m), so that the matrix is obtained with one accumarray and a sparse call on
% sorted, unique indices, instead of sparse() sorting and summing 4*nod^2*Nele triplets at every call. If no matching pattern is
% available, sparse() is used as before. The result is the same, up to the order in which duplicates are summed.
%
% See also: AssembleNodalBlock.m, AssemblyPatternCache.m
%%

if nargin<6
    Symmetrise=false ;
end

Nele=MUA.Nele ;
nod=MUA.nod ;
Nnodes=MUA.Nnodes ;

P=[] ;
if isfield(MUA,"uvAssemblyPattern") && ~isempty(MUA.uvAssemblyPattern)
    P=MUA.uvAssemblyPattern ;
    if P.Nele~=Nele || P.nod~=nod || P.Nnodes~=Nnodes || ~isequal(P.blocks,[1 1 ; 2 2 ; 1 2 ; 2 1])
        P=[] ;
    end
end

if ~isempty(P)
    vs=accumarray(P.map,[Xuu(:) ; Xvv(:) ; Xuv(:) ; Xvu(:)],[P.nk 1]) ;
    if Symmetrise
        vs=0.5*(vs+vs(P.perm)) ;
    end
    K=sparse(P.i0,P.j0,vs,P.neq,P.neq) ;
else
    conn=MUA.connectivity ;
    I=reshape(repmat(reshape(conn,Nele,1,nod),1,nod,1),[],1) ;   % row node, storage order (e,b,a)
    J=reshape(repmat(reshape(conn,Nele,nod,1),1,1,nod),[],1) ;   % column node
    K=sparse([I ; I+Nnodes ; I ; I+Nnodes],[J ; J+Nnodes ; J+Nnodes ; J],[Xuu(:) ; Xvv(:) ; Xuv(:) ; Xvu(:)],2*Nnodes,2*Nnodes) ;
    if Symmetrise
        K=(K+K')/2 ;
    end
end

end
