function K=AssembleNodalBlock(MUA,X,Order)

%% Assembles an Nnodes x Nnodes sparse matrix from element contributions X(e,a,b), using the precomputed nodal assembly pattern
%
%   K=AssembleNodalBlock(MUA,X,Order)
%
% (5 Dec 2026) X is Nele x nod x nod. With Order="RowCol", X(e,a,b) is the contribution of element e to row connectivity(e,a) and
% column connectivity(e,b), ie the same as
%
%   K=sparse(I,J,V,Nnodes,Nnodes)   with I=connectivity(e,a), J=connectivity(e,b), V=X(e,a,b) for all e, a, b.
%
% With Order="ColRow", X(e,b,a) is that contribution (the storage order of the assembly patterns, see AssemblyPatternCache.m).
%
% The nodal pattern (the .Nodal field of MUA.uvAssemblyPattern, MUA.hAssemblyPattern or MUA.uvhAssemblyPattern) gives, for each
% contribution, its position among the sorted, unique nonzeros, so that the matrix is obtained with one accumarray and a sparse
% call on already sorted, unique indices, instead of sparse() sorting and summing nod^2*Nele triplets at every call. If no matching
% pattern is available, sparse() is used as before. The result is the same, up to the order in which duplicates are summed.
%
% Used in the assembly of the blocks of the Hessian of the inverse problem (Fpp, FAuv, FCuv, dFuvdA, dFuvdC, ...).
%
% See also: AssembleUVBlocks.m, AssemblyPatternCache.m
%%

Nele=MUA.Nele ;
nod=MUA.nod ;
Nnodes=MUA.Nnodes ;

if Order=="RowCol"
    X=permute(X,[1 3 2]) ;   % now X(e,b,a): column node b, row node a
end

P=NodalPattern(MUA) ;
if ~isempty(P)
    K=sparse(P.i1,P.j1,accumarray(P.map,X(:),[P.nk 1]),Nnodes,Nnodes) ;
else
    conn=MUA.connectivity ;
    I=reshape(repmat(reshape(conn,Nele,1,nod),1,nod,1),[],1) ;   % row: conn(e,a), broadcast over b
    J=reshape(repmat(reshape(conn,Nele,nod,1),1,1,nod),[],1) ;   % column: conn(e,b), broadcast over a
    K=sparse(I,J,X(:),Nnodes,Nnodes) ;
end

end

function P=NodalPattern(MUA)
% the nodal pattern of MUA, if one exists for this mesh
P=[] ;
for f=["uvAssemblyPattern","hAssemblyPattern","uvhAssemblyPattern"]
    if isfield(MUA,f) && ~isempty(MUA.(f)) && isfield(MUA.(f),"Nodal")
        N=MUA.(f).Nodal ;
        if N.Nele==MUA.Nele && N.nod==MUA.nod && N.Nnodes==MUA.Nnodes
            P=N ;
            return
        end
    end
end
end
