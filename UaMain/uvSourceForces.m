function b=uvSourceForces(MUA,F)

%% External forces from the optional source term of the momentum equations, F.uvSource
%
%   b=uvSourceForces(MUA,F)
%
% F.uvSource holds nodal values [fx fy] (MUA.Nnodes x 2) of a force per unit area (units of stress, kPa), added to the right-hand
% side of the momentum equations. With the source interpolated with the shape functions, its contribution to the external forces is
%
%   b_i = integral phi_i sum_j phi_j f_j dA = (M f)_i ,
%
% with M the mass matrix (MUA.M, or calculated here if not stored). b=[M*fx ; M*fy] (2 Nnodes x 1) is added to the external forces
% Fext, and subtracted from the residual R=Tint-Fext, of the uv system in uvMatrixAssembly.m and of the uv rows of the uvh system in
% uvhAssembly.m. As the source does not depend on the velocities or the thickness, the Jacobians are unchanged. Being added in these
% two functions, it applies to all assembly paths: vectorised, compiled kernel and spmd.
%
% Returns [] if F has no source (F.uvSource empty, the default), so that nothing changes then.
%
% Intended for manufactured-solution tests (UaTestSuite), where the source makes a chosen velocity field an exact solution.
%
% (11 Dec 2026) First version.
%
%%

b=[] ;

if isempty(F)
    return
end

if isobject(F)
    HasSource=isprop(F,"uvSource") && ~isempty(F.uvSource) ;
else
    HasSource=isfield(F,"uvSource") && ~isempty(F.uvSource) ;
end

if ~HasSource
    return
end

f=F.uvSource ;

if ~isequal(size(f),[MUA.Nnodes 2])
    error("uvSourceForces:WrongSize","F.uvSource must be MUA.Nnodes x 2 (nodal values [fx fy]), but is %s.",mat2str(size(f)))
end

if isfield(MUA,"M") && ~isempty(MUA.M)
    M=MUA.M ;
else
    M=MassMatrix2D1dof(MUA) ;
end

b=[M*f(:,1) ; M*f(:,2)] ;

end
