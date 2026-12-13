function MUA=CreateMUA(CtrlVar,connectivity,coordinates,RefineMesh)

% MUA=CreateMUA(CtrlVar,connectivity,coordinates,CalcMUA_Derivatives,FindMUA_Boundary)
%
% Creates the Ua mesh structure containing all information about the FE mesh
% such as coordinates, connectivity, boundary nodes, etc. Also (optionally)
% calculates element derivatives used in the matrix assembly.
%
% Example: MUA=CreateMUA(CtrlVar,connectivity,coordinates);
%
%

narginchk(3,4)

if nargin<4
    RefineMesh=[];
end

% eliminate coordinates that are not part of mesh, and update connectivity accordingly
[K,~,J]=unique(connectivity(:));
connectivity=reshape(J,size(connectivity));
coordinates=coordinates(K,:);

%% This is done in genmesh
%if CtrlVar.sweep
%    [coordinates,connectivity] = ElementSweep(coordinates,connectivity,CtrlVar.SweepAngle);
%    [coordinates,connectivity] = NodalSweep(coordinates,connectivity,CtrlVar.SweepAngle);
%end

% First check if element type on input is as requested by user, and if not change
[MUA.coordinates,MUA.connectivity]=ChangeElementType(coordinates,connectivity,CtrlVar.TriNodes);
MUA.Nnodes=size(MUA.coordinates,1);
MUA.Nele=size(MUA.connectivity,1);
MUA.nod=size(MUA.connectivity,2);

if CtrlVar.QuadRules2021
    % This uses the new quad rules implemented in 2021
    % The old ones are there for comparison and compatibility
    Degree=QuadratureRuleDegree(CtrlVar);
    MUA.QuadratureRuleDegree=Degree;
    Q=quadtriangle(Degree,'Type','nonproduct','Points','inside','Domain',[0 0 ; 1 0 ; 0 1]) ;
    MUA.nip=size(Q.Points,1);
    MUA.niph=size(Q.Points,1);
    CtrlVar.nip=MUA.nip;
    CtrlVar.niph=MUA.niph;
    MUA.points=Q.Points;
    MUA.weights=Q.Weights;
else
    CtrlVar=NrOfIntegrationPoints(CtrlVar);
    MUA.QuadratureRuleDegree=nan;
    MUA.nip=CtrlVar.nip ;
    MUA.niph=CtrlVar.niph;
    ndim=2;
    [MUA.points,MUA.weights]=sample('triangle',MUA.nip,ndim);
end


[MUA.connectivity]=TestAndCorrectForInsideOutElements(CtrlVar,MUA.coordinates,MUA.connectivity);

if CtrlVar.CalcMUA_Derivatives
    [MUA.Deriv,MUA.DetJ]=CalcMuaMeshDerivatives(CtrlVar,MUA);
else
    MUA.Deriv=[];
    MUA.DetJ=[];
end


% (30 Nov 2026) If CtrlVar.MUA.AssemblyPattern.Defer is true, the assembly patterns are not built here but left empty. This is used by
% AdaptMesh2025.m during the adapt-mesh iterations, where most meshes are only intermediate. The patterns are then built by UpdateMUA.m
% (when called with Defer false) for the meshes that are used in a solve.
MUA.uvAssemblyPattern=[];
MUA.uvhAssemblyPattern=[];
MUA.hAssemblyPattern=[];

DeferPatterns=isfield(CtrlVar.MUA.AssemblyPattern,"Defer") && CtrlVar.MUA.AssemblyPattern.Defer ;

if ~DeferPatterns && (CtrlVar.MUA.AssemblyPattern.uv || CtrlVar.MUA.AssemblyPattern.uvh || (isfield(CtrlVar.MUA.AssemblyPattern,"h") && CtrlVar.MUA.AssemblyPattern.h))
    [MUA.uvAssemblyPattern,MUA.uvhAssemblyPattern,MUA.hAssemblyPattern]=AssemblyPatternCache(CtrlVar,MUA);   % (31 Oct 2026) and the h pattern
end



if CtrlVar.FindMUA_Boundary
    [MUA.Boundary,MUA.TR]=FindBoundary(MUA.connectivity,MUA.coordinates);
else
    MUA.Boundary=[];
    MUA.TR=[];
end

  if ~isfield(CtrlVar.MUA,"CholeskyMassMatrix") 
      CtrlVar.MUA.CholeskyMassMatrix=false;
  end

if CtrlVar.MUA.MassMatrix || CtrlVar.MUA.DecomposeMassMatrix ||  CtrlVar.MUA.CholeskyMassMatrix
    
    MUA.M=MassMatrix2D1dof(MUA);

    if CtrlVar.MUA.DecomposeMassMatrix
        MUA.dM=decomposition(MUA.M,'chol','upper') ;
    end

 
else

    MUA.M=[] ; MUA.dM=[] ;

end



if CtrlVar.MUA.StiffnessMatrix
    [MUA.Dxx,MUA.Dyy]=StiffnessMatrix2D1dof(MUA);
end

% if CtrlVar.Inverse.AdjointGradientPreMultiplier=="M"
%    MUA.L=chol(MUA.M,'upper');
% end

[MUA.xEle,MUA.yEle]=ElementCoordinates(MUA.connectivity,MUA.coordinates);

if ~isempty(RefineMesh)
    MUA.RefineMesh=RefineMesh;
end

MUA.EleAreas=TriAreaFE(MUA.coordinates,MUA.connectivity); % areas for each element
MUA.Area=sum(MUA.EleAreas);                               % total FE mesh area


MUA.workers=[];

if CtrlVar.Parallel.uvAssembly.spmd.isOn || CtrlVar.Parallel.uvhAssembly.spmd.isOn

    MUA.workers=BuildMuaWorkers(CtrlVar,MUA,MUA.workers) ;

end

% (17 Oct 2026) key of the mesh (see MeshKey.m), used by UpdateMUA.m to detect changes of the mesh
MUA.MeshKey=MeshKey(MUA);

% (26 Oct 2026) the key of the worker data, if built (see MuaWorkersKey.m and UpdateMUA.m)
if isempty(MUA.workers)
    MUA.workersKey=[];
else
    MUA.workersKey=MuaWorkersKey(MUA.MeshKey,MUA,numel(MUA.workers));
end



end