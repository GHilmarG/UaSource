function MUA=ReduceMUA(MUA,Fields)

%% Sets the large fields of MUA that can be recalculated to empty, eg before MUA is saved in results files
%
%   MUA=ReduceMUA(MUA)
%   MUA=ReduceMUA(MUA,Fields)
%
% (4 Dec 2026) Most of the memory used by MUA is in the assembly patterns and the mass and stiffness matrices, which are only needed
% while solving, not when plotting results. For a mesh of 83,632 nodes and 166,223 elements (5 km PIG-TWG mesh), MUA takes 242 MB, of
% which 202 MB are the three assembly patterns and 30 MB the matrices M, Dxx and Dyy. After ReduceMUA it takes about 9 MB.
%
% By default the following fields are set to empty (if they exist):
%
%   uvAssemblyPattern, uvhAssemblyPattern, hAssemblyPattern   (assembly patterns, see AssemblyPatternCache.m)
%   M, dM, MC, Mp                                             (mass matrix, its decomposition and its Cholesky factor)
%   Dxx, Dyy                                                  (stiffness matrices)
%   Deriv, DetJ                                               (mesh derivatives)
%   workers, workersKey                                       (worker data for spmd assembly; a Composite cannot be saved anyway)
%
% All other fields are kept, in particular coordinates, connectivity, Boundary and MeshKey (so that UpdateMUA.m recognises the mesh
% as unchanged and only recalculates what is missing), and the small fields xEle, yEle, EleAreas and the quadrature information.
%
% The fields set to empty are recalculated, as required by the CtrlVar settings, with
%
%   MUA=UpdateMUA(CtrlVar,MUA)
%
% If only the mass matrix is needed (eg for CalcIceShelfMeltRates.m), set CtrlVar.MUA.AssemblyPattern.uv, .uvh and .h to false
% ahead of the call to UpdateMUA.m, so that the assembly patterns, which can take a while to calculate for large meshes, are not
% recalculated.
%
% Fields: (optional) string array of the fields to set to empty, instead of the default list above.
%
% Example: in DefineOutputs.m, ahead of saving the results
%
%   MUAfull=MUA ;
%   MUA=ReduceMUA(MUA) ;
%   save(FileName,"CtrlVar","UserVar","MUA","F","BCs","l")
%   MUA=MUAfull ;
%
% See also: UpdateMUA.m, CreateMUA.m, AssemblyPatternCache.m
%%

arguments
    MUA struct
    Fields string = ["uvAssemblyPattern","uvhAssemblyPattern","hAssemblyPattern","M","dM","MC","Mp","Dxx","Dyy","Deriv","DetJ","workers","workersKey"]
end

for f=Fields
    if isfield(MUA,f)
        MUA.(f)=[] ;
    end
end

end
