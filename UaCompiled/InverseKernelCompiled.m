function [ok,X]=InverseKernelCompiled(Name,CtrlVar,MUA,Args)

%% Element matrices of a block of the Hessian of the inverse problem, from a compiled kernel
%
%   [ok,X]=InverseKernelCompiled(Name,CtrlVar,MUA,Args)
%
% (5 Dec 2026) Name is the name of the vectorised function (eg "dFuvdA"); the compiled kernel is <Name>Kernel.m, built with
% BuildUaCompiled.m (MEX files <Name>Kernel_mex and <Name>Kernel_n3i6_mex). Args are the inputs of the kernel after the connectivity and
% before the run-time parameters R (see the kernel); nodal vectors are converted to double columns here.
%
% ok=false if CtrlVar.InverseMatrixAssembly.CompiledKernel is not true, or the compiled kernel can not be used (CompiledAssemblyCheck.m:
% MEX file missing or outdated, element type or options not supported; the reason is printed once per session), or the MEX file failed
% (the compiled kernel of this function is then switched off for the rest of the session). The caller then uses the vectorised code.
%
% X is a cell array of the element-matrix blocks returned by the kernel, each Nele x nod x nod, in the storage order of the vectorised
% code (see the kernel), to be assembled as there (AssembleNodalBlock.m, AssembleUVBlocks.m).
%
% See also: CompiledAssemblyCheck.m, BuildUaCompiled.m, README.md in this folder
%%

ok=false ;
X={} ;

if ~(isfield(CtrlVar,"InverseMatrixAssembly") && isfield(CtrlVar.InverseMatrixAssembly,"CompiledKernel") && CtrlVar.InverseMatrixAssembly.CompiledKernel)
    return
end

[Use,RK,Kernel]=CompiledAssemblyCheck(CtrlVar,MUA,Name) ;
if ~Use
    return
end

Deriv=MUA.Deriv ;
DetJ=MUA.DetJ ;
if isempty(Deriv) || isempty(DetJ)
    [Deriv,DetJ]=CalcMuaMeshDerivatives(CtrlVar,MUA) ;
end
MUAk=struct("Nele",MUA.Nele,"nod",MUA.nod,"nip",MUA.nip,"points",MUA.points,"weights",MUA.weights(:).') ;
for k=1:numel(Args)
    if isnumeric(Args{k}) && numel(Args{k})==MUA.Nnodes
        Args{k}=reshape(double(Args{k}),[],1) ;
    else
        Args{k}=double(Args{k}) ;
    end
end

try
    Xmat=feval(Kernel,MUAk,Deriv,DetJ,MUA.connectivity,Args{:},RK) ;
catch ME
    CompiledAssemblyCheck(CtrlVar,MUA,Name,ME) ;   % reports the failure, and switches this compiled kernel off for the session
    return
end

nod=MUA.nod ;
nb=size(Xmat,1)/nod^2 ;
Y=reshape(Xmat,nod,nod,nb,MUA.Nele) ;
X=cell(1,nb) ;
for b=1:nb
    X{b}=permute(Y(:,:,b,:),[4 1 2 3]) ;   % Nele x nod x nod
end
ok=true ;

end
