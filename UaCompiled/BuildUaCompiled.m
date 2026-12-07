function BuildUaCompiled(Variants)

%% Builds the MEX files of the compiled uv and uvh assembly (requires MATLAB Coder and a C compiler, preferably with OpenMP)
%
%   BuildUaCompiled                    % builds all MEX files
%   BuildUaCompiled(["Full_n3i6","Sparse"])   % builds only the listed ones
%
% Variants:
%
%   Full, Ronly            : kernel, residual and Jacobian / residual only, any element type with nod<=10 and nip<=37 (bounded sizes)
%   Full_n3i6, Ronly_n3i6  : the same for linear elements with 6 integration points only (fixed sizes, faster)
%   uvFull, uvRonly, uvFull_n3i6, uvRonly_n3i6 : the same for the uv kernel (uvElementKernel.m, 30 Oct 2026)
%   hFull, hRonly, hFull_n3i6, hRonly_n3i6     : the same for the h kernel (hElementKernel.m, 31 Oct 2026)
%   Jqq, dFuvdA, dFuvdC, Fqq, FAA, FCC, FAuv, FCuv (and each with _n3i6): the kernels of the blocks of the Hessian of the inverse problem
%                            (<Name>Kernel.m, 5 Dec 2026), used through InverseKernelCompiled.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true
%   Sparse                 : SparseFromCSC, creates the sparse matrix directly from its CSC arrays (hand-written C, built with mex)
%
% The MEX files are written to this folder, the intermediate files of the code generation to tempdir. The MATLAB release and
% checksums of the source files of each MEX file are recorded in UaCompiledBuildInfo_<mexext>.mat (see UaCompiledBuildInfo.m).
%
% A MEX file that has been called in the current MATLAB session cannot be replaced (the OpenMP threads keep it loaded),
% so build in a fresh session, for example:
%
%   matlab -batch "addpath(genpath('<UaSource>')); BuildUaCompiled"
%
% See README.md in this folder.
%
%%

if nargin<1 || isempty(Variants)
    InverseVariants=reshape([["Jqq","dFuvdA","dFuvdC","Fqq","FAA","FCC","FAuv","FCuv","FrictionalMelt","JhdotC"] ; ["Jqq","dFuvdA","dFuvdC","Fqq","FAA","FCC","FAuv","FCuv","FrictionalMelt","JhdotC"]+"_n3i6"],1,[]) ;   % (5 Dec 2026) inverse kernels
    Variants=["Full","Ronly","Full_n3i6","Ronly_n3i6","uvFull","uvRonly","uvFull_n3i6","uvRonly_n3i6","hFull","hRonly","hFull_n3i6","hRonly_n3i6","Sparse",InverseVariants];
end
Variants=string(Variants);

Folder=fileparts(mfilename('fullpath'));

cfg=coder.config('mex');
cfg.EnableOpenMP=true;
cfg.IntegrityChecks=false;
cfg.ResponsivenessChecks=false;

% Type of the run-time parameter structure (the field set and types are fixed, see MakeKernelParamsFlex.m)
R=MakeKernelParamsFlex(Ua2D_DefaultParameters());
RT=coder.typeof(R);
RT.Fields.SlidingLaw=coder.typeof('a',[1 Inf]);
RT.Fields.ThicknessPenaltyMassBalanceFeedbackFunction=coder.typeof('a',[1 Inf]);
RT.Fields.uvh.Fields.SUPG.Fields.tau=coder.typeof('a',[1 Inf]);

% Mesh structure (without Deriv and DetJ, which are passed as separate arrays), nodal vectors, index arrays
MUAt=coder.typeof(struct('Nele',0,'nod',0,'nip',0,'points',zeros(6,2),'weights',zeros(1,6),'EleAreas',zeros(2,1)));
MUAt.Fields.EleAreas=coder.typeof(0,[Inf 1],[1 0]);
MUAuvt=coder.typeof(struct('Nele',0,'nod',0,'nip',0,'points',zeros(6,2),'weights',zeros(1,6)));   % uv kernel: without EleAreas
V=coder.typeof(0,[Inf 1],[1 0]);   % nodal vectors, Nnodes x 1 (q, muk, V0 and the melange fields may be 0 x 1)
U=coder.typeof(uint32(0),[Inf 1],[1 0]);   % invPtr, invIdx, perm (see CompiledAssemblyPattern.m)

Built=strings(0);   % the MEX files built, for the build information (UaCompiledBuildInfo.m)

for v=Variants

    switch v

        case "Sparse"

            fprintf('BuildUaCompiled: SparseFromCSC.c -> SparseFromCSC\n');
            cc=mex.getCompilerConfigurations('C','Selected');
            if isempty(cc) ; error('BuildUaCompiled:NoCompiler','No C compiler selected for mex (see mex -setup C).') ; end
            if contains(cc.ShortName,["mingw","gcc"],'IgnoreCase',true)
                Flags={'CFLAGS=$CFLAGS -fopenmp -O2','LDFLAGS=$LDFLAGS -fopenmp'};
            elseif contains(cc.ShortName,"MSVC",'IgnoreCase',true)
                Flags={'COMPFLAGS=$COMPFLAGS /openmp'};
            else
                Flags={};   % without OpenMP: the arrays are then copied serially
                fprintf('BuildUaCompiled: compiler %s, SparseFromCSC built without OpenMP\n',cc.ShortName);
            end
            mex('-R2018a','-silent',Flags{:},'-outdir',Folder,fullfile(Folder,'SparseFromCSC.c'));
            Built(end+1)="SparseFromCSC"; %#ok<AGROW>

        otherwise   % kernel variants

            if endsWith(v,"_n3i6")
                nod=3; nip=6; vs=[0 0];      % fixed sizes
            else
                nod=10; nip=37; vs=[1 1];    % upper bounds
            end
            if startsWith(v,"uv") ; M=MUAuvt ; else ; M=MUAt ; end
            M.Fields.points=coder.typeof(0,[nip 2],[vs(2) 0]);
            M.Fields.weights=coder.typeof(0,[1 nip],[0 vs(2)]);
            Deriv=coder.typeof(0,[Inf 2 nod nip],[1 0 vs(1) vs(2)]);
            DetJ=coder.typeof(0,[Inf nip],[1 vs(2)]);
            Conn=coder.typeof(0,[Inf nod],[1 vs(1)]);
            % MUA, Deriv, DetJ, connectivity, b h u v AGlen n C m (8), q muk V0 (3), h0 u0 v0 as0 ab0 as1 ab1 dadh B S rho (11), LSFMask hBCsMask (2),
            % melange (8), R, rhow g ca sa dt, IntOut, invPtr, invIdx
            InvBase=extractBefore(v+"_","_") ;
            if any(InvBase==["Jqq","dFuvdA","dFuvdC","Fqq","FAA","FCC","FAuv","FCuv","FrictionalMelt","JhdotC"])   % (5 Dec 2026) inverse kernels
                args=[{MUAuvt,Deriv,DetJ,Conn}, InverseKernelArgs(InvBase,V,RT)] ;
                args{1}.Fields.points=coder.typeof(0,[nip 2],[vs(2) 0]) ;
                args{1}.Fields.weights=coder.typeof(0,[1 nip],[0 vs(2)]) ;
                Kernel=InvBase+"Kernel" ; Base="" ; if endsWith(v,"_n3i6") ; Base="_n3i6" ; end
                Entry=Kernel ; OutName=Kernel+Base+"_mex" ;
            elseif startsWith(v,"h")    % h kernel (hElementKernel.m, 31 Oct 2026): 12 nodal fields, R, rPtr, rIdx, invPtr, invIdx
                args=[{M,Deriv,DetJ,Conn}, repmat({V},1,12), repmat({coder.typeof(0,[Inf 37],[1 1])},1,3), {RT,U,U,U,U}];   % (7 Dec 2026) + aw0i, aw1i, daw1dhi (Nele x nip, or empty)
                Kernel="hKernel"; Base=extractAfter(v,1);
            elseif startsWith(v,"uv")   % uv kernel (uvElementKernel.m): 14 nodal fields, 8 melange fields, R, rhow, g, ca, sa, rPtr, rIdx, invPtr, invIdx, perm
                args=[{M,Deriv,DetJ,Conn}, repmat({V},1,14), repmat({V},1,8), {RT,0,0,0,0,U,U,U,U,U,V}];   % rPtr, rIdx, invPtr, invIdx, perm, lGLv (nodal transition length of the grounding-line mask, Nnodes x 1 or empty, 2 Nov 2026)
                Kernel="uvKernel"; Base=extractAfter(v,2);
            else                    % uvh kernel (uvhElementKernel.m)
                args=[{M,Deriv,DetJ,Conn}, repmat({V},1,8), {V,V,V}, repmat({V},1,11), {V,V}, repmat({V},1,8), {RT,0,0,0,0,0,false,U,U,U,U,V}];   % rPtr, rIdx, invPtr, invIdx, lGLv (nodal transition length of the grounding-line mask, Nnodes x 1 or empty, 2 Nov 2026)
                Kernel="uvhKernel"; Base=v;
            end
            if ~any(InvBase==["Jqq","dFuvdA","dFuvdC","Fqq","FAA","FCC","FAuv","FCuv","FrictionalMelt","JhdotC"])
                Entry=Kernel+extractBefore(Base+"_","_"); OutName=Kernel+Base+"_mex";
            end
            fprintf('BuildUaCompiled: %s -> %s\n',Entry,OutName);
            codegen(char(Entry),'-config',cfg,'-args',args,'-o',char(fullfile(Folder,OutName)),'-d',char(fullfile(tempdir,'UaCompiledBuild',OutName)));
            Built(end+1)=OutName; %#ok<AGROW>

    end
end

% (26 Oct 2026) record the MATLAB release and the checksums of the source files of the MEX files just built, so that
% CompiledAssemblyCheck.m can detect outdated MEX files (see UaCompiledBuildInfo.m)
if ~isempty(Built)
    UaCompiledBuildInfo("record",Built);
    fprintf('BuildUaCompiled: build information recorded in UaCompiledBuildInfo_%s.mat\n',mexext);
end

end


function args=InverseKernelArgs(Name,V,RT)
% (5 Dec 2026) types of the inputs of the inverse kernels after MUA, Deriv, DetJ and the connectivity (see <Name>Kernel.m)
KH=coder.typeof(0,[Inf 37],[1 1]) ;   % kH at the integration points (Nele x nip), or a scalar
switch Name
    case "Jqq"
        args=[repmat({V},1,3), {0,KH,KH,RT}] ;            % h, rho, w ; Area ; dawdu, dawdv (Nele x nip, or empty; 7 Dec 2026)
    case "dFuvdA"
        args=[repmat({V},1,5), {RT}] ;                    % h, u, v, A, n
    case "dFuvdC"
        args=[repmat({V},1,11), {KH,0,0,RT}] ;            % h, u, v, C, m, q, muk, V0, B, S, rho ; kH, rhow, g
    case {"FAA","FAuv"}
        args=[repmat({V},1,7), {RT}] ;                    % FAA: h, A, n, u, v, Psi_x, Psi_y ; FAuv: h, u, v, A, n, Psi_x, Psi_y
    case {"FCC","FCuv"}
        args=[repmat({V},1,10), {KH,0,RT}] ;              % FCC: h, B, S, rho, C, m, u, v, Psi_x, Psi_y ; FCuv: h, B, S, rho, u, v, Psi_x, Psi_y, C, m ; kH, rhow
    case "FrictionalMelt"   % (7 Dec 2026)
        args=[repmat({V},1,11), {KH,0,0,RT}] ;            % h, u, v, C, m, q, muk, V0, B, S, rho ; kH, rhow, g
    case "JhdotC"   % (7 Dec 2026)
        args=[repmat({V},1,5), {0,KH,KH,KH,KH,KH,0,RT}] ; % h, rho, u, v, w ; Area ; dawdu, dawdv, dawdh, dawdC, dawdH (Nele x nip) ; NeedB
    case "Fqq"
        args=[repmat({V},1,12), {KH,0,RT}] ;              % h, S, B, u, v, Psi_x, Psi_y, A, n, C, m, rho ; kH, rhow
    otherwise
        error("BuildUaCompiled:InverseKernel","The inverse kernel %s is not yet available.",Name)
end
end
