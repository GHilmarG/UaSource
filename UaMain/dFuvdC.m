

function KdFuvdC=dFuvdC(CtrlVar,MUA,F)

kHe=IntegrationPointkH(CtrlVar,MUA,F) ;   % (2 Nov 2026) kH=1/l at the integration points (Nele x nip, or the scalar 1/lmin), consistent with the uv assembly

%%
%
%
%
% assembles the matrix K which is the FE form of
%
% $$d_{\mathbf{C}} \mathbf{F}_{\mathbf{v}}$$
%
% where
%
% $$\mathbf{F}_{\mathbf{v}}$$
%
% is the forward model.
%
%
%
% \p F/\p_C = [ \p F_1^x/\p C_1    \p F_1^x/\p C_2   ...  \p F_1^x/\p C_n ]
%              [ \p F_2^x/\p C_1    \p F_2^x/\p C_2   ...  \p F_1^x/\p C_n ]
%              [         .                 .                      .        ]
%              [ \p F_n^x/\p C_1    \p F_n^x/\p C_2   ...  \p F_n^x/\p C_n ]
%              [ \p F_1^y/\p C_1    \p F_1^y/\p C_2   ...  \p F_1^y/\p C_n ]
%              [ \p F_2^y/\p C_1    \p F_2^y/\p C_2   ...  \p F_2^y/\p C_n ]
%              [         .                 .                      .        ]
%              [ \p F_n^y/\p C_1    \p F_n^y/\p C_2   ...  \p F_n^y/\p C_n ]
%
%
% $$ F_x=\partial_x ( h \eta ( 4 \partial_x u + 2 \partial_y v)) + \partial_y ( h \eta (\partial_y u + \partial_x v) ) - t_x -   \frac{1}{2} g \partial_x (\rho h^2 -  \rho_o d^2)- g\,\mathcal{H}(h-h_f) (\rho h -\rho_o H^{+}) \partial_x B =0 $$
%
% $$ F_y = \partial_y ( h \eta ( 4 \partial_y v + 2 \partial_x u)) + \partial_x ( h \eta (\partial_x v + \partial_y y) ) - t_y -   \frac{1}{2} g \partial_y (\rho h^2 -  \rho_o d^2)- g\,\mathcal{H}(h-h_f) (\rho h -\rho_o H^{+}) \partial_y B =0 $$
%
% with
%
% $$ t_x = t_x(C,u,v) $$
%
% $$ t_y = t_y(C,u,v) $$
%
% and
%
% $$ \eta=\eta(A,u,v) $$
%
%
% $$ \partial F_x /\partial C = \partial t_x/\partial C $$
%
%
% The function BasalDrag.m can return a quantity dFuvdC from which we can calculate the partial derivatives as
%
% dF_x/dC = dFuvdC  u
% dF_y/dC = dFuvdC  v
%
% see also: duvdAFunc.m, duvdBFunc.m, duvdCFunc.m, dFuvdA.m, dFuvdB.m, dFuvdC.m, TestSensitivityMatrixCalculations.m
%
%%


% (5 Dec 2026) compiled kernel, if CtrlVar.InverseMatrixAssembly.CompiledKernel=true (see UaCompiled/InverseKernelCompiled.m); q, muk
% and V0 as below (zeros if not used)
if exist("InverseKernelCompiled","file")==2 && isfield(CtrlVar,"InverseMatrixAssembly") && isfield(CtrlVar.InverseMatrixAssembly,"CompiledKernel") && CtrlVar.InverseMatrixAssembly.CompiledKernel
    z=zeros(MUA.Nnodes,1) ;
    qk=z ; if SlidingLawCode(CtrlVar.SlidingLaw)==2 ; qk=F.q ; end
    mukk=z ; if ~isempty(F.muk) ; mukk=F.muk ; end
    V0k=z ; if ~isempty(F.V0) ; V0k=F.V0 ; end
    [ok,X]=InverseKernelCompiled("dFuvdC",CtrlVar,MUA,{F.h,F.ub,F.vb,F.C,F.m,qk,mukk,V0k,F.B,F.S,F.rho,kHe,F.rhow,F.g}) ;
    if ok
        KdFuvdC=[AssembleNodalBlock(MUA,X{1},"RowCol") ; AssembleNodalBlock(MUA,X{2},"RowCol")] ;
        return
    end
end

ndim=2;

hnod=reshape(F.h(MUA.connectivity,1),MUA.Nele,MUA.nod);   % Nele x nod
unod=reshape(F.ub(MUA.connectivity,1),MUA.Nele,MUA.nod);
vnod=reshape(F.vb(MUA.connectivity,1),MUA.Nele,MUA.nod);
Cnod=reshape(F.C(MUA.connectivity,1),MUA.Nele,MUA.nod);
mnod=reshape(F.m(MUA.connectivity,1),MUA.Nele,MUA.nod);

if SlidingLawCode(CtrlVar.SlidingLaw)==2   % Budd (all aliases)
    qnod=reshape(F.q(MUA.connectivity,1),MUA.Nele,MUA.nod);
else
    qnod=mnod*0 ;  % just to avoid asking this again within a loop
end

if ~isempty(F.muk)
    muknod=reshape(F.muk(MUA.connectivity,1),MUA.Nele,MUA.nod);
else
    muknod=mnod*0 ;
end

if ~isempty(F.V0)
    V0nod=reshape(F.V0(MUA.connectivity,1),MUA.Nele,MUA.nod);
else
    V0nod=mnod*0 ;
end


Bnod=reshape(F.B(MUA.connectivity,1),MUA.Nele,MUA.nod);
Snod=reshape(F.S(MUA.connectivity,1),MUA.Nele,MUA.nod);
rhonod=reshape(F.rho(MUA.connectivity,1),MUA.Nele,MUA.nod);


dFxdC=zeros(MUA.Nele,MUA.nod,MUA.nod);
dFydC=zeros(MUA.Nele,MUA.nod,MUA.nod);

for Iint=1:MUA.nip

    fun=shape_fun(Iint,ndim,MUA.nod,MUA.points) ;
    detJ=MUA.DetJ(:,Iint);

    hint=hnod*fun;
    uint=unod*fun;
    vint=vnod*fun;
    % For higher-order elements, Cint can become negative even if Cnod is positive at all nodes.
    % Cint=Cnod*fun; Cint(Cint<CtrlVar.Cmin)=CtrlVar.Cmin;
    [Cint,dCeffdC]=SmoothFloor(Cnod*fun,CtrlVar.Cmin,CtrlVar.CminWidth);  % smooth clipping
    mint=mnod*fun;
    qint=qnod*fun;
    mukint=muknod*fun;
    V0int=V0nod*fun;
    Bint=Bnod*fun;
    Sint=Snod*fun;
    Hint=Sint-Bint;
    rhoint=rhonod*fun;

    % The flotation thickness is evaluated at the integration point, from S, B and rho interpolated to the integration point.
    % It is linear in S and B, but not in rho, so this is not the same as interpolating a nodal hf if rho varies horizontally.
    % Routines that differentiate this model (dIdCq.m, FCC.m, FCuv.m, FBC.m, ...) must use the same convention.
    hfint=F.rhow*Hint./rhoint;
    Heint = HeavisideApprox(kHe(:,min(Iint,end)),hint-hfint,CtrlVar.Hh0);  % important to calculate Heint and deltaint in a consistent manner


    dtaudC=BasalDragdC(CtrlVar,Heint,hint,Hint,rhoint,F.rhow,F.g,uint,vint,Cint,mint,qint,mukint,V0int);   % (26 Oct 2026) dbeta/dC at the integration points, see BasalDragdC.m

    dtaudC = dtaudC.*dCeffdC ;   % chain rule from the smooth floor: dCeff/dC, taking dtaudC from Ceff to nodal C

    detJw=detJ*MUA.weights(Iint);
    for Inod=1:MUA.nod
        for Jnod=1:MUA.nod

            % \p F_x/C = Ctemp * u
            % \p F_y/C = Ctemp * y

            %  Fx_i =taux.*fun(Inod);
            % \p Fx_i/\p C_j = (\p taux/\p C_j) fun(Inod)  = Ctemp uint fun(Inod) fun(Jnod)

            dFxdC(:,Inod,Jnod)=dFxdC(:,Inod,Jnod)+dtaudC.*uint.*fun(Inod).*fun(Jnod).*detJw;
            dFydC(:,Inod,Jnod)=dFydC(:,Inod,Jnod)+dtaudC.*vint.*fun(Inod).*fun(Jnod).*detJw;

        end
    end
end

% (5 Dec 2026) assembled with the nodal assembly pattern (AssembleNodalBlock.m) instead of sparse(I,J,V)
KdFuvdC=[AssembleNodalBlock(MUA,dFxdC,"RowCol") ; AssembleNodalBlock(MUA,dFydC,"RowCol")] ;

end





