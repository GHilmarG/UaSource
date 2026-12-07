function Xmat=JqqKernel(MUA,Deriv,DetJ,conn,hv,rhov,wv,Area,dawdu,dawdv,R) %#ok<INUSD>

%% Element kernel of the dh/dt misfit part of Jqq.m (nodal-integral method), compiled with MATLAB Coder (5 Dec 2026); see README.md in this folder
%
% Entry point for code generation (BuildUaCompiled.m, variants "Jqq" and "Jqq_n3i6"), called through InverseKernelCompiled.m
% from Jqq.m if CtrlVar.InverseMatrixAssembly.CompiledKernel=true. Replaces the loop over integration points of the vectorised
% code by a loop over elements (parfor, OpenMP), with the loop over integration points inside, and the same terms written for one
% element and one integration point. The pointwise functions are called with scalar arguments.
%
% Inputs: MUA (Nele, nod, nip, points, weights), MUA.Deriv and MUA.DetJ as separate arrays, the connectivity, nodal vectors
% (Nnodes x 1; the nodal values of each element are gathered here), and R, the run-time parameters (MakeKernelParamsFlex.m).
%
% Output: Xmat, the element matrices, element-major: Xmat(:,e)=[k1(:) ; k2(:) ; ...], each k a nod x nod matrix. InverseKernelCompiled.m
% reshapes them into Nele x nod x nod arrays, in the storage order of the vectorised code, which are then assembled as there.
%
% Interpreted, this function is slow.
%%

% wv: the nodal weights of the dh/dt misfit, 1./diag(Meas.dhdtCov); Area: MUA.Area. R is not used, but kept so that all inverse
% kernels have the same inputs around the nodal vectors.
% dawdu, dawdv (7 Dec 2026): Nele x nip, the derivatives of the basal frictional melt a_w with respect to the integration-point velocities
% (BasalFrictionalMeltIntPoints.m), added to the linearised dh/dt operator as in the vectorised Jqq.m; empty if the frictional melt is off.

Nele=MUA.Nele ; nod=MUA.nod ; nip=MUA.nip ; ndim=2 ;
assert(nod<=10) ; assert(nip<=37) ;

N=zeros(nod,nip) ;
for Iint=1:nip
    N(:,Iint)=shape_fun(Iint,ndim,nod,MUA.points) ;
end
weights=MUA.weights ;
UseAw=~isempty(dawdu) ;   % (7 Dec 2026)

Xmat=coder.nullcopy(zeros(3*nod*nod,Nele)) ;   % [juu(:) ; jvv(:) ; juv(:)], j(Knod,Inod) = Juu(e,Knod,Inod) of Jqq.m (column Knod, row Inod)

parfor e=1:Nele
    idx=conn(e,:) ;
    hn=hv(idx).' ; rhon=rhov(idx).' ; wn=wv(idx).' ;
    juu=zeros(nod,nod) ; jvv=zeros(nod,nod) ; juv=zeros(nod,nod) ;
    for Iint=1:nip
        fun=N(:,Iint) ; funR=fun.' ;
        Dx=reshape(Deriv(e,1,:,Iint),1,nod) ;
        Dy=reshape(Deriv(e,2,:,Iint),1,nod) ;
        detJw=DetJ(e,Iint)*weights(Iint) ;
        hint=hn*fun ; rhoint=rhon*fun ; wint=wn*fun ;
        dhdx=Dx*hn.' ; dhdy=Dy*hn.' ;
        drhodx=Dx*rhon.' ; drhody=Dy*rhon.' ;
        kx=dhdx+hint*drhodx/rhoint ;
        ky=dhdy+hint*drhody/rhoint ;
        W=detJw*wint/Area ;
        Gx=kx*funR+hint*Dx ;
        Gy=ky*funR+hint*Dy ;
        if UseAw   % (7 Dec 2026) basal frictional melt: d hdot/d u_j also contains -dawdu N_j
            Gx=Gx+dawdu(e,Iint)*funR ;
            Gy=Gy+dawdv(e,Iint)*funR ;
        end
        for Inod=1:nod
            WGx=W*Gx(Inod) ;
            WGy=W*Gy(Inod) ;
            for Knod=1:nod
                juu(Knod,Inod)=juu(Knod,Inod)+WGx*Gx(Knod) ;
                jvv(Knod,Inod)=jvv(Knod,Inod)+WGy*Gy(Knod) ;
                juv(Knod,Inod)=juv(Knod,Inod)+WGx*Gy(Knod) ;
            end
        end
    end
    Xmat(:,e)=[juu(:) ; jvv(:) ; juv(:)] ;
end

end
