function KJBq=JhdotBq(CtrlVar,MUA,F,Meas,GaussNewton)

narginchk(4,5)

% (15 November 2026) GaussNewton=true returns only the Gauss-Newton part of the mixed derivative, ie without the term proportional to
% the residuals (hdot-hdot_meas). This is the part needed for a Gauss-Newton Hessian, see CalcDirectAdjointHessian.m and
% AssembleHessianBlocks.m. Default: false (the full mixed derivative).
if nargin<5 || isempty(GaussNewton)
    GaussNewton=false;
end
nargoutchk(1,1)

if dhdtMisfitMethod(CtrlVar)~="-nodal-integral-"
    % "-points-" and "-blocks-" formulations: Gauss-Newton term (A Gh)' W (A Gu) plus the residual term Rhu (and the same for v),
    % see dhdtObservationMisfit.m and dhdtAtPoints.m (14 November 2026)
    if GaussNewton
        [~,~,~,~,Mats]=dhdtObservationMisfit(CtrlVar,MUA,F,Meas,"Jacobians");
        Nnodes=MUA.Nnodes ; Mats.Rhu=sparse(Nnodes,Nnodes) ; Mats.Rhv=sparse(Nnodes,Nnodes) ;
    else
        [~,~,~,~,Mats]=dhdtObservationMisfit(CtrlVar,MUA,F,Meas,"Second");
    end
    [~,dhdB]=dGeometrydB(CtrlVar,F.s,F.S,F.B,F.b,F.rho,F.rhow) ;
    Nnodes=MUA.Nnodes ; m=numel(Mats.w) ;
    Dh=spdiags(dhdB(:),0,Nnodes,Nnodes) ;
    AGB=Mats.AGh*Dh ;   % d hdot/d B at the data: through h, and (15 Dec 2026) with the frictional melt through H=S-B (dH/dB=-1)
    if isfield(Mats,"AGH") && ~isempty(Mats.AGH)
        AGB=AGB-Mats.AGH ;
    end
    WAGB=spdiags(Mats.w,0,m,m)*AGB ;
    KJBq=[WAGB'*Mats.AGu+Dh*Mats.Rhu , WAGB'*Mats.AGv+Dh*Mats.Rhv] ;
    return
end

%% Explicit mixed second derivative of the dh/dt misfit term with respect to B and q=(u,v)
%
% $$ J_{\dot{h}} = \frac{1}{2 \mathcal{A}} \int \! \int \left ( \frac{\dot{h} - \dot{h}_{Meas}}{\dot{h}_{err}} \right )^2 dx \, dy ,  \qquad \dot{h} = a - \frac{1}{\rho} \nabla \cdot (\rho h \mathbf{v}) $$
%
% The model hdot depends on the velocities and on the thickness, and (with the upper surface s held fixed) the thickness is a function of B,
% h=h(B). J_hdot is therefore an explicit function of both q and B, and the mixed second derivative J^{pq}, with p=B, is not zero.
%
% With H'' = diag(dh/dB) (from dGeometrydB.m),
%
% $$ J^{Bq} = H'' \, \left [ J_{hu} \;\; J_{hv} \right ] , \qquad (J_{hu})_{ji} = \frac{\partial^2 J_{\dot{h}}}{\partial u_i \partial h_j} $$
%
% $$ \frac{\partial^2 J_{\dot{h}}}{\partial u_i \partial h_j} = \frac{1}{\mathcal{A}} \int \! \int \dot{h}_{err}^{-2} \left [ G^x_i \, S_j - (\dot{h}-\dot{h}_{Meas}) \, T^x_{ij} \right ] dx \, dy $$
%
% with
%
% $$ G^x_i = \left ( \partial_x h + h \frac{\partial_x \rho}{\rho} \right ) \phi_i + h \, \partial_x \phi_i  $$
%
% $$ S_j = \left ( \partial_x \phi_j + \phi_j \frac{\partial_x \rho}{\rho} \right ) u + \phi_j \partial_x u + \left ( \partial_y \phi_j + \phi_j \frac{\partial_y \rho}{\rho} \right ) v + \phi_j \partial_y v $$
%
% $$ T^x_{ij} = \left ( \partial_x \phi_j + \phi_j \frac{\partial_x \rho}{\rho} \right ) \phi_i + \phi_j \, \partial_x \phi_i $$
%
% and the v-derivative with x replaced by y. The matrix returned is n x 2n, with the row index the bedrock node and the column index the
% velocity node, ordered (u,v), i.e. in the same layout as the matrices returned by FBuv.m.
%
% Meas.dhdtCov is assumed to be diagonal, as in Jq.m, Jqq.m and Misfit.m. The data weights w=1/dhdt_err^2 are defined at the nodes and
% interpolated to the integration points, as in EvaluateJhdotAndDerivatives.m and Jqq.m.
%
% see also: Hess_qp.m, JhdotBB.m, FBuv.m, EvaluateJhdotAndDerivatives.m, dGeometrydB.m
%%

ndim=2 ; Nele=MUA.Nele ; nod=MUA.nod ; Nnodes=MUA.Nnodes ; Area=MUA.Area ;

if isempty(MUA.Deriv)
    [MUA.Deriv,MUA.DetJ]=CalcMuaMeshDerivatives(CtrlVar,MUA) ;
end

anod=reshape(F.as(MUA.connectivity,1),Nele,nod)+reshape(F.ab(MUA.connectivity,1),Nele,nod) ;
hnod=reshape(F.h(MUA.connectivity,1),Nele,nod) ;
unod=reshape(F.ub(MUA.connectivity,1),Nele,nod) ;
vnod=reshape(F.vb(MUA.connectivity,1),Nele,nod) ;
rhonod=reshape(F.rho(MUA.connectivity,1),Nele,nod) ;
dhdtMeasnod=reshape(Meas.dhdt(MUA.connectivity,1),Nele,nod) ;

dhdtW=1./full(diag(Meas.dhdtCov)) ;
dhdtWnod=reshape(dhdtW(MUA.connectivity,1),Nele,nod) ;

Ju=zeros(Nele,nod,nod) ;      % stored as [Nele , j (thickness node) , i (velocity node)]
Jv=zeros(Nele,nod,nod) ;
% (7 Dec 2026) basal frictional melt: d hdot/d u_i = -(Gx_i+dawdu N_i), d hdot/d h_j = -(S_j+dawdh N_j), and the part through the water depth,
% d hdot/d B_j = +dawdH N_j at fixed h, which is not scaled by dh/dB (JHu, JHv). The residual-weighted second derivatives of a_w are not included.
UseAw=isfield(CtrlVar,"BasalFrictionalMelt") && CtrlVar.BasalFrictionalMelt.isOn ;
JHu=zeros(Nele,nod,nod) ;
JHv=zeros(Nele,nod,nod) ;
if UseAw
    AW=BasalFrictionalMeltIntPoints(CtrlVar,MUA,F) ;   % (7 Dec 2026) cached, all integration points
end

for Iint=1:MUA.nip

    fun=shape_fun(Iint,ndim,nod,MUA.points) ;
    detJ=MUA.DetJ(:,Iint) ;
    Deriv=MUA.Deriv(:,:,:,Iint) ;
    Dx=reshape(Deriv(:,1,:),Nele,nod) ;
    Dy=reshape(Deriv(:,2,:),Nele,nod) ;

    aint=anod*fun ; hint=hnod*fun ; uint=unod*fun ; vint=vnod*fun ; rhoint=rhonod*fun ;
    hdotMeasint=dhdtMeasnod*fun ; wint=dhdtWnod*fun ;

    dhdx=sum(Dx.*hnod,2) ; dhdy=sum(Dy.*hnod,2) ;
    dudx=sum(Dx.*unod,2) ; dvdy=sum(Dy.*vnod,2) ;
    drhodx=sum(Dx.*rhonod,2) ; drhody=sum(Dy.*rhonod,2) ;

    % the model dh/dt at the integration point, as in EvaluateJhdotAndDerivatives.m
    hdot=aint-(rhoint.*dhdx.*uint+rhoint.*hint.*dudx+drhodx.*hint.*uint+rhoint.*dhdy.*vint+rhoint.*hint.*dvdy+drhody.*hint.*vint)./rhoint ;
    res=hdot-hdotMeasint ;
    if GaussNewton ; res=0*res ; end   % Gauss-Newton part only

    W=detJ.*MUA.weights(Iint).*wint./Area ;

    kx=dhdx+hint.*drhodx./rhoint ; ky=dhdy+hint.*drhody./rhoint ;
    funR=fun.' ;
    Gx=kx.*funR+hint.*Dx ;  Gy=ky.*funR+hint.*Dy ;                 % Nele x nod, index i
    Px=Dx+(drhodx./rhoint).*funR ;  Py=Dy+(drhody./rhoint).*funR ;  % Nele x nod, index j
    S=Px.*uint+funR.*dudx+Py.*vint+funR.*dvdy ;                     % Nele x nod, index j
    dawdH=zeros(Nele,1) ;
    if UseAw
        aw=AW.aw(:,Iint) ; dawdu=AW.dawdu(:,Iint) ; dawdv=AW.dawdv(:,Iint) ; dawdh=AW.dawdh(:,Iint) ; dawdH=AW.dawdH(:,Iint) ;
        if ~GaussNewton
            res=res-aw ;   % the residual includes -a_w
        end
        Gx=Gx+dawdu.*funR ;
        Gy=Gy+dawdv.*funR ;
        S=S+dawdh.*funR ;
    end

    for Inod=1:nod
        Tx=Px.*fun(Inod)+funR.*Dx(:,Inod) ;    % Nele x nod (index j)
        Ty=Py.*fun(Inod)+funR.*Dy(:,Inod) ;
        Ju(:,:,Inod)=Ju(:,:,Inod)+W.*(Gx(:,Inod).*S-res.*Tx) ;
        Jv(:,:,Inod)=Jv(:,:,Inod)+W.*(Gy(:,Inod).*S-res.*Ty) ;
        JHu(:,:,Inod)=JHu(:,:,Inod)-W.*Gx(:,Inod).*(dawdH.*funR) ;
        JHv(:,:,Inod)=JHv(:,:,Inod)-W.*Gy(:,Inod).*(dawdH.*funR) ;
    end

end

nnzTot=nod*nod*Nele ; Iind=zeros(nnzTot,1) ; Jind=zeros(nnzTot,1) ; Xu=zeros(nnzTot,1) ; Xv=zeros(nnzTot,1) ; istak=0 ;
for Inod=1:nod
    for Jnod=1:nod
        Iind(istak+1:istak+Nele)=MUA.connectivity(:,Jnod) ;     % row: thickness (bedrock) node j
        Jind(istak+1:istak+Nele)=MUA.connectivity(:,Inod) ;     % column: velocity node i
        Xu(istak+1:istak+Nele)=Ju(:,Jnod,Inod) ;
        Xv(istak+1:istak+Nele)=Jv(:,Jnod,Inod) ;
        istak=istak+Nele ;
    end
end
Jhu=sparse(Iind,Jind,Xu,Nnodes,Nnodes) ;
Jhv=sparse(Iind,Jind,Xv,Nnodes,Nnodes) ;

[~,dhdB]=dGeometrydB(CtrlVar,F.s,F.S,F.B,F.b,F.rho,F.rhow) ;
Dh=spdiags(dhdB(:),0,Nnodes,Nnodes) ;

KJBq=[Dh*Jhu , Dh*Jhv] ;
if UseAw
    KJBq=KJBq+[AssembleNodalBlock(MUA,permute(JHu,[1 2 3]),"RowCol") , AssembleNodalBlock(MUA,permute(JHv,[1 2 3]),"RowCol")] ;   % rows B (index j), columns u, v (index i)
end

end
