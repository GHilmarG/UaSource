function KJpp=Jpp(CtrlVar,MUA,F,Meas,GaussNewton)

narginchk(2,5)
if nargin<5 || isempty(GaussNewton) ; GaussNewton=false ; end
% (18 Nov 2026) GaussNewton=true: omit the term of the dh/dt misfit that is proportional to the residuals (through d2h/dB2, which
% is non-zero for thin ice), see JhdotBB.m. Used for the Gauss-Newton Hessian (AssembleHessianBlocks.m with Type "-GN-").

%% Builds the Hessian term, Jpp, which is
%
% $$\delta^2_{pp} J $$ 
%
% This is the Hessian resulting from explicit dependency of J on p. 
%
% This is therefore a very easy term to calculate.
%
%% Contributions
%
% There are two:
%
% # the regularisation terms, whose Hessians are the precision matrices QA, QB and QC
% # the misfit with respect to direct observations of B, if any
% # the dh/dt misfit, when inverting for B. The model dh/dt depends on the thickness, and h=h(B), so J_hdot depends explicitly on B,
%   see JhdotBB.m. This needs F and Meas, which are therefore additional (optional) inputs.
%
% Both are built in
%
%   [G,QA,QB,QC,HBobs]=BuildMetricMatrix(CtrlVar,MUA,Meas)
%
% and stored as fields of MUA. Note that BuildMetricMatrix.m deliberately keeps HBobs out of QB, and out of the
% metric G. That is the correct split: the metric used for the Riesz mapping and for the trust region is the prior
% precision alone, whereas the Hessian needs the prior plus the data term. The two are therefore added together here
% and not in BuildMetricMatrix.m
%
% The scaling matches without any rescaling. BobsMisfit.m in Regularisation.m forms
%
% $$ J_{B_{obs}} = \frac{1}{2} \, r^T \Sigma^{-1} r , \qquad r = O B - B_{obs} $$
%
% so that its Hessian is $O^T \Sigma^{-1} O$, which is exactly HBobs.
%
% Inactive fields drop out automatically: BuildRegularisationPrecisionMatrices.m returns empty matrices for the
% fields not being inverted for, and blkdiag then omits those blocks. HBobs is likewise empty unless B is inverted
% for and direct observations of B have been provided.
%
%  see also: BuildMetricMatrix.m, BuildRegularisationPrecisionMatrices.m, Fpp.m, CalcDirectAdjointHessian.m
%
%%%



QA=MUA.QA;
QB=MUA.QB;
QC=MUA.QC;

% add the Hessian of the direct-B-observation misfit to the B block
%
% The isfield test is needed because MUA.HBobs is only set where BuildMetricMatrix.m has been called, i.e. within
% InvertForModelParameters.m

if isfield(MUA,"HBobs") && ~isempty(MUA.HBobs)
    QB=QB+MUA.HBobs;
end


KJpp=blkdiag(QA,QB,QC) ;

% add the explicit dependence of the dh/dt misfit term on B, through the thickness h=h(B). It only affects the B block.
[isA,isB,~]=isABC(CtrlVar) ;
[~,is_dhdt_meas]=is_uv_dhdt_Meas(CtrlVar) ;

if isB && is_dhdt_meas

    if nargin<4 || isempty(F) || isempty(Meas)
        error("Jpp:FandMeasNeeded","Jpp needs the inputs F and Meas when inverting for B with dh/dt measurements.")
    end

    nA=0 ; if isA ; nA=size(QA,1) ; end
    iB=nA+(1:size(QB,1)) ;
    KJpp(iB,iB)=KJpp(iB,iB)+JhdotBB(CtrlVar,MUA,F,Meas,GaussNewton) ;

end

% (7 Dec 2026) basal melt due to frictional heating: the dh/dt misfit depends directly on C (and B), Gauss-Newton blocks from JhdotC.m
[~,~,isC]=isABC(CtrlVar) ;
if isC && is_dhdt_meas && isfield(CtrlVar,"BasalFrictionalMelt") && CtrlVar.BasalFrictionalMelt.isOn
    if nargin<4 || isempty(F) || isempty(Meas)
        error("Jpp:FandMeasNeeded","Jpp needs the inputs F and Meas with dh/dt measurements and the basal frictional melt.")
    end
    nA=0 ; if isA ; nA=size(QA,1) ; end
    nB=0 ; if isB ; nB=size(QB,1) ; end
    iC=nA+nB+(1:size(QC,1)) ;
    [~,KCC,KCB]=JhdotC(CtrlVar,MUA,F,Meas) ;
    KJpp(iC,iC)=KJpp(iC,iC)+KCC ;
    if isB
        iB=nA+(1:nB) ;
        KJpp(iC,iB)=KJpp(iC,iB)+KCB ;
        KJpp(iB,iC)=KJpp(iB,iC)+KCB.' ;
    end
end


end
