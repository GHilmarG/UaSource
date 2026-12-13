




function  [UserVar,RunInfo,F,xNod,yNod,EleSizeDesired,ElementsToBeRefined,ElementsToBeCoarsened]=...
    NewDesiredEleSizesAndElementsToRefineOrCoarsen2(UserVar,RunInfo,CtrlVar,MUA,BCs,F,l)


narginchk(7,7)

%
% Estimates optimal element sizes based on number of explicit error estimators
% The estimates are given at the nodal points of the current FE mesh
%

% Scales element sizes to fit within the range of CtrlVar.MeshSizeMin to CtrlVar.MeshSizeMax
%



% Calculate current element sizes
EleArea=TriAreaFE(MUA.coordinates,MUA.connectivity);

% (30 Nov 2026) Mean area of the elements around each node, using accumarray. Previously the sparse averaging matrix of Ele2Nodes.m
% was built and rescaled in each call, only to be used once here (35k nodes: 0.030 s per call instead of 0.002 s).
NodesOfElements=MUA.connectivity(:);
AreaSum=accumarray(NodesOfElements,repmat(EleArea,MUA.nod,1),[MUA.Nnodes 1]);
ElePerNode=accumarray(NodesOfElements,1,[MUA.Nnodes 1]);
EleSizeCurrent=sqrt(AreaSum./ElePerNode);  % Elesizes around nodes
 

xNod=MUA.coordinates(:,1) ; yNod=MUA.coordinates(:,2);

EleSizeDesired=zeros(numel(xNod),1)+CtrlVar.MeshSizeMax ;
EleSizeIndicator =zeros(numel(xNod),1)+CtrlVar.MeshSizeMax ;

NodalErrorIndicators=[];
isCalculated=false;

RunInfo.Forward.ubvbRecalculatedOnNewMesh=isCalculated;


%CalcVel=any(arrayfun(@(x) strcmpi(x,'effective strain rates'),CtrlVar.RefineCriteria) | arrayfun(@(x) strcmpi(x,'residuals'),CtrlVar.RefineCriteria));

for I=1:numel(CtrlVar.ExplicitMeshRefinementCriteria)
    
    ErrorIndicatorUsefull=1;
    
    if isempty(CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin)
        CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin=CtrlVar.MeshSizeMin;
    end
    if isempty(CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax)
        CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax=CtrlVar.MeshSizeMax;
    end
    
    if ~CtrlVar.ExplicitMeshRefinementCriteria(I).Use
        continue
    end
    
    
    
    %% calculations specific to error criterion start
    switch lower(CtrlVar.ExplicitMeshRefinementCriteria(I).Name)
        
        case 'effective strain rates'
            
            if CtrlVar.InfoLevelAdaptiveMeshing>=1
                fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            end
            u=F.ub+F.ud ; v=F.vb+F.vd;
            
            if (RunInfo.MeshAdapt.isChanged  && ~isCalculated) || (all(u==0) && all(v==0))
                % (30 Nov 2026) the assembly patterns are deferred during the adapt-mesh iterations (see AdaptMesh2025.m), build them ahead of the uv solve
                CtrlVarPattern=CtrlVar;
                CtrlVarPattern.MUA.AssemblyPattern.Defer=false;
                MUA=UpdateMUA(CtrlVarPattern,MUA);
                [UserVar,RunInfo,F,l]= uv(UserVar,RunInfo,CtrlVar,MUA,BCs,F,l);
                isCalculated=true;
                RunInfo.Forward.ubvbRecalculatedOnNewMesh=isCalculated;
            end
            
            u=F.ub+F.ud ; v=F.vb+F.vd;
            [~,~,~,ErrorProxy]=CalcHorizontalNodalStrainRates(CtrlVar,MUA,u,v);
            
        case 'effective strain rates gradient'
            if CtrlVar.InfoLevelAdaptiveMeshing>=1
                fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            end
            u=F.ub+F.ud ; v=F.vb+F.vd;
            
            if (RunInfo.MeshAdapt.isChanged  && ~isCalculated) || (all(u==0) && all(v==0))
               
                % (30 Nov 2026) the assembly patterns are deferred during the adapt-mesh iterations (see AdaptMesh2025.m), build them ahead of the uv solve
                CtrlVarPattern=CtrlVar;
                CtrlVarPattern.MUA.AssemblyPattern.Defer=false;
                MUA=UpdateMUA(CtrlVarPattern,MUA);
                [UserVar,RunInfo,F,l]= uv(UserVar,RunInfo,CtrlVar,MUA,BCs,F,l);
                isCalculated=true;
                RunInfo.Forward.ubvbRecalculatedOnNewMesh=isCalculated;
            end
            
            u=F.ub+F.ud ; v=F.vb+F.vd;
            [~,~,~,ErrorProxy]=CalcHorizontalNodalStrainRates(CtrlVar,MUA,u,v);
            [dfdx,dfdy]=calcFEderivativesMUA(ErrorProxy,MUA,CtrlVar);
            [dfdx,dfdy]=ProjectFintOntoNodes(CtrlVar,MUA,dfdx,dfdy);
            ErrorProxy=sqrt(dfdx.*dfdx+dfdy.*dfdy);
            
            
        case 'flotation'
            
            if CtrlVar.InfoLevelAdaptiveMeshing>=1
                fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            end
            hf=(F.S-F.B)*F.rhow./F.rho ;
            ErrorProxy = DiracDelta(1/CtrlVar.RefineDiracDeltaWidth,F.h-hf,CtrlVar.RefineDiracDeltaOffset);
            
        case 'thickness gradient'
            
            fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            [dfdx,dfdy]=calcFEderivativesMUA(F.h,MUA,CtrlVar);
            [dfdx,dfdy]=ProjectFintOntoNodes(CtrlVar,MUA,dfdx,dfdy);
            ErrorProxy=sqrt(dfdx.*dfdx+dfdy.*dfdy);
            
        case 'upper surface gradient'
            if CtrlVar.InfoLevelAdaptiveMeshing>=1
                fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            end
            [dfdx,dfdy]=calcFEderivativesMUA(F.s,MUA,CtrlVar);
            [dfdx,dfdy]=ProjectFintOntoNodes(CtrlVar,MUA,dfdx,dfdy);
            ErrorProxy=sqrt(dfdx.*dfdx+dfdy.*dfdy);
            
        case 'lower surface gradient'
            if CtrlVar.InfoLevelAdaptiveMeshing>=1
                fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            end
            [dfdx,dfdy]=calcFEderivativesMUA(F.b,MUA,CtrlVar);
            [dfdx,dfdy]=ProjectFintOntoNodes(CtrlVar,MUA,dfdx,dfdy);
            ErrorProxy=sqrt(dfdx.*dfdx+dfdy.*dfdy);
            
        case 'dhdt gradient'
            if CtrlVar.InfoLevelAdaptiveMeshing>=1
                fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            end
            
            ErrorProxy=abs(F.dhdt);
            if all(ErrorProxy<100*eps)
                ErrorIndicatorUsefull=0;
                fprintf(CtrlVar.fidlog,' remeshing criterion %s too small to be of use and discarded. \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            else
                
                [dfdx,dfdy]=calcFEderivativesMUA(F.dhdt,MUA,CtrlVar);
                [dfdx,dfdy]=ProjectFintOntoNodes(CtrlVar,MUA,dfdx,dfdy);
                ErrorProxy=sqrt(dfdx.*dfdx+dfdy.*dfdy);
            end
            
        case '|dhdt|'
            
            fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name);
            ErrorProxy=abs(F.dhdt);
            if all(ErrorProxy<1e-5)
                ErrorIndicatorUsefull=0;
            end
            
        otherwise
            
            
            fprintf(CtrlVar.fidlog,' remeshing criterion is : %s \n ',CtrlVar.RefineCriteria{I});
            error(' what case? ')
            
    end
    
    
    %% calculations specific to error criterion done
    
    EleSizeIndicator=Error2EleSize(CtrlVar,ErrorProxy,CtrlVar.ExplicitMeshRefinementCriteria(I).Scale,...
        CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin,...
        CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax,...
        CtrlVar.ExplicitMeshRefinementCriteria(I).p);
    % take the minimum of each error indicator as measure for ele size
    EleSizeDesired=min(EleSizeDesired,EleSizeIndicator);
    
    
    
    %% Plots
    if   CtrlVar.doplots==1 && CtrlVar.doAdaptMeshPlots && CtrlVar.InfoLevelAdaptiveMeshing>=10
        
        FigName=['Explicit Mesh Refinement ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name];
        fig=FindOrCreateFigure(FigName);
        clf(fig)
      
        
        subplot(1,3,1) ; hold off
        %plot(ErrorProxy,EleSizeIndicator,'.r') ;
        %semilogy(ErrorProxy,EleSizeIndicator,'.r') ;
        loglog(ErrorProxy,EleSizeIndicator,'.r') ;
        title('Desired element sizes as a function of error proxy')
        xlabel(['Error proxy: ',CtrlVar.ExplicitMeshRefinementCriteria(I).Name])
        ylabel('Ele Size Estimate')
        
        hold on
        plot([CtrlVar.ExplicitMeshRefinementCriteria(I).Scale CtrlVar.ExplicitMeshRefinementCriteria(I).Scale],...
            [CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin,CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax],'g');
        
        subplot(1,3,2) ; hold off
        histogram(EleSizeIndicator) ;  xlabel('EleSizeIndicator') ; ylabel('# Elements')
        title(sprintf('Scale=%g hMin=%g hMax=%g',...
            CtrlVar.ExplicitMeshRefinementCriteria(I).Scale,...
            CtrlVar.ExplicitMeshRefinementCriteria(I).EleMin,...
            CtrlVar.ExplicitMeshRefinementCriteria(I).EleMax))
        
        subplot(1,3,3) ; hold off
        histogram(EleSizeIndicator./EleSizeCurrent) ;
        xlabel('EleSizeIndicator./EleSizeCurrent') ;
        ylabel('# Elements')
    end
    
    
    %%
    
    
end


if all(EleSizeDesired==CtrlVar.MeshSizeMax) || (isnan(CtrlVar.MeshSizeMax) && all(isnan(EleSizeDesired)))   % (2 Nov 2026) NaN==NaN is false, so a NaN CtrlVar.MeshSizeMax must be tested separately
    if CtrlVar.InfoLevelAdaptiveMeshing>=100
        fprintf(' After using inbuilt relative error criteria, all desired ele sizes are equal to CtrlVar.MeshSizeMax=%g.\n',CtrlVar.MeshSizeMax)
        fprintf(' This most likely happened because either no relative error criteria were specified, or none were applicable. \n')
        fprintf(' Will now set all ele sizes equal to CtrlVar.MeshSize=%g \n ',CtrlVar.MeshSize);
    end
    EleSizeDesired=zeros(MUA.Nnodes,1)+CtrlVar.MeshSize;
end


% do not allow EleSize to change too much and take a weighted average of
% the previous and the new EleSize:
%EleSizeDesired=0.95*EleSizeDesired+0.05*EleSizeCurrent;
W=0.5;
EleSizeDesired=W*EleSizeDesired+(1-W)*EleSizeCurrent;

% and also put strict limits on change in EleSize:
EleSizeRatio=EleSizeDesired./EleSizeCurrent;

I=EleSizeRatio>CtrlVar.MaxRatioOfChangeInEleSizeDuringAdaptMeshing;
EleSizeDesired(I)=CtrlVar.MaxRatioOfChangeInEleSizeDuringAdaptMeshing*EleSizeCurrent(I);

I=EleSizeRatio<CtrlVar.MinRatioOfChangeInEleSizeDuringAdaptMeshing ;
EleSizeDesired(I)=CtrlVar.MinRatioOfChangeInEleSizeDuringAdaptMeshing*EleSizeCurrent(I);

%%
% Set elesizes around GL to a specific value

% Range-based mesh refinement
isRangeBased=isfield(CtrlVar,'MeshAdapt') && (~isempty(CtrlVar.MeshAdapt.GLrange) || ~isempty(CtrlVar.MeshAdapt.CFrange));

if isRangeBased
    
    % (30 Nov 2026) For each front (grounding lines, calving fronts), the distance from every node to the nearest point along the
    % front is calculated once, using a single nearest-neighbour search (DistanceToNearestPoint, below), and the nodes within each of
    % the distances in CtrlVar.MeshAdapt.GLrange and CFrange are then found by comparing with that distance. Previously, a rangesearch
    % from every point along the front was done for each row of GLrange and CFrange (FindAllNodesWithinGivenRangeFromGroundingLine.m),
    % followed by unique() over the (strongly overlapping) results. This gives the same nodes, and is much faster on meshes that are
    % fine near the fronts (see UaChangeLog.m).
    CtrlVar.PlotGLs=0; CtrlVar.GLsubdivide=1; CtrlVar.LineUpGLs=0;
    
    if ~isempty(CtrlVar.MeshAdapt.GLrange)
        % GL refinement
        %fprintf('Remeshing based on distance of nodes from grounding line.\n')
        
        [xGL,yGL]=PlotGroundingLines(CtrlVar,MUA,F.GF);  % no need to align GL.
        DistGL=DistanceToNearestPoint(xNod,yNod,xGL,yGL);
        for I=1:size(CtrlVar.MeshAdapt.GLrange,1)
            
            ds=CtrlVar.MeshAdapt.GLrange(I,1);
            dh=CtrlVar.MeshAdapt.GLrange(I,2);
            if dh<CtrlVar.MeshSizeMin
                if CtrlVar.InfoLevelAdaptiveMeshing>=1
                    fprintf('---> Warning: CtrlVar.MeshAdapt.GLrange(%i,2)=%g<CtrlVar.MeshSizeMin=%g \n',I,dh,CtrlVar.MeshSizeMin)
                    fprintf('              Setting CtrlVar.MeshAdapt.GLrange(%i,2)=%g \n',I,CtrlVar.MeshSizeMin)
                end
                dh=CtrlVar.MeshSizeMin;
            end
            if CtrlVar.InfoLevelAdaptiveMeshing>=10
                fprintf('Nodes within the distance of %g from the grounding line are given the target element size %g \n',ds,dh)
            end
            ID=DistGL<=ds;
            
            EleSizeIndicator(ID)=dh;
            EleSizeDesired=min(EleSizeDesired,EleSizeIndicator);
        end
    end
    
    if ~isempty(CtrlVar.MeshAdapt.CFrange) && ~isempty(F.LSF) 
        % Calving-Front refinement
        %fprintf('Remeshing based on distance of nodes from calving fronts.\n')
        
       
        
        [xCF,yCF]=PlotCalvingFronts(CtrlVar,MUA,F);
        DistCF=DistanceToNearestPoint(xNod,yNod,xCF,yCF);
        for I=1:size(CtrlVar.MeshAdapt.CFrange,1)
            
            ds=CtrlVar.MeshAdapt.CFrange(I,1);
            dh=CtrlVar.MeshAdapt.CFrange(I,2);
            if dh<CtrlVar.MeshSizeMin
                if CtrlVar.InfoLevelAdaptiveMeshing>=1
                    fprintf('---> Warning: CtrlVar.MeshAdapt.CFrange(%i,2)=%g<CtrlVar.MeshSizeMin=%g \n',I,dh,CtrlVar.MeshSizeMin)
                    fprintf('              Setting CtrlVar.MeshAdapt.CFrange(%i,2)=%g \n',I,CtrlVar.MeshSizeMin)
                end
                dh=CtrlVar.MeshSizeMin;
            end
            if CtrlVar.InfoLevelAdaptiveMeshing>=10
                fprintf('Nodes within the distance of %g from calving fronts are given the target element size %g \n',ds,dh)
            end
            ID=DistCF<=ds;
            
            EleSizeIndicator(ID)=dh;
            EleSizeDesired=min(EleSizeDesired,EleSizeIndicator);
        end
    end
    
    
end
%%


% No further user defined modifications to EleSizeDesired

%% now create a (logical) list of elements to be locally refined


% (2 Nov 2026) Nodes without a finite target size (eg with CtrlVar.MeshSizeMax=NaN, where no criterion applies) keep their current
% size, ie their size ratio is 1 and they are neither refined nor coarsened. Previously their target size remained NaN.
I=~isfinite(EleSizeDesired) ; EleSizeDesired(I)=EleSizeCurrent(I) ;

eRatio=EleSizeDesired./EleSizeCurrent;
%eRatio=Nodes2EleMean(MUA.connectivity,eRatio);
%eRatio=mean(reshape(eRatio(MUA.connectivity),MUA.Nele,MUA.nod),2);  
eRatio=min(reshape(eRatio(MUA.connectivity),MUA.Nele,MUA.nod),[],2);  


% do not refine a greater number of elements than CtrlVar.MeshRefinementRatio*CurrentNumberOfElements
% at any given refinement step

% (2 Nov 2026) The thresholds are taken from the finite ratios only. Previously NaN ratios (sorted last) could make the threshold NaN
% if fewer than CtrlVar.LocalAdaptMeshRatio of the elements had a finite ratio, and then no element was refined or coarsened. With all
% ratios finite, the thresholds are the same as before.
test=sort(eRatio(isfinite(eRatio)));
if isempty(test) ; test=NaN ; end
kR=min(max(ceil(numel(eRatio)*CtrlVar.LocalAdaptMeshRatio),1),numel(test)) ;
kC=min(max(floor(numel(eRatio)*CtrlVar.LocalAdaptMeshRatio),1),numel(test)) ;
Ratio=0.9;
ElementsToBeRefined=eRatio<=test(kR) & eRatio<Ratio;

% have to make sure that if an element has just been refined that it will not
% then afterwards be a candidate for coarsening. If an element was refined, the
% size decreased by about a factor of 2 so if the ratio was R+eps it is now
% R/2+eps and I must set eRatio>2*R at the very least, for coarsening

ElementsToBeCoarsened=eRatio>=test(kC) & eRatio>(2.1*Ratio);

%end



%% Now finally a user modification to EleSizeDesired and ElementsToBeRefined

% Now get user modifications

[UserVar,RunInfo,F,l,EleSizeDesired,ElementsToBeRefined,ElementsToBeCoarsened]=GetDesiredEleSize(UserVar,RunInfo,CtrlVar,MUA,BCs,F,l,EleSizeDesired,ElementsToBeRefined,ElementsToBeCoarsened,NodalErrorIndicators);


assert(numel(xNod)==numel(yNod) && numel(xNod)==numel(EleSizeDesired),' Number of elements in x, y, and EleSize must be equal')


if   CtrlVar.doplots==1 && CtrlVar.doAdaptMeshPlots && CtrlVar.InfoLevelAdaptiveMeshing>=100
    
    xyRange=range(MUA.coordinates);
    
    xyRatio=xyRange(2)/xyRange(1);
    if xyRatio<1
        
        xFigWidth=1000;
        yFigWidth=25+xFigWidth*xyRatio;
    else
        yFigWidth=1000;
        xFigWidth=yFigWidth/xyRatio;
    end
    
    
    if contains(lower(CtrlVar.MeshRefinementMethod),'global')
        
        FigureName="Global mesh refinement"; 
        
        fig=FindOrCreateFigure(FigureName) ;
        clf(fig)
        subplot(1,2,1,'replace')
        hold off
        PlotNodalBasedQuantities(MUA.connectivity,MUA.coordinates,EleSizeDesired,CtrlVar);
        title(' final desired ele sizes after user modification ');
        
        subplot(1,2,2,'replace')
        PlotNodalBasedQuantities(MUA.connectivity,MUA.coordinates,EleSizeCurrent,CtrlVar);
        title(' current ele sizes  ');
        hold off
        drawnow
        
        
        
    elseif contains(lower(CtrlVar.MeshRefinementMethod),'local')
                
        
        nRefineEle=numel(find(ElementsToBeRefined));
        nCoarsenedEle=numel(find(ElementsToBeCoarsened)) ;
        
        if nRefineEle>0 || nCoarsenedEle>0
            
            FigureName="Local mesh refinement";
            
            fig=FindOrCreateFigure(FigureName) ;
            clf(fig)
            CtrlVar.WhenPlottingMesh_PlotMeshBoundaryCoordinatesToo=0;
            
            PlotMuaMesh(CtrlVar,MUA,nan,'k');
            hold on
            PlotMuaMesh(CtrlVar,MUA,ElementsToBeRefined,'b');
            PlotMuaMesh(CtrlVar,MUA,ElementsToBeCoarsened,'r');
            axis tight
            
            nR=numel(find(ElementsToBeRefined));
            nC=numel(find(ElementsToBeCoarsened));
            title(sprintf('Elements to be refined(%i)/coarsened(%i) in blue/red',nR,nC))
            drawnow
        end
        fprintf('  Number of elements to be refined: %i \n',numel(find(ElementsToBeRefined)))
        fprintf('Number of elements to be coarsened: %i \n',numel(find(ElementsToBeCoarsened)))

        
    end
    
    
end

end



function D=DistanceToNearestPoint(x,y,xP,yP)

%%
% (30 Nov 2026) Distance from each node (x,y) to the nearest of the points (xP,yP), eg the points along grounding lines or calving
% fronts as returned by PlotGroundingLines.m and PlotCalvingFronts.m. NaN (segment separators) are ignored.
%
% A node is within the distance ds of at least one of the points if and only if D<=ds, so one nearest-neighbour search replaces a
% range search from each of the points for each distance ds.
%
% If there are no points, D is inf at all nodes.
%
%%

P=[xP(:) yP(:)];
P=P(all(isfinite(P),2),:);

if isempty(P)
    D=inf(numel(x),1);
    return
end

[~,D]=knnsearch(P,[x(:) y(:)]);

end






