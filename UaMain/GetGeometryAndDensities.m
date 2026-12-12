function [UserVar,F]=GetGeometryAndDensities(UserVar,CtrlVar,MUA,F,FieldsToBeDefined)

%
% Wrapper around DefineGeometry.m
%
% Calls DefineGeometry and does some error checks on the returned values.
%
% Only updates on s, b, B and S fields if these variables
% are contained in the string FieldsToBeDefined.
%
% Otherwise returns input fields.
%
%


nOut=nargout;
if nOut~=2
    error('Ua:GetGeometry','Need 2 output arguments')
end


if nargin<5 || isempty(FieldsToBeDefined)
    FieldsToBeDefined="-s-b-S-B-rho-rhow-g-";
end

% Note: GF can not be calculated without knowing both the geometrical variables (s,b,S,B) returned by
% DefineGeometry.m and the densities (rho, rhow) returned by DefineDensities.m

% It seems that GF does not need to be defined ahead of the call to DefineGeometryAndDensities
% if ~isempty(F.GF)
% 
%     if ~isequal(numel(F.GF.node),MUA.Nnodes)
%         error('GetGeometryAndDensities: numel(F.GF.node) ~= MUA.Nnodes')
%     end
% end
F.GF.node=[] ; % Make sure this is undefined ahead of geometry definition (June 2025)

F.x=MUA.coordinates(:,1) ;  F.y=MUA.coordinates(:,2) ; 


if isfile("DefineGeometryAndDensities.m")
    
    [UserVar,sTemp,bTemp,STemp,BTemp,rhoTemp,rhowTemp,gTemp]=DefineGeometryAndDensities(UserVar,CtrlVar,MUA,F,FieldsToBeDefined);
    
    if contains(FieldsToBeDefined,'rho')
        [F.rho,F.rhow,F.g]=TestDensityInputValues(CtrlVar,MUA,rhoTemp,rhowTemp,gTemp);
        F.rho=double(F.rho) ; F.rhow=double(F.rhow) ; F.g=double(F.g) ; 
    end
    
    F.alpha=CtrlVar.alpha ;
    
else
    
    % (12 Dec 2026) neither DefineGeometryAndDensities.m in the run folder nor DefineGeometry.m (the older interface): say so, rather
    % than leaving nargin to fail with the misleading MATLAB message "Not a valid MATLAB file"
    if exist("DefineGeometry","file")~=2
        fprintf("-------------  The input-file DefineGeometryAndDensities.m was not found in the working directory (%s).\n",pwd)
        fprintf("-------------  This input-file is required (or, with the older interface, DefineGeometry.m and DefineDensities.m).\n")
        fprintf("-------------  Note: DefineGeometryAndDensities.m must be in the run folder; a version elsewhere on the path is not used.\n")
        error("Ua2D:InputFileNotFound","Required input file DefineGeometryAndDensities.m not found in the working directory (%s).",pwd)
    end
    
    nArgs=nargin('DefineGeometry');
    
    switch nArgs
        case 5
            [UserVar,sTemp,bTemp,STemp,BTemp,F.alpha]=DefineGeometry(UserVar,CtrlVar,MUA,CtrlVar.time,FieldsToBeDefined);
        case 6
            [UserVar,sTemp,bTemp,STemp,BTemp,F.alpha]=DefineGeometry(UserVar,CtrlVar,MUA,CtrlVar.time,FieldsToBeDefined,F);
        otherwise
            error('DefineGeometry must have either 5 or 6 inputs arguments.')
    end
    
    
    [UserVar,F]=GetDensities(UserVar,CtrlVar,MUA,F);
    
end

% some error checks
errorStruct.identifier = 'GetGeometry:NaNinInput';

if contains(FieldsToBeDefined,'s')
    
    if any(isnan(sTemp))
        errorStruct.message = 's returned by DefineGeometry  contains nan.';
        error(errorStruct)
    end
    
    if ~isfinite(sTemp)
        errorStruct.message = 's returned by DefineGeometry  not a finite number.';
        error(errorStruct)
    end
    
    if isempty(sTemp)
        errorStruct.message = 's returned by DefineGeometry is empty.';
        error(errorStruct)
    end
    
    F.s=double(sTemp);
    if isscalar(F.s) ; F.s=F.s+zeros(MUA.Nnodes,1) ; end
end

if contains(FieldsToBeDefined,'b')
    if any(isnan(bTemp))
        errorStruct.message = 'nan in b';
        error(errorStruct)
    end
    
    if ~isfinite(bTemp)
        errorStruct.message = 'b returned by DefineGeometry  not a finite number.';
        error(errorStruct)
    end
    
    if isempty(bTemp)
        errorStruct.message = 'b returned by DefineGeometry is empty.';
        error(errorStruct)
    end
    
    
    F.b=double(bTemp);
    if isscalar(F.b) ; F.b=F.b+zeros(MUA.Nnodes,1) ; end
end

if contains(FieldsToBeDefined,'S')
    if any(isnan(STemp))
        errorStruct.message = 'nan in S';
        error(errorStruct)
    end
    
    
    if ~isfinite(STemp)
        errorStruct.message = 'S returned by DefineGeometry  not a finite number.';
        error(errorStruct)
    end
    
    if isempty(STemp)
        errorStruct.message = 'S returned by DefineGeometry is empty.';
        error(errorStruct)
    end
    
    
    F.S=double(STemp);
    if isscalar(F.S) ; F.S=F.S+zeros(MUA.Nnodes,1) ; end
end

if contains(FieldsToBeDefined,'B')
    
    if any(isnan(BTemp))
        errorStruct.message = 'nan in B';
        error(errorStruct)
    end
    
    
    if ~isfinite(BTemp)
        errorStruct.message = 'B returned by DefineGeometry  not a finite number.';
        error(errorStruct)
    end
    
    if isempty(BTemp)
        errorStruct.message = 'B returned by DefineGeometry is empty.';
        error(errorStruct)
    end
    
    F.B=double(BTemp);
    if isscalar(F.B) ; F.B=F.B+zeros(MUA.Nnodes,1) ; end
end






if contains(FieldsToBeDefined,'s')|| contains(FieldsToBeDefined,'b')
    F.h=F.s-F.b;
end


% Generally the min ice-thickness constraint should be enforced using the active set
% method. However, when the user defines s and b it seems reasonable to expect that
% initial user-defined ice distribution to be consistent with user-defined min ice
% thickness.
%

if contains(FieldsToBeDefined,'s')|| contains(FieldsToBeDefined,'b')
    CtrlVar.ResetThicknessToMinThickness=1;
end



switch CtrlVar.Calculate.Geometry

    case "bs-FROM-hBS"

        % This is when we think of the ice thickness, h, being the key geometrical variable which value we want to conserve.
        % We here think of h, B and S as the independent geometrical variables.
        [F.b,F.s,F.h,F.GF]=Calc_bs_From_hBS(CtrlVar,MUA,F.h,F.S,F.B,F.rho,F.rhow);

    case "bh-FROM-sBS"

        %% calculate b and h from s, B and S. This is used, for example, in a B inversion
        % where s, B and S are the independent geometrical variables.
        %  CtrlVar.MapOldToNew.Test=true;
        [F.b,F.h,F.GF]=Calc_bh_From_sBS(CtrlVar,MUA,F.s,F.B,F.S,F.rho,F.rhow) ;

        % G=F.GF.node;  Res=F.b - G.*F.B - (1-G).*(F.rho.*F.s-F.rhow.*F.S)./(F.rho-F.rhow) ;
        % UaPlots(CtrlVar,MUA,F,Res,FigureTitle="Res")
        % title("$b-\mathcal{G} B - (1-\mathcal{G}) ( \rho s -\rho_w S)/(\rho-\rho_w)$",Interpreter="latex")
        % subtitle("")
        % CM=cmocean('balanced',25,'pivot',0) ; colormap(CM);
        %
        % UaPlots(CtrlVar,MUA,F,F.h,FigureTitle="-h-") ;
        % CM=cmocean('balanced',25,'pivot',0) ; colormap(CM);
        % title("Thickness distribution ($h$)",Interpreter="latex") ; subtitle("")

    otherwise

        error('which case')

end

if contains(FieldsToBeDefined,"-S-") && contains(FieldsToBeDefined,"-s-")
    if any((F.s-F.S)<CtrlVar.ThickMin)

        warning("Calc_bh_From_sBS:s_less_than_S","Based on user input, there are locations were (s - S) < CtrlVar.ThickMin \n")
        fprintf("Here it s>S will be enforced. However, a better approach is to make sure that the input fields  do not violate this condition to begin with. \n")
        fprintf("Consider modifying the inputs accordingly. \n")
        ind=(F.s-F.S)< CtrlVar.ThickMin;
        F.s(ind)=F.S(ind)+CtrlVar.ThickMin;

    end
end



end