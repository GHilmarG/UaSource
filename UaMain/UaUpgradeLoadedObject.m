function Obj=UaUpgradeLoadedObject(Saved,Default)

%% Brings an object saved by an older version of Ua up to date with the current class definition
%
%   Obj=UaUpgradeLoadedObject(Saved,Default)
%
% Called from the loadobj methods of the classes saved in restart files (eg BoundaryConditions, UaLagrangeVariables, Measurements,
% PriorProbabilityDistribution, InversionValues, UaFields):
%
%   methods (Static)
%       function obj=loadobj(s)
%           obj=UaUpgradeLoadedObject(s,BoundaryConditions) ;
%       end
%   end
%
% Saved is what MATLAB passes to loadobj, and Default a new object of the class (with the default values of the current version).
%
%   - If Saved is a structure (MATLAB passes the saved values as a structure when they cannot be assigned to the current class, eg
%     because a property has since been removed or renamed), a new object is created, the fields that are still properties are
%     copied, and fields that no longer are properties are dropped.
%   - Properties added since the object was saved keep their default values (MATLAB does this when Saved is an object).
%   - Structure-valued properties (eg PriorProbabilityDistribution.Regularize): fields added since are missing in the saved
%     structure, as the saved structure replaces the default as a whole. They are added, recursively, with their default values.
%
% New fields therefore need no code here; only changes of meaning (eg a property now holding different units, or a renamed
% property whose values should be carried over) need explicit conversions, in the loadobj of the class.
%
% Tested by UaTestSuite\Compatibility\TestLoadOlderObjects.m.
%
% (12 Dec 2026) First version.
%
%%

if isstruct(Saved)
    Obj=Default ;
    for f=string(fieldnames(Saved))'
        if isprop(Obj,f)
            Obj.(f)=Saved.(f) ;
        end
    end
else
    Obj=Saved ;
end

% fields added to structure-valued properties since the object was saved
for P=string(properties(Default))'
    D=Default.(P) ;
    if isstruct(D) && isscalar(D) && isstruct(Obj.(P)) && isscalar(Obj.(P))
        Obj.(P)=FillMissingFields(Obj.(P),D) ;
    end
end

end


function S=FillMissingFields(S,D)
% adds the fields of D that S does not have, with the values in D; recursively for fields that are scalar structures in both
for f=string(fieldnames(D))'
    if ~isfield(S,f)
        S.(f)=D.(f) ;
    elseif isstruct(S.(f)) && isscalar(S.(f)) && isstruct(D.(f)) && isscalar(D.(f))
        S.(f)=FillMissingFields(S.(f),D.(f)) ;
    end
end
end
