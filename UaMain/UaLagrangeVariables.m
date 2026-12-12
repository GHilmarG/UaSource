classdef UaLagrangeVariables
    
    properties
        
        ubvb=[];
        udvd=[];
        h=[];
        dth=NaN;   % (9 Oct 2026) time step for which the multipliers of the thickness constraints (h) were calculated.
                   % These multipliers scale with the time step and are rescaled when used for a different time step.
    end
    

    methods (Static)

        function obj=loadobj(s)
            % (12 Dec 2026) Objects saved by older versions of Ua: properties removed since are dropped, fields added since to
            % structure-valued properties are added with their default values (see UaUpgradeLoadedObject.m)
            obj=UaUpgradeLoadedObject(s,UaLagrangeVariables) ;
        end

    end

end
