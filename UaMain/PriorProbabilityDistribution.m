classdef PriorProbabilityDistribution
    
    properties
        
        
        B=[];
        Bmax=[];
        Bmin=[];
        CovB=[];
        
        h=[]; 
        
        rho=[];
        rhow=[];
        m=[];
        n=[];
        q=[];
        muk=[];
        V0=[];
        
        AGlen=[];
        CovAGlen=[]
        AGlenmax=[];
        AGlenmin=[];
        
        C=[];
        CovC=[];
        Cmax=[];
        Cmin=[];
        
        % These fields are for saving the `true' values, generally only makes sense if doing some synthetic inversion
        % experiments, in which case these fields are those used to generate the synthetic measurements. 
        TrueC=[];
        Truem=nan;
        TrueAGlen=[];
        Truen=nan; 
        Trueb=[];
        TrueB=[];
        Trueh=[];
        
        Regularize
        
        
    end
    
    methods
        
        function obj=PriorProbabilityDistribution()
            
            obj.Regularize.C.gs=[];
            obj.Regularize.C.ga=[];
            obj.Regularize.logC.gs=[];
            obj.Regularize.logC.ga=[];
            
            obj.Regularize.AGlen.gs=[];
            obj.Regularize.AGlen.ga=[];
            obj.Regularize.logAGlen.gs=[];
            obj.Regularize.logAGlen.ga=[];
            
            obj.Regularize.B.gs=[];
            obj.Regularize.B.ga=[];
        end
    end
    

    methods (Static)

        function obj=loadobj(s)
            % (12 Dec 2026) Objects saved by older versions of Ua: properties removed since are dropped, fields added since to
            % structure-valued properties are added with their default values (see UaUpgradeLoadedObject.m)
            obj=UaUpgradeLoadedObject(s,PriorProbabilityDistribution) ;
        end

    end

end
