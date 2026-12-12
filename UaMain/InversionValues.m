
classdef InversionValues
    
    properties
        
        
        m=[];
        n=[];
        q=[];
        muk=[];
        V0=[];
        C=[];
        AGlen=[];
        B=[];
        h=[] ;  % Only use this for storing variables 
        
        SearchStepSize=[];
        uAdjoint=[];
        vAdjoint=[];
        
        J=[];
        I=[];
        R=[];
        
        RAGlen=[];
        RC=[];

        RAa=[] ;
        RAs=[] ;
        RCa=[] ;
        RCs=[] ;
        
        dJdp=[];
        dJdC=[];
        dJdAGlen=[];
        dJdb=[]; 
        dJdB=[]; 
        
        dIdp=[];
        dIdC=[];
        dIdAGlen=[];
        dIdb=[]; 
        
        dRdp=[];
        dRdC=[];
        dRdAGlen=[];
        dRb=[]; 
        
        dJdpTest=[];
        dJdCTest=[];
        dJdAGlenTest=[];
        dJdbTest=[]; 
        dJdBTest=[]; 
        
        dIdpTest=[];
        dIdCTest=[];
        dIdAGlenTest=[];
        dIdbTest=[]; 
        dIdBTest=[]; 
    
        
    end
    

    methods (Static)

        function obj=loadobj(s)
            % (12 Dec 2026) Objects saved by older versions of Ua: properties removed since are dropped, fields added since to
            % structure-valued properties are added with their default values (see UaUpgradeLoadedObject.m)
            obj=UaUpgradeLoadedObject(s,InversionValues) ;
        end

    end

end
