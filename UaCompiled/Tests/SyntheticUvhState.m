function S=SyntheticUvhState(TriNodes,nx,QuadratureDegree)
% (7 Dec 2026) moved from TestUaCompiled.m into its own file, so that other test classes (eg UaMain/Tests/TestGroundingLineRetreat.m)
% can use it. UaSource/UaCompiled/Tests must be on the path.
% Small synthetic state for testing the uv and uvh assembly, on a 100 km x 50 km rectangle with nx x nx/2 cells (two triangles each):
% bed from +400 m to -800 m (grounded upstream, floating downstream), thickness from 1000 m to 200 m with a patch thinning to about
% ThickMin, a level-set field crossing the domain near x=90 km, melange fields, and velocities that are not a solution. F0 differs
% slightly from F1 (thickness, velocities, mass balance), as at a time step.
CtrlVar=Ua2D_DefaultParameters() ;
CtrlVar.TriNodes=TriNodes ;
CtrlVar.QuadratureRuleDegree=QuadratureDegree ;
CtrlVar.dt=0.01 ; CtrlVar.time=0 ; CtrlVar.CurrentRunStepNumber=1 ;
CtrlVar.Parallel.uvhAssembly.spmd.isOn=false ; CtrlVar.Parallel.uvAssembly.spmd.isOn=false ;
CtrlVar.uvhMatrixAssembly.ZeroFields=false ; CtrlVar.uvhMatrixAssembly.Ronly=false ; CtrlVar.uvhMatrixAssembly.CompiledKernel=false ;
CtrlVar.uvAssembly.ZeroFields=false ; CtrlVar.uvMatrixAssembly.Ronly=false ; CtrlVar.uvMatrixAssembly.CompiledKernel=false ;
CtrlVar.hMatrixAssembly.CompiledKernel=false ;
CtrlVar.InfoLevel=0 ; CtrlVar.InfoLevelNonLinIt=0 ; CtrlVar.doplots=0 ;
CtrlVar.MUA.DecomposeMassMatrix=false ;   % not needed for the assembly (and not possible with a 1-point quadrature rule)

L=100e3 ; W=50e3 ; ny=nx/2 ;
[X,Y]=ndgrid(linspace(0,L,nx+1),linspace(-W/2,W/2,ny+1)) ;
coordinates=[X(:) Y(:)] ;
id=reshape(1:numel(X),nx+1,ny+1) ;
n1=id(1:nx,1:ny) ; n2=id(2:nx+1,1:ny) ; n3=id(2:nx+1,2:ny+1) ; n4=id(1:nx,2:ny+1) ;
connectivity=[n1(:) n3(:) n2(:) ; n1(:) n4(:) n3(:)] ;   % node order as Ua expects
if TriNodes~=3
    evalc("[coordinates,connectivity]=ChangeElementType(coordinates,connectivity,TriNodes);") ;
end
evalc("MUA=CreateMUA(CtrlVar,connectivity,coordinates);") ;

x=MUA.coordinates(:,1) ; y=MUA.coordinates(:,2) ; n=MUA.Nnodes ; xi=x/L ; eta=y/W ;
F1=UaFields ; F1.x=x ; F1.y=y ;
F1.rho=917+zeros(n,1) ; F1.rhow=1030 ; F1.g=9.81/1000 ; F1.alpha=0 ;
F1.S=zeros(n,1) ;
F1.B=400-1200*xi+100*cos(2*pi*eta) ;
h=1000*(1-0.8*xi)+50*sin(3*pi*xi).*cos(2*pi*eta) ;
thin=min(1,2*max(0,1-((x-0.9*L).^2+(y-0.25*W).^2)/(10e3)^2)) ;    % a patch where the ice thins to about ThickMin
F1.h=h.*(1-thin)+thin.*(CtrlVar.ThickMin*(1.3+0.5*sin(5*pi*xi).^2)) ;
[F1.b,F1.s]=Calc_bs_From_hBS(CtrlVar,MUA,F1.h,F1.S,F1.B,F1.rho,F1.rhow) ;
F1.ub=50+500*xi.^2+20*sin(2*pi*eta) ; F1.vb=30*sin(pi*xi).*cos(pi*eta) ; F1.ud=zeros(n,1) ; F1.vd=zeros(n,1) ;
F1.AGlen=AGlenVersusTemp(-10)*(1+0.3*xi) ; F1.n=3+zeros(n,1) ;
F1.C=0.01*(1+0.5*sin(2*pi*xi)) ; F1.m=3+zeros(n,1) ; F1.q=1+zeros(n,1) ; F1.muk=0.5+zeros(n,1) ; F1.V0=100+zeros(n,1) ;
F1.as=0.3+zeros(n,1) ; F1.ab=-1*(F1.h<F1.rhow*(F1.S-F1.B)./F1.rho) ; F1.dasdh=zeros(n,1) ; F1.dabdh=zeros(n,1) ;
F1.LSF=0.9*L-x+5e3*sin(2*pi*eta) ;
F1.uo=0.3*F1.ub ; F1.vo=0.3*F1.vb ; F1.ua=5*F1.ub+10 ; F1.va=5*F1.vb-10 ;
F1.Co=10*F1.C ; F1.mo=3+zeros(n,1) ; F1.Ca=100*F1.C ; F1.ma=3+zeros(n,1) ;
F0=F1 ; F0.h=F1.h.*(1-0.01*cos(pi*xi)) ; F0.ub=0.98*F1.ub ; F0.vb=0.97*F1.vb ; F0.as=0.9*F1.as ;
evalc("CtrlVar=SetSmoothFloorWidths(CtrlVar,F1);") ;

S=struct("UserVar",[],"RunInfo",UaRunInfo,"CtrlVar",CtrlVar,"MUA",MUA,"F0",F0,"F1",F1,"l",UaLagrangeVariables,"BCs",BoundaryConditions()) ;
end
