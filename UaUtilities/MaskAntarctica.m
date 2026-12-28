
function [ID,Info]=MaskAntarctica(xloc,yloc,filename,options)

%% For each location over Antarctica, returns the mask value of the nearest grid cell:
%
%   0 = ocean                            (for Source="Greene": no ice, ie ocean or ice-free land)
%   1 = ice-free land                    (BedMachine)
%   2 = grounded                         (BedMachine)
%   3 = floating ice                     (BedMachine)
%   4 = Lake Vostok                      (BedMachine)
%   5 = ice, grounded or floating        (Greene)
%
% For both masks, ID>1 is therefore true where there is ice, and false where there is none.
%
% xloc and yloc are polar stereographic coordinates (EPSG:3031) in metres. They can be scalars, vectors or matrices, and ID has the
% same size. NaN is returned for NaN locations, and 0 for locations outside of the grid of the mask.
%
% There is no interpolation used, therefore the returned values are always the integer values of the mask.
%
% Masks (option Source):
%
%   "BedMachine" : the mask of BedMachine Antarctica (the default). The calving front is not that of a particular year, and in the
%                  Pine Island area it is close to that of 2015.
%
%   "Greene"     : annual ice extent, 240 m, 1997-2021 (MEaSUREs ITS_LIVE Antarctic Annual 240 m Ice Sheet Extent Masks,
%                  NSIDC-0794; Greene et al., 2022, Nature, doi:10.1038/s41586-022-05037-w). The masks are for 14 March of each
%                  year, except the first one, which is for 1 October 1997. There are none for 1998 and 1999, and for 2000 the
%                  mask of March is used. Select the year with the option Year. If several years are given, only locations with
%                  ice in all of these years are classified as ice, ie locations upstream of all the calving fronts.
%
% filename : optional, file with the mask, if it is not on the MATLAB path or has a different name.
%
% Info     : optional output with the source, the file and the dates of the masks used.
%
% Examples:
%
%   ID=MaskAntarctica(F.x,F.y);                                        % BedMachine
%   Grounded=MaskAntarctica(F.x,F.y)==2;
%
%   Ice2020=MaskAntarctica(F.x,F.y,Source="Greene",Year=2020)>1;       % upstream of the calving front of March 2020
%   IceAll=MaskAntarctica(F.x,F.y,Source="Greene",Year=2018:2021)>1;   % upstream of all the fronts of 2018 to 2021
%
%%

arguments
    xloc double
    yloc double
    filename string = strings(0)
    options.Source (1,1) string {mustBeMember(options.Source,["BedMachine","Greene"])} = "BedMachine"
    options.Year (1,:) double = 2020
end

% The last mask used of each source is kept in memory, and read again if the file or the years change.
persistent BM GM

if ~isequal(size(xloc),size(yloc))
    error("MaskAntarctica:size","xloc and yloc must have the same size.")
end

if isempty(filename) || filename==""   % (also if [] is given)
    if options.Source=="BedMachine"
        filename="NSIDC-0756_BedMachineAntarctica_19700101-20191001_V04.1.nc";
    else
        filename="NSIDC-0794_19971001-20210314_V01.0.nc";
    end
end

%% Read data, if not already in memory

switch options.Source

    case "BedMachine"

        if isempty(BM) || BM.File~=filename
            BM=ReadMask(filename,"mask",[],[]);
        end
        M=BM;

    case "Greene"

        Years=unique(options.Year);
        if isempty(GM) || GM.File~=filename || ~isequal(GM.Years,Years)
            GM=ReadMask(filename,"ice_mask",Years,5);
        end
        M=GM;

end

%% Nearest cell

ix=round((xloc-M.x(1))/M.dx)+1;
iy=round((yloc-M.y(1))/M.dy)+1;

Inside=ix>=1 & ix<=numel(M.x) & iy>=1 & iy<=numel(M.y);   % false for NaN

ID=zeros(size(xloc));
ID(Inside)=M.mask(sub2ind(size(M.mask),ix(Inside),iy(Inside)));
ID(isnan(xloc) | isnan(yloc))=NaN;

if nargout>1
    Info.Source=options.Source;
    Info.File=M.File;
    Info.Dates=M.Dates;
end

end

%%
function M=ReadMask(filename,VarName,Years,IceID)

% Reads a mask with x and y increasing, stored as uint8. For annual masks (Years not empty), the result is IceID where there is ice
% in all of the years, and 0 elsewhere.

if ~isfile(filename) && isempty(which(filename))
    error("MaskAntarctica:file","Mask file not found: %s\nAdd its folder to the MATLAB path, or give the full file name as the third input.",filename)
end

fprintf(" Reading mask from file %s \n",filename)

x=double(ncread(filename,"x"));
y=double(ncread(filename,"y"));

if isempty(Years)

    mask=uint8(ncread(filename,VarName));
    Dates=datetime.empty;

else

    t=datetime(1950,1,1)+days(double(ncread(filename,"time")));   % days since 1950-01-01
    mask=[];
    Dates=NaT(1,numel(Years));

    for k=1:numel(Years)

        I=find(year(t)==Years(k),1);   % the first mask of that year
        if isempty(I)
            error("MaskAntarctica:year","No mask for %g. Available years: %s",Years(k),strjoin(string(unique(year(t))),", "))
        end

        Ice=ncread(filename,VarName,[1 1 I],[Inf Inf 1])==1;
        if isempty(mask)
            mask=Ice;
        else
            mask=mask & Ice;
        end
        Dates(k)=t(I);

    end

    mask=uint8(IceID)*uint8(mask);

end

if x(2)<x(1)
    x=flipud(x);
    mask=flipud(mask);
end

if y(2)<y(1)
    y=flipud(y);
    mask=fliplr(mask);
end

M.File=filename;
M.Years=Years;
M.Dates=Dates;
M.x=x;
M.y=y;
M.dx=x(2)-x(1);
M.dy=y(2)-y(1);
M.mask=mask;

end
