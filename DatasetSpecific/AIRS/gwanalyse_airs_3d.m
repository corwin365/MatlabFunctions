function [ST,Airs,Error,ErrorInfo] = gwanalyse_airs_3d(Airs,varargin)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%generalised function to ST AIRS data prepared by prep_airs_3d
%
%Corwin Wright, c.wright@bath.ac.uk, 10/AUG/2019
%extensively modified 07/JUL/2020 to add "2D+1" option, using phase differences to compute Lz
%modified 02/JUN/2023 to add Peter Berthelemy's WaveMask generator
%modified 04/DEC/2026 [Claude] k, l from the AT and XT azimuths at each point (was one centre-line azimuth)
%
%IMPORTANT: this routine does not allow most of the optional flags of
%nph_ndst (e.g. Scales, Full Mode) - only the NUMBER of scales and c can be
%controlled. To use the more advanced features, use the NDST routine
%directly.
%
%ASSUMES DATA ARE ALREADY REGULARLY SPACED
%
%
%REQUIRES the following external functions:
% nph_ndst
% nph_finddomfreqs (for 2D+1)
% nph_ndst_dev     (for 2D+1)
% nph_2dst_plus1   (for 2D+1)
%
%INCLUDES the following functions written by others:
% Neil Hindley: nph_haversine,scale_height (n.hindley@bath.ac.uk)
% Peter Berthelemy: bettermask (pb948@bath.ac.uk)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% USAGE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%%%%%%%%%%%
%outputs:
%%%%%%%%%%%
%
%  ST:  STed AIRS data, provided no critical errors hit. Empty struct otherwise.
%  Airs: input AIRS data with small modifications (e.g. same height range as ST output)
%
%  Error: error state; 0: no error; 1: critical error; 2: minor error
%  ErrorInfo: critical error details 
%
%%%%%%%%%%%
%inputs:
%%%%%%%%%%%
%
 %required
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
%
%    VarName (type)   description
%    -----------------------------------------------------------------------------
%    Airs    (struct) Airs data, usually as output from prep_airs_3d
%
%
 %optional (all case-insensitive)
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%    VarName         (type,           default)  description
%    -----------------------------------------------------------------------------
%    NScales         (numeric,           1000)  number of frequency scales to use
%    ZRange          (array,          [20,60])  height range of data to use
%    HeightScaling   (logical,           true)  scale data for height before ST (undone afterwards)
%    Spacing         (array,    [NaN,NaN,NaN])  element spacing computed externally
%    c               (array, [0.25,0.25,0.25])  s-transform c parameter
%    MinWaveLength   (array,          [0,0,0])  minimum output wavelength
%    MaxWaveLength   (array,   [1,1,1].*99e99)  maximum output wavelength
%    NotAirsData     (logical,          false)  overrides some of the sanity checks on AIRS data formatting
%    TwoDPlusOne     (logical,          false)  *ADDITIONALLY* compute vertical wavelengths with 2D+1 method
%    NoThreeDST      (logical,          false)  *DO NOT* compute the 3DST
%
%    WaveMask        (logical,           true)  compute a binary mask (1 = wave present, 0 = no wave) using Peter Berthelemy's method (paper in prep). 
%     This has the following tunable parameters:
%       WMVars       (cell,         {'k','l'})  variables used to compute WaveMask (all vars used in 2D planes only)
%       WMDerivs     (numeric,          [1,2])  orders of derivatives used in WaveMask on first pass
%       WMsumCutoff  (numeric,          0.375)  cutoff derivative-sum for WaveMask on first pass, per variable and derivative-order used.
%       WMsizeCutoff (numeric,            150)  number of points needed in each connected region for WaveMask in second pass
%       WMSmoothSize (numeric,        [5,5,1])  smoothing size used in third pass for WaveMask
%       WMblurCutoff (numeric,            0.3)  minimum value after smoothing in third pass of WaveMask



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%set default outputs
ST = struct();
Error = 0;
ErrorInfo = '';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% input parsing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%this function is written for AIRS data, but can be used for non-AIRS data
%in this case, some sanity checks below need to be overridden
%result: Status = 0 to apply the checks, otherwise do not
Status = find(strcmp(varargin,'NotAirsData') ~= 0);
if numel(Status) ~= 0; Status = varargin{Status+1}; else Status = 0; end



%create input parser
%%%%%%%%%%%%%%%%%%%%%%%
p = inputParser;


%inputs - required
%%%%%%%%%%%%%%%%%%%
addRequired(p,'Airs',  @isstruct);


%inputs - fully optional
%%%%%%%%%%%%%%%%%%%%%%%%%

%NScales must be a positive integer
CheckNScales = @(x) validateattributes(x,{'numeric'},{'nonnegative','integer'});  
addParameter(p,'NScales',1000,CheckNScales);  %assume 1000 scales unless specified  

%ZRange must be an array with two positive values between 0 and 90
if Status == 0; CheckZRange = @(x) validateattributes(x,{'numeric'},{'size',[1,2],'>=',   0,'<=', 90});
else            CheckZRange = @(x) validateattributes(x,{'numeric'},{'size',[1,2],'>=',-Inf,'<=',Inf});
end
addParameter(p,'ZRange',[20,60],CheckZRange);  %assumes only the 3km regular step range

%Spacing and c must be arrays with three positive values 
CheckSpacing = @(x) validateattributes(x,{'numeric'},{'size',[1,3],'positive'});
addParameter(p,'Spacing',[NaN,NaN,NaN],CheckSpacing);  %assumes we want data regularly spaced
addParameter(p,'c',[0.25,0.25,0.25],CheckSpacing);  %default values

%HeightScaling is logical
addParameter(p,'HeightScaling',true,@islogical);  %assumes we want to scale the data with height for STing (put back afterwards)

%NotAirsData is logical
addParameter(p,'NotAirsData',false,@islogical);  %assumes we are feeding the routine AIRS data

%TwoDPlusOne is logical, and its settings are a struct (which should be blank if not set)
addParameter(p,        'TwoDPlusOne',  false,@islogical); 
addParameter(p,'TwoDPlusOneSettings',struct(),@isstruct); 

%3DST on or off?
addParameter(p,'NoThreeDST',false,@islogical); 

%MaxWaveLength must be an positive real number
CheckLambda = @(x) validateattributes(x,{'numeric'},{'>=',0});
addParameter(p,'MaxWaveLength',[1,1,1].*99e99,CheckLambda);  %crazy-large default

%MinWaveLength must be an positive real number
addParameter(p,'MinWaveLength',[1,1,1].*0,CheckLambda);  %zero default



%WaveMask is logical, but has six tunable parameters we want to expose as options
%NOTE: most of these values have been found through tuning on selected cases.
addParameter(p,'WaveMask',true,@islogical);  %assumes we want to calculate the binary wave mask
CheckWMParams = @(x) validateattributes(x,{'numeric'},{'>=',0});
addParameter(p,      'WMVars', {'k','l'},       @iscell);
addParameter(p,    'WMDerivs',     [1,2],    @isinteger);
addParameter(p, 'WMsumCutoff',     0.375, CheckWMParams);
addParameter(p,'WMsizeCutoff',       150, CheckWMParams);
addParameter(p,'WMblurCutoff',       0.3, CheckWMParams);
addParameter(p,'WMSmoothSize',   [5,5,1], CheckWMParams);


%parse the inputs, and tidy up
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%ok, do the parsing!
parse(p,Airs,varargin{:});

%pull out the contents into struct "Inputs", used throughout rest of routine
Input = p.Results;

%if we want NEITHER the 3DST NOR the 2D+1 ST, then there's not muich point proceeding
if Input.TwoDPlusOne ~= 1 && Input.NoThreeDST == 1;
  Error = 1;
  ErrorInfo = 'Both 3DST and 2D+1 ST disabled, quitting';
  return
end

%tidy up
clearvars -except Input ST Airs Error ErrorInfo TwoDSettings
clear CheckNScales CheckZRange CheckSpacing CheckLambda CheckWMParams



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% reduce to desired height range
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

InZRange = find(Airs.ret_z >= Input.ZRange(1) ...
              & Airs.ret_z <= Input.ZRange(2));

            
%if we're using the 2D+1 method, we'l need some extra levels for phase fitting   
%retain these in a separate array - they'll be thrown away after use
if Input.TwoDPlusOne; 
  if min(InZRange) > 1;
    Extra.Bottom.ret_z    = squeeze(Airs.ret_z(       min(InZRange)-1));
    Extra.Bottom.Tp       = squeeze(Airs.Tp(      :,:,min(InZRange)-1));
    Extra.Bottom.BG       = squeeze(Airs.BG(      :,:,min(InZRange)-1));
    Extra.Bottom.ret_temp = squeeze(Airs.ret_temp(:,:,min(InZRange)-1));
  else
    Extra.Bottom.ret_z = [];
  end
  if max(InZRange) < numel(Airs.ret_z);    
    Extra.Top.ret_z    = squeeze(Airs.ret_z(       min(InZRange)+1));
    Extra.Top.Tp       = squeeze(Airs.Tp(      :,:,min(InZRange)+1));
    Extra.Top.BG       = squeeze(Airs.BG(      :,:,min(InZRange)+1));
    Extra.Top.ret_temp = squeeze(Airs.ret_temp(:,:,min(InZRange)+1));
  else
    Extra.Top.ret_z = [];
  end
end

%Safely stockpiled. Ok, trim down the variables for normal use
Airs.ret_z    = Airs.ret_z(       InZRange);
Airs.Tp       = Airs.Tp(      :,:,InZRange);
Airs.BG       = Airs.BG(      :,:,InZRange);
Airs.ret_temp = Airs.ret_temp(:,:,InZRange);

clear InZRange



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% calculate point spacing, and check it's regular
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if isnan(sum(Input.Spacing))
  
  %compute and check XT spacing
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
  Loc1 = [Airs.l1_lat(:,1),Airs.l1_lon(:,1)];
  Loc2 = circshift(Loc1,1,1); Loc2(1,:) = NaN;
  dXT = nph_haversine(Loc1,Loc2);  
  dXT = nanmean(dXT(:));
  
  PointSpacing(1) = nanmean(dXT(:));
  
  %compute and check AT spacing
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
  Loc1 = [Airs.l1_lat(1,:);Airs.l1_lon(1,:)]';
  Loc2 = circshift(Loc1,1,1); Loc2(1,:) = NaN;
  dAT = nph_haversine(Loc1,Loc2);  
  PointSpacing(2) = nanmean(dAT(:));
  
  %compute and check Z spacing
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
  dZ = diff(Airs.ret_z);
  PointSpacing(3) = nanmean(dZ(:));
  
  clear dAT dXT dZ Loc1 Loc2 Wiggle

else
  PointSpacing = Input.Spacing;
end





%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% do ST
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%only do if we want 3DST output
if Input.NoThreeDST ~= 1;

  %scale in height, to compensate for wave amplitude growth
  if Input.HeightScaling;
    %find scale height at reference level

    NormHeight = 42; %shouldn't matter at all as the caling is uniform, so let's leave this hardcoded for once
    H = scale_height(NormHeight);
  
    %and hence compute correction factor for each height
    CFac = exp(-(Airs.ret_z-NormHeight) ./ (2*H));  
  
    %repmat out to full size of data
    sz = size(Airs.Tp);
    CFac = repmat(permute(CFac,[2,3,1]),sz(1),sz(2),1);

    %apply it to the TPrime data
    Airs.Tp = Airs.Tp .* CFac;

    clear NormHeight H sz
  end

  %do the 3DST

  ST = nph_ndst(Airs.Tp,                                ...
                Input.NScales,                          ...
                PointSpacing,                           ...
                Input.c,                                ...
                'maxwavelengths', Input.MaxWaveLength , ...
                'minwavelengths', Input.MinWaveLength);

  if Input.HeightScaling;
    Airs.Tp = Airs.Tp ./ CFac;
    ST.A    = ST.A    ./ CFac;
    ST.HA   = ST.HA   ./ CFac;
    ST.R    = ST.R    ./ CFac;
    ST.HR   = ST.HR   ./ CFac;
    ST.IN_scaled = ST.IN;
    ST.IN   = ST.IN   ./ CFac;
  
    clear CFac
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%if requested, also use the 2D+1 method to compute vertical wavelength
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if  Input.TwoDPlusOne;    
  
  
  %do operation
  NewFields = nph_2dst_plus1(Airs.Tp,Input.NScales,PointSpacing,Input.c, ...
                             'minwavelengths',Input.MinWaveLength, ...
                             'maxwavelengths',Input.MaxWaveLength);
  clear Spacing

  %if we don't have an IN field to refer to, create it
  if ~isfield(ST,'IN'); ST.IN = NewFields.IN; end

  %tidy up unwanted variables
  NewFields = rmfield(NewFields,{'type','IN','scales','point_spacing','c','freqs'});

  %add ST output fields to the main ST array
  Fields = fieldnames(NewFields);
  for iF=1:1:numel(Fields);
    ST.([Fields{iF},'_2dp1']) = NewFields.(Fields{iF});
  end; clear iF Fields NewFields


end
  


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%ok. geometry time. convert from F1, F2 (,F3)  to k, l (,m)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%get array 
% sz = size(ST.IN);

% find azimuths of the AT and XT directions CLOCKWISE from north, at each point
az_at = repmat(grid_azimuth(Airs.l1_lat(:,:,1),Airs.l1_lon(:,:,1),2),1,1,size(ST.IN,3));
az_xt = repmat(grid_azimuth(Airs.l1_lat(:,:,1),Airs.l1_lon(:,:,1),1),1,1,size(ST.IN,3));

% F2 = k sind(az_at) + l cosd(az_at) and F1 = k sind(az_xt) + l cosd(az_xt): solve for k, l
Det = sind(az_at - az_xt);
Det(abs(Det) < 1e-6) = NaN;

if Input.NoThreeDST ~= 1;
  ST.k  = (ST.F2.*cosd(az_xt) - ST.F1.*cosd(az_at))./Det;
  ST.l  = (ST.F1.*sind(az_at) - ST.F2.*sind(az_xt))./Det;
  ST.kh = quadadd(ST.k,ST.l);
  ST.m  = ST.F3;
end

%same for 2D+1, if done
if  Input.TwoDPlusOne;
  ST.k_2dp1  = (ST.F2_2dp1.*cosd(az_xt) - ST.F1_2dp1.*cosd(az_at))./Det;
  ST.l_2dp1  = (ST.F1_2dp1.*sind(az_at) - ST.F2_2dp1.*sind(az_xt))./Det;
  ST.kh_2dp1 = quadadd(ST.k_2dp1,ST.l_2dp1);
  ST.m_2dp1  = ST.F3_2dp1;
end


clear az_at az_xt Det


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% compute binary mask of whether we think a wave is present
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if Input.WaveMask

  
  %if the 3DST calculation is disabled, we won't have the fields we need to compute the mask
  %if so, copy the fields over that we need and use these instead
  if ~isfield(ST,'A')
    Fields = fieldnames(ST);
    Working = struct();
    for iF=1:1:numel(Fields)
      Fin  = Fields{iF};
      Fout = strrep(Fin,'_2dp1','');
      Working.(Fout) = ST.(Fin);
    end
  else  Working = ST;
  end
 
  %compute the mask
  ST.WaveMask = bettermask(Working, Input.WMsumCutoff,  ...
                                    Input.WMsizeCutoff, ...
                                    Input.WMblurCutoff, ...
                                    Input.WMVars,       ...
                                    Input.WMSmoothSize, ...
                                    Input.WMDerivs      );
  clear Working
  
end

%done!
return
















%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% nph_haversine
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [km] = nph_haversine(loc1,loc2)

loc1 = deg2rad(loc1); loc2 = deg2rad(loc2);

R = 6371;                                 % Earth's radius in km
delta_lat = loc2(:,1) - loc1(:,1);        % difference in latitude
delta_lon = loc2(:,2) - loc1(:,2);        % difference in longitude
a = sin(delta_lat./2).^2 + cos(loc1(:,1)) .* cos(loc2(:,1)) .* ...
    sin(delta_lon./2).^2;
c = 2 .* atan2(sqrt(a), sqrt(1-a));
km = R .* c;

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% scale_height
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function H = scale_height(alt)

% define pressure "base" levels:

p0 = 1013.25; % (hPa) (sea level)
p1 = 226.3210; 
p2 = 54.7489;
p3 = 8.6802;
p4 = 1.1091;
p5 = 0.6694;
p6 = 0.0396;

% and their corresponding altitude levels (km)

z0 = 0;
z1 = 11;
z2 = 20;
z3 = 32;
z4 = 47;
z5 = 51;
z6 = 71;

% now calculate scale heights...

H0 = - (z1-z0) / (ln(p1/p0));
H1 = - (z2-z1) / (ln(p2/p1));
H2 = - (z3-z2) / (ln(p3/p2));
H3 = - (z4-z3) / (ln(p4/p3));
H4 = - (z5-z4) / (ln(p5/p4));
H5 = - (z6-z5) / (ln(p6/p5));

H6 = H5;



if alt <= z1, H = H0; end
if alt > z1 && alt <= z2, H = H1; end
if alt > z2 && alt <= z3, H = H2; end
if alt > z3 && alt <= z4, H = H3; end
if alt > z4 && alt <= z5, H = H4; end
if alt > z5 && alt <= z6, H = H5; end
if alt > z6, H = H6; end

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ln
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Out = ln(In)

Out = log(In);

return



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% quadadd
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [c] = quadadd(a,b)
%Pythagorian addition of the two terms

c = sqrt(a.^2 + b.^2);
return



function Az = grid_azimuth(Lat,Lon,Dim)
%azimuth of a grid direction at each point, deg clockwise from north: bearings at the point
%to the next and from the previous point, summed as vectors weighted by step length

if Dim == 1; Lat = Lat.'; Lon = Lon.'; end

[ArcF,AzF] = distance(Lat(:,1:end-1),Lon(:,1:end-1),Lat(:,2:end),Lon(:,2:end));
[ArcB,AzB] = distance(Lat(:,2:end),Lon(:,2:end),Lat(:,1:end-1),Lon(:,1:end-1));

E = zeros(size(Lat));             N = zeros(size(Lat));
E(:,1:end-1) = ArcF.*sind(AzF);   N(:,1:end-1) = ArcF.*cosd(AzF);
E(:,2:end)   = E(:,2:end) - ArcB.*sind(AzB);
N(:,2:end)   = N(:,2:end) - ArcB.*cosd(AzB);
Az = atan2d(E,N);

if Dim == 1; Az = Az.'; end
return




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Peter Berthelemy's masking code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function Mask = bettermask(strans, sumCutoff, sizeCutoff, blurCutoff,Vars,SmoothSize,Derivs,Use2D)
%{
Creates a mask given an S-transform and a cutoff
Generally works by normalising the variables to between -1 and 1
Then takes the absolute difference between consecutive points
Sum these together for each variable (plus the second differential of each)
Anything less than the given cutoff is assumed to be a wave
Anything above the cutoff is noise

Then removes any small waves (this is slow feel free to comment out)
Does some smoothing and image wrangling then the mask is complete
%
%written by Peter Berthelemy, May 2023
%reformatted by Corwin Wright, June 2023 - no change to fundamental logic, but large syntactic changes and some generalisation
%}

%create an array we will use to sum all of the tests applied
Sigma = zeros(size(strans.A));

%now, for each variable used in the test...
for iVar=1:1:numel(Vars)

  %extract the variable from the input S-Transform structure and normalise it into the range -1 to 1
  V = strans.(Vars{iVar});
  V = ((V-min(V(:)))./range(V(:))) .*2 -1;

  %compute the absolute value of the chosen derivatives in each direction, and add this to the Sigma array
  for iDiff=Derivs
    for iDir=1:1:2; %AT and XT directions. Z direction not used. 
      if     iDir == 1; x = size(V,1)-iDiff; y = size(V,2);
      elseif iDir == 2; x = size(V,1);       y = size(V,2)-iDiff;
      end     
      Sigma(1:x,1:y,:) = Sigma(1:x,1:y,:) + abs(diff(V,iDiff,iDir));
    end
  end

end; clear iVar V iDiff iDir x y strans

%now, apply the cutoff to produce a binary mask
Mask = zeros(size(Sigma));
Mask(Sigma <= sumCutoff.*numel(Derivs).*numel(Vars)) = 1;
clear sumCutoff

%this mask is jumpy, which waves usually aren't. 
%to resolve this, first discard small unconnected regions at each height individually 
%(3D here is extremely computationally expensive and would give similar results)
Mask2 = zeros(size(Mask));
for iZ=1:1:size(Mask,3)
  pp = regionprops(logical(Mask(:,:,iZ)), 'area', 'PixelIdxList'); stats = pp([pp.Area] > sizeCutoff);
  M3 = Mask2(:,:,iZ); M3(vertcat(stats.PixelIdxList)) = 1; Mask2(:,:,iZ) = M3;
end; 
Mask = Mask2;
clear Mask2 iZ pp stats M3 sizeCutoff

%finally, apply some smoothing to the end product and then filter the final product one last time
Mask = smoothn(Mask,SmoothSize);
Mask(Mask > blurCutoff) = 1; Mask(Mask~=1) = 0;
Mask = imclose(Mask, strel("disk",2)); Mask = imfill(Mask, 'holes');

