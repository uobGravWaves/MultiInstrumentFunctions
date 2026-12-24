function TempPW = pw_saved_waves(Lat,Lon,Alt,Time,Inst,PWPath,MLSHeight)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%planetary waves ("Hindley23") at each point, from the saved fits made by
%atmosgw.curate save_planetary_waves: <PWPath>/yyyy/<Inst>_PWfits_yyyydddd.nc
%used by get_limbsounders() with GetHindleyPWs
%
%the fit coefficients (mean, and cosine and sine of zonal waves 1-9, on a grid of
%fit time x latitude x height) are interpolated linearly in time, latitude and
%height to each point, as curate's evaluate_waves; a point is NaN if any grid
%corner with a nonzero weight is NaN, or if it lies outside the grid
%
%inputs:
%  Lat, Lon, Alt, Time - [profiles x levels], degrees, km, Matlab time
%  Inst                - 'GNSS', 'HIRDLS', 'MLS' or 'SABER'
%  PWPath              - folder holding the yearly folders of fits
%  MLSHeight           - MLS only: must match the heights the fits were made on
%outputs:
%  TempPW - [profiles x levels x 9] in K: waves 1-9, the last including the mean
%
%Corwin Wright, c.wright@bath.ac.uk, and Claude, 2026/12/15
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

NWaves = 9;
Sz     = size(Lat);
TempPW = NaN([Sz,NWaves]);
Ok     = find(isfinite(Lat) & isfinite(Lon) & isfinite(Alt) & isfinite(Time));
if isempty(Ok); return; end

%% read the fits: each day's data also need the next day's first fit
Days    = floor(min(Time(Ok))):1:floor(max(Time(Ok)))+1;
Coef    = [];
FitTime = [];
for iDay=1:1:numel(Days)
  Year      = str2double(datestr(Days(iDay),'yyyy'));
  DayOfYear = Days(iDay) - datenum(Year,1,0);
  File = fullfile(PWPath,sprintf('%04d',Year),sprintf('%s_PWfits_%04dd%03d.nc',Inst,Year,DayOfYear));
  if ~exist(File,'file')
    error('get_limbsounders:NoPWFits',['No saved planetary-wave fits %s (a day''s data also need the next ', ...
          'day''s): make them with atmosgw.curate save_planetary_waves'],File);
  end

  %the fits must be the default curate settings these coefficients assume
  if ncreadatt(File,'/','fit_version') ~= 1 || ncreadatt(File,'/','interval_hours') ~= 24 ...
     || ~isequal(reshape(double(ncreadatt(File,'/','fwhm')),1,[]),[4,2,1])
    error('get_limbsounders:PWFitSettings','%s was not made with the default fit settings',File);
  end
  if strcmp(Inst,'MLS') && ~strcmp(ncreadatt(File,'/','mls_height'),MLSHeight)
    error('get_limbsounders:PWFitSettings','%s was fitted on MLS heights ''%s'', not MLSHeight ''%s''', ...
          File,ncreadatt(File,'/','mls_height'),MLSHeight);
  end

  %file order (time,latitude,height,wave) is read reversed: put back to [time x lat x height x coefficient]
  Cosine = permute(double(ncread(File,'cosine')),[4,3,2,1]);
  Sine   = permute(double(ncread(File,'sine'  )),[4,3,2,1]);
  Mean   = permute(double(ncread(File,'mean'  )),[3,2,1]);
  Coef   = cat(1,Coef,cat(4,Cosine,Sine,Mean));
  FitTime = [FitTime;datenum(1970,1,1) + double(ncread(File,'time'))./86400];
  if iDay == 1
    LatGrid    = double(ncread(File,'latitude'));
    HeightGrid = double(ncread(File,'height'));
  end
end
clear iDay Year DayOfYear File Cosine Sine Mean
[NTime,NLat,NHeight,NCoef] = size(Coef);

%% interpolate to the points, in blocks (memory)
Flat  = NaN(numel(Lat),NWaves);
Block = 500000;
for iStart=1:Block:numel(Ok)
  Pts = Ok(iStart:min(iStart+Block-1,numel(Ok)));

  %fractional 0-based positions on the grid, NaN outside it
  When = (Time(Pts) - FitTime(1))./(FitTime(2) - FitTime(1));
  When(When < 0 | When > NTime-1) = NaN;
  Row  = interp1(LatGrid,   (0:NLat-1)',   Lat(Pts));
  Col  = interp1(HeightGrid,(0:NHeight-1)',Alt(Pts));
  Good = find(isfinite(When) & isfinite(Row) & isfinite(Col));
  When = When(Good); Row = Row(Good); Col = Col(Good);

  %lower corner (the last cell for points on the upper edge) and the fraction past it
  T0 = min(floor(When),NTime-2);   TU = When - T0;
  L0 = min(floor(Row), NLat-2);    LU = Row  - L0;
  H0 = min(floor(Col), NHeight-2); HU = Col  - H0;

  %weighted sum over the 8 corners; corners with zero weight are left out
  Value = zeros(numel(Good),NCoef);
  for dT=0:1:1
    for dL=0:1:1
      for dH=0:1:1
        Weight = (dT.*TU + (1-dT).*(1-TU)) .* (dL.*LU + (1-dL).*(1-LU)) .* (dH.*HU + (1-dH).*(1-HU));
        Use    = find(Weight > 0);
        Index  = sub2ind([NTime,NLat,NHeight],T0(Use)+1+dT,L0(Use)+1+dL,H0(Use)+1+dH);
        Corner = Coef(Index + (0:1:NCoef-1).*(NTime*NLat*NHeight));
        Value(Use,:) = Value(Use,:) + Weight(Use).*Corner;
      end
    end
  end

  %waves at each point's longitude; the mean goes in the last wave
  Angle = deg2rad(Lon(Pts(Good))).*(1:1:NWaves);
  Waves = Value(:,1:NWaves).*cos(Angle) + Value(:,NWaves+1:2*NWaves).*sin(Angle);
  Waves(:,end) = Waves(:,end) + Value(:,end);
  Flat(Pts(Good),:) = Waves;
end
clear iStart Pts When Row Col Good T0 TU L0 LU H0 HU Value Weight Use Index Corner Angle Waves

TempPW = reshape(Flat,[Sz,NWaves]);

end
