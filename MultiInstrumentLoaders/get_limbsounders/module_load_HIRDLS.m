function [Data,FileList] = module_load_HIRDLS(Settings,InstInfo,Vars)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to prepare data from HIRDLS for get_limbsounders()
%
%Corwin Wright, c.wright@bath.ac.uk, 05/NOV/2023
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% setup
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%empty structure to store data
Data = struct();
for iVar=1:1:numel(Vars); Data.(Vars{iVar}) = []; end
FileCount = 0;
FileList = {};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% load the data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if Settings.Verbose == 1;
  textprogressbar('----> Loading HIRDLS data '); 
  k = 0; n = floor(max(Settings.TimeRange))-floor(min(Settings.TimeRange))+1; %number of days looped over
end

for DayNumber=floor(min(Settings.TimeRange)):1:floor(max(Settings.TimeRange));
  
  if Settings.Verbose == 1; 
    k = k+1;
    textprogressbar(k./n.*100);
  end

  %work out year and day number and hence filepath
  File = wildcardsearch(InstInfo.Path,['*_',yyyyDDD(DayNumber),'*']);
  if numel(File) == 0; clear y dn File; continue; end

  %store file information
  FileCount = FileCount+1;
  f = strsplit(File{1},filesep); FileList{end+1} = f{end}; clear f;


  %read variables through the (unchanged, archival) reader hirdls_read, converting HIRDLS fill values to NaN.
  %HIRDLS L2 declares _FillValue = MissingValue = -999 for e.g. Temperature, TemperaturePrecision, Altitude and
  %Latitude (checked in the 2007-01-01 file; Pressure and Time declare none and are never -999).
  %Previously the -999s were kept: removed from Temp only after interpolation, by the outlier check
  GetH = @(Var) hirdls_fill_to_nan(hirdls_read(File{1},Var));

  %get ScanUpFlag, needed for the geolocation correction below. Kept separate from Store
  %so that a user-requested 'ScanUpFlag' (AdditionalVars) is returned with its original values
  ScanSign = GetH('ScanUpFlag');

  %load variables we need
  Store = struct();
  for iVar=1:1:numel(Vars)
    switch Vars{iVar}
      case 'Temp';       Store.Temp         = GetH('Temperature')';
      case 'Lat';        Store.Lat          = GetH('Latitude');
      case 'Lon';        Store.Lon          = GetH('Longitude');
      case 'Alt';        Store.Alt          = GetH('Altitude')'./1000;
      case 'Pres';       Store.Pres         = GetH('Pressure');
      case 'Time';       Store.Time         = datenum(1993,1,1,0,0,GetH('Time'));
      case 'SourceProf'; Store.SourceProf   = single((1:1:numel(Store.Lat))');
      case 'SourceFile'; Store.SourceFile   = ones(size(Store.SourceProf)).*FileCount;
      otherwise;
        try;   Store.(Vars{iVar}) = GetH(Vars{iVar});
        catch; error('get_limbsounders:VarNotFound','Variable %s not found in %s',Vars{iVar},File{1}); %previously printed a message and returned no data
        end
    end

  end


  %reshape 1d variables
  Store.Lat        = repmat(Store.Lat,         [1,size(Store.Temp,2)]);
  Store.Lon        = repmat(Store.Lon,         [1,size(Store.Temp,2)]);
  Store.Time       = repmat(Store.Time,        [1,size(Store.Temp,2)]);
  Store.Pres       = repmat(Store.Pres',       [size(Store.Temp,1),1]);
  Store.SourceProf = repmat(Store.SourceProf,  [1,size(Store.Temp,2)]);
  Store.SourceFile = repmat(Store.SourceFile,  [1,size(Store.Temp,2)]);

  if isfield(Store,'ScanUpFlag'); Store.ScanUpFlag = repmat(Store.ScanUpFlag,[1,size(Store.Temp,2)]); end %user-requested copy, original values

  ScanSign(ScanSign == 0) = -1; ScanSign = repmat(ScanSign,  [1,size(Store.Temp,2)]); %+1 scanning up, -1 scanning down

  %HIRDLS stores geolocation at the 30km level, but travels while scanning up and down
  %see Wright et al (ACP, 2015) for the logic of what we're going to do here to reverse
  %this choice and get 'true' lat and lon values

  %the instrument travels 0.6km horizontally every 1km it scans vertically
  m = 0.6;

  %find the height difference between every point and the 30km reference level
  dz = Store.Alt - 30;

  %a negative distance from this is below, a positive is above
  %flip the sign for a descending scan, then convert to a distance
  dx = dz.*ScanSign.*m;

  %for each profile compute the directional azimuth
  [~,zidx] = min(abs(nanmean(Store.Alt,1)-30));
  Theta = azimuth(Store.Lat(1:end-1,zidx),Store.Lon(1:end-1,zidx), ...
                  Store.Lat(2:end,  zidx),Store.Lon(2:end,  zidx),'degrees');
  Theta = repmat(Theta,1,size(Store.Alt,2)); Theta(end+1,:) = Theta(end,:);
  [Store.Lat,Store.Lon] = reckon(Store.Lat,Store.Lon,km2deg(dx),Theta);

  clear m dz dx zidx Theta ScanSign

  %put AdditionalVars on the [profiles x levels] grid (file orientation is [levels x profiles];
  %geolocation fields are per-profile). hirdls_read returns a scalar NaN for unknown names, which errors here
  Store = conform_vars(Store,Settings);

  %all done! store in main repository and return
  Data = cat_struct(Data,Store,1);
  clear Store iVar y dn File


end; clear DayNumber
if Settings.Verbose == 1; textprogressbar(100); textprogressbar('!'); end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return

end
