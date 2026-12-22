function [Data,FileList] = module_load_SOFIE(Settings,InstInfo,Vars)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to prepare data from SOFIE for get_limbsounders()
%
%Corwin Wright, c.wright@bath.ac.uk, 05/NOV/2023
%
%change log:
%  2026/12/01 [Claude] SOFIE times take the day from the file's Date field (last event of some files was a day early)
%  2026/12/22 [Claude] rCDF called with method 2, so array order no longer depends on the rCDF version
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

%the day of an event comes from the file's Date (yyyyddd), as the last event of a file can be on the next day
EventDay = @(D) datenum(floor(D./1000),1,mod(D,1000));

%so start a day early if the previous day's file has an event in our range
FirstDay = floor(min(Settings.TimeRange));
[y,~,~] = datevec(FirstDay-1); dn = date2doy(FirstDay-1);
File = wildcardsearch(InstInfo.Path,['Level2_',sprintf('%04d',y),sprintf('%03d',dn)]);
if numel(File) > 0
  Working = rCDF(File{1},2);
  if max(EventDay(Working.Date),[],'omitnan') >= FirstDay; FirstDay = FirstDay-1; end
  clear Working
end; clear y dn File

if Settings.Verbose == 1;
  textprogressbar('----> Loading SOFIE data ');
  k = 0; n = floor(max(Settings.TimeRange))-FirstDay+1; %number of days looped over
end

for DayNumber=FirstDay:1:floor(max(Settings.TimeRange));
  
  if Settings.Verbose == 1; 
    k = k+1;
    textprogressbar(k./n.*100);
  end

  %work out year and day number and hence filepath
  [y,~,~] = datevec(DayNumber); dn = date2doy(DayNumber);
  File = wildcardsearch(InstInfo.Path,['Level2_',sprintf('%04d',y),sprintf('%03d',dn)]);
  if numel(File) == 0; clear y dn File;continue; end

  %load file
  Working = rCDF(File{1},2);

  %store file information
  FileCount = FileCount+1;
  f = strsplit(File{1},filesep); FileList{end+1} = f{end}; clear f;

  %get variables
  Store = struct();
  for iVar=1:1:numel(Vars)
    switch Vars{iVar}
      case 'Temp'; Store.Temp  = Working.Temperature';
      case 'Lat';  Store.Lat   = Working.Latitude_83km;
      case 'Lon';  Store.Lon   = Working.Longitude_83km;
      case 'Alt';  Store.Alt   = Working.Altitude';
      case 'Pres'; Store.Pres  = Working.Pressure';
      case 'Time'; Store.Time  = EventDay(Working.Date)+Working.Time_UT./24;
      case 'SourceProf'; Store.SourceProf = repmat((1:1:size(Store.Lat,1))',1,size(Store.Alt,2));
      case 'SourceFile'; Store.SourceFile = ones(size(Store.SourceProf)).*FileCount;
      otherwise;
        try;   Store.(Vars{iVar}) = Working.(Vars{iVar});
        catch; error('get_limbsounders:VarNotFound','Variable %s not found in %s',Vars{iVar},File{1}); %previously printed a message and returned no data
        end
    end
  end
  clear iVar Working y dn

  %reshape
  NLevs = numel(Store.Alt); NProfs = numel(Store.Lat);
  Store.Lat  = repmat(Store.Lat, 1,NLevs);
  Store.Lon  = repmat(Store.Lon, 1,NLevs);
  Store.Time = repmat(Store.Time,1,NLevs);
  Store.Alt  = repmat(Store.Alt, NProfs,1);
  clear NLevs NProfs


  %store in main repository, and tidy
  Store = conform_vars(Store,Settings); %put AdditionalVars on the [profiles x levels] grid
  Data = cat_struct(Data,Store,1);

end; clear DayNumber
if Settings.Verbose == 1; textprogressbar(100); textprogressbar('!'); end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return
end