function [Data,FileList] = module_load_SABER(Settings,InstInfo,Vars)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to prepare data from SABER for get_limbsounders()
%
%Corwin Wright, c.wright@bath.ac.uk, 05/NOV/2023
%
%change log:
%  2026/11/29 [Claude] month-end events whose day is in the next month were dropped
%  2026/11/29 [Claude] SABER times >= 24 h now counted from the event's own date (were +1 day late)
%  2026/11/29 [Claude] SABER times counted from the orbit's start day (first post-midnight profiles were a day early)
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

if Settings.Verbose == 1;
  textprogressbar('----> Loading SABER data '); 
  k = 0; n = floor(max(Settings.TimeRange))-floor(min(Settings.TimeRange))+2; %number of days looped over (incl. day before)
end

%monthly files, ugh
OldData.Data = struct();
OldData.Name = '';
PrevData = OldData; %previous month's file: its last orbits can hold events of the 1st of the next month

for DayNumber=floor(min(Settings.TimeRange))-1:1:floor(max(Settings.TimeRange));  %we need to use the day before the start as well as the underlying data format is orbit-based, not day-based

  if Settings.Verbose == 1; 
    k = k+1;
    textprogressbar(k./n.*100);
  end

  %identify file and load, but only if we didn't on a previous loop
  [y,~,~] = datevec(DayNumber);
  m = month(datetime(DayNumber,'ConvertFrom','datenum'),'name'); m = m{1};
  File = wildcardsearch(InstInfo.Path,[m,num2str(y)]);

  if numel(File) == 0; clear y m File; continue; end

  if ~strcmp(OldData.Name,File{1});

    %load file
    PrevData = OldData;
    OldData.Name = File{1};
    OldData.Data = rCDF(File{1},2);

    %store file information
    FileCount = FileCount+1;
    f = strsplit(File{1},filesep); FileList{end+1} = f{end}; clear f;

    %put dates in a useful unit. We'll handle time within day later, as this can be quite computationally expensive.
    %'time' (ms) counts from midnight of the day the orbit started, so we need that day
    %'date' (yyyyddd) is the event's own day, except just after midnight where it keeps the start day
    %at a year boundary 'date' can read e.g. 2006366 for 2007-01-01
    NEvents  = numel(OldData.Data.date);
    FileDate = nan(1,NEvents);
    MidTime  = nan(1,NEvents);
    for iEl=1:1:NEvents
      id = num2str(OldData.Data.date(iEl));
      FileDate(iEl) = datenum(str2double(id(1:4)),1,str2double(id(5:7)),0,0,0);
      t = OldData.Data.time(:,iEl); t = t(t >= 0);
      if ~isempty(t); MidTime(iEl) = median(t); end
    end
    AfterMidnight = double(MidTime >= 86400000);

    %the start day of an orbit is the commonest value over its events
    StartDay = nan(1,NEvents);
    Orbit    = OldData.Data.orbit(:)';
    for iOrbit = unique(Orbit(~isnan(Orbit)))
      InOrbit = find(Orbit == iOrbit);
      StartDay(InOrbit) = mode(FileDate(InOrbit)-AfterMidnight(InOrbit));
    end
    OldData.Data.StartDay = StartDay;

    %and hence the day each event belongs to (NaN if it has no valid time)
    OldData.Data.Date = floor(StartDay + MidTime./86400000);
    clear NEvents FileDate MidTime AfterMidnight StartDay Orbit iOrbit InOrbit t

    %create source profile indices
    OldData.Data.SourceProf = repmat(1:1:numel(OldData.Data.orbit),size(OldData.Data.time,1),1);
    OldData.Data.SourceFile = ones(size(OldData.Data.SourceProf)).*FileCount;

  end
  clear File y m

  %on the 1st of a month, some events of this day are in the previous month's file
  Sources = {OldData.Data};
  if day(datetime(DayNumber,'ConvertFrom','datenum')) == 1 && ~isempty(PrevData.Name)
    Sources = {PrevData.Data,OldData.Data};
  end

  for iSource=1:1:numel(Sources)

    %select the day we actually want
    Working = Sources{iSource};
    OnThisDay = find(floor(Working.Date) == DayNumber);
    Working = reduce_struct(Working,OnThisDay,{'orbit','date','MetaData'},2);
    Working.orbit = Working.orbit(OnThisDay); Working.date = Working.date(OnThisDay);
    if numel(OnThisDay) == 0; continue; end
    clear OnThisDay

    %now, extract the values we want
    Store.Lat = Working.tplatitude';
    Store.Lon = Working.tplongitude';
    Store.Pres = Working.pressure';
    Store.Alt  = Working.tpaltitude';
    Store.SourceProf  = Working.SourceProf';
    Store.SourceFile  = Working.SourceFile';
    Store.Temp = Working.ktemp';
    for iAdditional = 1:1:numel(Settings.AdditionalVars)
      Store.(Settings.AdditionalVars{iAdditional}) = Working.(Settings.AdditionalVars{iAdditional})';
    end

    %remove bad heights, as they break the interpolation below
    Store.Alt(Store.Alt > 1000) = NaN;

    %time is the orbit's start day plus the time in ms
    s    = Working.time; s(s < 0) = NaN;
    Store.Time = (repmat(Working.StartDay,[size(s,1),1]) + s./86400000)';

    %store in main repository, and tidy
    Store = conform_vars(Store,Settings); %put AdditionalVars on the [profiles x levels] grid
    Data = cat_struct(Data,Store,1);

  end; clear iSource

end; clear  dn id iEl iVar OldData s Store year working
if Settings.Verbose == 1; textprogressbar(100); textprogressbar('!'); end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return
end
