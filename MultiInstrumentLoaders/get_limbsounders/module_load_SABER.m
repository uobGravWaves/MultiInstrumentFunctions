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
PrevData = OldData; %previous month's file, kept: its last-day orbits can hold events whose day is the 1st of the next month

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
    OldData.Data = rCDF(File{1});

    %store file information
    FileCount = FileCount+1;
    f = strsplit(File{1},filesep); FileList{end+1} = f{end}; clear f;

    %put dates in a useful unit. We'll handle time within day later, as this can be quite computationally expensive.
    %'time' (ms) counts from midnight of the day the orbit STARTED (orbit-file Data_Start_Time/Data_End_Time; consecutive profiles
    % are 72 s apart across midnight), but 'date' (yyyyddd) is usually the event's own UTC date and for the first profile(s) after
    % midnight keeps the start day, with time >= 24 h. So take S = the orbit's start day = the commonest value over its events of
    % datenum(date) - (event time >= 24 h), per orbit and per file. At a year boundary 'date' can read e.g. 2006366 for 2007-01-01.
    nEv = numel(OldData.Data.date);
    DateFile = nan(1,nEv); Late = zeros(1,nEv); MedT = nan(1,nEv); %events with no valid time: Late = 0, day NaN (never selected)
    for iEl=1:1:nEv
      id = num2str(OldData.Data.date(iEl));
      DateFile(iEl) = datenum(str2double(id(1:4)),1,str2double(id(5:7)),0,0,0);
      t = OldData.Data.time(:,iEl); t = t(t >= 0);
      if ~isempty(t); MedT(iEl) = median(t); Late(iEl) = double(MedT(iEl) >= 86400000); end
    end
    S = nan(1,nEv); Orb = OldData.Data.orbit(:)';
    for iOrb = unique(Orb(~isnan(Orb)))
      idx = find(Orb == iOrb);
      S(idx) = mode(DateFile(idx)-Late(idx));
    end
    OldData.Data.S = S;
    OldData.Data.Date = floor(S + MedT./86400000); %the day each event actually belongs to
    clear nEv DateFile Late MedT S Orb iOrb idx t

    %create source profile indices
    OldData.Data.SourceProf = repmat(1:1:numel(OldData.Data.orbit),size(OldData.Data.time,1),1);
    OldData.Data.SourceFile = ones(size(OldData.Data.SourceProf)).*FileCount;

  end
  clear File y m

  %select the day we actually want
  %on the 1st of a month, also take events of this day that sit in the previous month's file (orbit started on its last day)
  Sources = {OldData.Data};
  if day(datetime(DayNumber,'ConvertFrom','datenum')) == 1 && ~isempty(PrevData.Name); Sources = {PrevData.Data,OldData.Data}; end

  for iSrc = 1:1:numel(Sources)
  Working = Sources{iSrc};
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

  %time is a bit more awkward. This is horrible, but it is what it is.
  s    = Working.time; s(s < 0) = NaN;
  %(fixed 2026/11/22: hour and minute were 1,1, offsetting all times by +1h01m.)
  %time = orbit start day (S, found when the file was loaded) + time/86400000 days; no other day correction
  Store.Time = (repmat(Working.S,[size(s,1),1]) + s./86400000)';

  %store in main repository, and tidy
  Store = module_conform_vars(Store,Settings); %put AdditionalVars on the [profiles x levels] grid
  Data = cat_struct(Data,Store,1);
  end %sources

end; clear  dn id iEl iVar OldData s Store year working
if Settings.Verbose == 1; textprogressbar(100); textprogressbar('!'); end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return
end
