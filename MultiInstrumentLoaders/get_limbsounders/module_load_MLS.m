function [Data,FileList] = module_load_MLS(Settings,InstInfo,Vars)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to prepare data from MLS for get_limbsounders()
%
%Corwin Wright, c.wright@bath.ac.uk, 05/NOV/2023
%
%heights are set by Settings.MLSHeight: see get_limbsounders() and mls_heights()
%only fill values are removed - no MLS quality screening is applied
%
%change log:
%  2026/12/01 [Claude] files chosen by product name; MLSHeight option (gph, hydrostatic, pressure)
%  2026/12/01 [Claude] tidied, helpers moved to private/; reader get_MLS replaced by mls_read
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% setup
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%empty structure to store data
Data = struct();
for iVar=1:1:numel(Vars); Data.(Vars{iVar}) = []; end
FileCount = 0;
FileList = {};

%days with more than one matching file
Duplicates = {};

%profiles given hydrostatic heights when MLSHeight is 'gph', and days with no ML2GPH file
Mode = Settings.MLSHeight;
NProfs = 0; NFallback = 0; NFallbackNoFile = 0;
FallbackDays = {};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% load the data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if Settings.Verbose == 1;

  textprogressbar('----> Loading MLS data ');
  k = 0; n = floor(max(Settings.TimeRange))-floor(min(Settings.TimeRange))+1; %number of days looped over
end

for DayNumber=floor(min(Settings.TimeRange)):1:floor(max(Settings.TimeRange));

  if Settings.Verbose == 1;
    k = k+1;
    textprogressbar(k./n.*100);
  end

  %work out year and day number and hence filepath
  [y,~,~] = datevec(DayNumber); dn = date2doy(DayNumber);
  AllFiles = wildcardsearch(InstInfo.Path,['_',sprintf('%04d',y),'d',sprintf('%03d',dn)]);
  DayString = datestr(DayNumber,'yyyy-mm-dd');

  %temperature file - the newest version if there are several
  [File,NFound] = mls_file(AllFiles,'L2GP-Temperature');
  if NFound == 0; clear y dn File AllFiles; continue; end
  if NFound >  1; Duplicates{end+1} = sprintf('%s (used %s)',DayString,File{1}); end

  %load data for day, with fill values as NaN
  Working = mls_fill_to_nan(mls_read(File{1},'Temperature'));

  %store file information
  FileCount = FileCount+1;
  f = strsplit(File{1},filesep); FileList{end+1} = f{end}; clear f;

  %heights from the ML2GPH product or the temperature ('pressure' heights are set below)
  Alt = []; AltSource = [];
  if ~strcmp(Mode,'pressure') && any(strcmp(Vars,'Alt'))

    %ML2GPH file of the same version as the temperature file
    GPH = [];
    if strcmp(Mode,'gph')
      [GPHFile,NFound] = mls_file(AllFiles,'L2GP-GPH',File{1});
      if NFound > 1; Duplicates{end+1} = sprintf('%s (GPH; used %s)',DayString,GPHFile{1}); end
      if NFound > 0; GPH = mls_fill_to_nan(mls_read(GPHFile{1},'GPH')); end
    end

    [Alt,AltSource,NHydro] = mls_heights(DayNumber,Working,GPH);

    %count the profiles that fell back to hydrostatic heights
    if strcmp(Mode,'gph')
      NProfs    = NProfs    + sum(any(isfinite(Working.L2gpValue),1));
      NFallback = NFallback + NHydro;
      if isempty(GPH)
        NFallbackNoFile = NFallbackNoFile + NHydro;
        FallbackDays{end+1} = DayString;
      end
    end

    %remove temperatures that have no height
    if any(isnan(Alt(:)))
      Temp = double(Working.L2gpValue)'; Temp(isnan(Alt)) = NaN;
      Working.L2gpValue = Temp';
    end

  end

  %load variables we need
  Store = struct();
  for iVar=1:1:numel(Vars)
    switch Vars{iVar}
      case 'Temp';       Store.Temp         = Working.L2gpValue';
      case 'Lat';        Store.Lat          = Working.Latitude;
      case 'Lon';        Store.Lon          = Working.Longitude;
      case 'Alt';        if isempty(Alt); Store.Alt = p2h(Working.Pressure); else; Store.Alt = Alt; end
      case 'AltSource';  Store.AltSource    = AltSource;
      case 'Pres';       Store.Pres         = Working.Pressure;
      case 'Time';       Store.Time         = datenum(1993,1,1,0,0,Working.Time);
      case 'SourceProf'; Store.SourceProf   = (1:1:numel(Store.Lat))';
      case 'SourceFile'; Store.SourceFile   = ones(size(Store.SourceProf)).*FileCount;
      otherwise;
        try;   Store.(Vars{iVar}) = Working.(Vars{iVar});
        catch; error('get_limbsounders:VarNotFound','Variable %s not found in %s',Vars{iVar},File{1}); %previously printed a message and returned no data
        end
    end
  end

  %reshape 1d variables
  Store.Lat        = repmat(Store.Lat,  [1,size(Store.Temp,2)]);
  Store.Lon        = repmat(Store.Lon,  [1,size(Store.Temp,2)]);
  Store.Time       = repmat(Store.Time, [1,size(Store.Temp,2)]);
  Store.SourceProf = repmat(Store.SourceProf,  [1,size(Store.Temp,2)]);
  Store.SourceFile = repmat(Store.SourceFile,  [1,size(Store.Temp,2)]);
  Store.Pres       = repmat(Store.Pres',[size(Store.Temp,1),1]);
  if isempty(Alt); Store.Alt = repmat(Store.Alt', [size(Store.Temp,1),1]); end
  for iField=1:1:numel(Settings.AdditionalVars);
    F = Store.(Settings.AdditionalVars{iField});
    if     numel(F) == size(Store.Temp,2); F = repmat(F',[size(Store.Temp,1),1]);
    elseif numel(F) == size(Store.Temp,1); F = repmat(F, [1,size(Store.Temp,2)]);
    end
    Store.(Settings.AdditionalVars{iField}) = F;
  end

  %store in main repository
  Store = conform_vars(Store,Settings); %put AdditionalVars on the [profiles x levels] grid
  Data = cat_struct(Data,Store,1);

  clear Store iVar y dn File Working AllFiles Alt AltSource GPH GPHFile NHydro NFound DayString Temp


end; clear DayNumber
if Settings.Verbose == 1; textprogressbar(100); textprogressbar('!'); end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% warnings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~isempty(Duplicates)
  warning('get_limbsounders:MultipleFiles', ...
          '%d day(s) had more than one matching MLS file; the newest version was used. First: %s', ...
          numel(Duplicates),Duplicates{1});
end

if NFallback > 0 && Settings.DateWarning == true
  FirstDay = ''; if ~isempty(FallbackDays); FirstDay = FallbackDays{1}; end
  warning('get_limbsounders:MLSHeightFallback', ...
          ['MLSHeight ''gph'': %d of %d profiles have heights integrated from temperature (hydrostatic), ', ...
           'not from the ML2GPH product: %d day(s) without a usable ML2GPH file of the temperature ', ...
           'file''s version (first: %s), %d profile(s) with all-fill GPH. Their source is in AltSource.'], ...
          NFallback,NProfs,numel(FallbackDays),FirstDay,NFallback-NFallbackNoFile);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return

end
