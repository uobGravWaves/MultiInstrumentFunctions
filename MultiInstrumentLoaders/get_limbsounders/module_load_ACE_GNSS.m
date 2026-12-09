function [Data,FileList] = module_load_ACE_GNSS(Settings,InstInfo,Vars)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to prepare data from GNSS and Misc files for get_limbsounders()
%(ACE-FTS is now loaded by module_load_ACE)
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
  textprogressbar(['----> Loading ',Settings.Instrument,' data ']); 
  k = 0; n = floor(max(Settings.TimeRange))-floor(min(Settings.TimeRange))+1; %number of days looped over
end

for DayNumber=floor(min(Settings.TimeRange)):1:floor(max(Settings.TimeRange));

  
  if Settings.Verbose == 1; 
    k = k+1;
    textprogressbar(k./n.*100);
  end

  %work out year and day number and hence filepath
  [y,~,~] = datevec(DayNumber); dn = date2doy(DayNumber);
  switch Settings.Instrument
    case 'GNSS'
      %netCDF file if there is one, otherwise the old Matlab file
      File = [InstInfo.Path,'/',sprintf('%04d',y),filesep,'merged_ro_',sprintf('%04d',y),'_',sprintf('%03d',dn),'.nc'];
      if ~exist(File,'file'); File = [File(1:end-3),'.mat']; end
    case 'Misc'; 
      File = wildcardsearch(InstInfo.Path,['*',InstInfo.Identifier,'*',sprintf('%04d',y),'d',sprintf('%03d',dn),'*.mat']);
      if numel(File) == 0; continue; end
      File = File{1};     
  end

  if ~exist(File,'file'); clear y dn File; continue; end

  %load the data. old GNSS Matlab files have pressure in Pa, netCDF files in hPa
  if strcmp(File(end-2:end),'.nc')
    InstData = gnss_read_nc(File);
  else
    InstData = load(File);
    if strcmp(Settings.Instrument,'GNSS') && isfield(InstData,'Pres'); InstData.Pres = InstData.Pres./100; end
  end

  %store file information
  FileCount = FileCount+1;
  f = strsplit(File,filesep); FileList{end+1} = f{end}; clear f;
  clear y dn File

  %produce approximate pressures if we don't have them
  if ~isfield(InstData,'Pres'); InstData.Pres = h2p(InstData.Alt); end


  %get the variables we want
  Store = struct();
  for iVar=1:1:numel(Vars)

    if    ~strcmp(Vars{iVar},'Alt')  ...
        & ~strcmp(Vars{iVar},'Time') ...
        & ~strcmp(Vars{iVar},'SourceProf') ...
        & ~strcmp(Vars{iVar},'SourceFile') ...
        & ~strcmp(fieldnames(InstData),Vars{iVar});
      error(['Variable ',Vars{iVar},' not found, terminating'])
      return
    end

    switch Vars{iVar}
      case 'Time';
        switch Settings.Instrument
          case 'GNSS';          Store.Time = repmat(InstData.MetaData.time,[1,size(InstData.Lat,2)]);
          case 'Misc';          Store.Time = InstData.Time;
        end
      case 'Alt';
        switch Settings.Instrument
          case 'GNSS';          Store.Alt  = repmat(InstData.MSL_alt,[size(InstData.Lat,1),1]);
          case 'Misc';          Store.Alt = InstData.Alt;
        end
      case 'SourceProf';Store.SourceProf = single(repmat(1:1:size(Store.Lat,1),size(Store.Lat,2),1)');
      case 'SourceFile';Store.SourceFile = ones(size(Store.SourceProf)).*FileCount;
      otherwise;   Store.(Vars{iVar}) = InstData.(Vars{iVar});
    end

  end; clear iVar

  %store in main repository
  Store = conform_vars(Store,Settings); %put AdditionalVars on the [profiles x levels] grid
  Data = cat_struct(Data,Store,1);

  clear Store iVar

end; clear DayNumber
if Settings.Verbose == 1; textprogressbar(100); textprogressbar('!'); end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return
end
