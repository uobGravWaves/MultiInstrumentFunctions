function [Data,FileList] = module_load_ACE(Settings,InstInfo,Vars)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to prepare data from ACE-FTS for get_limbsounders()
%
%reads the ACE team's netCDF file of the whole mission, ACEFTS_L2_v5p3_GLC.nc,
%from https://databace.scisat.ca/level2/ (registration needed)
%
%temperature is only retrieved from ~18-125km, and is a priori outside this
%the additional variable 'temperature_fit' is 1 where it was retrieved
%
%Corwin Wright, c.wright@bath.ac.uk, and Claude, 2026/12/07
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% find the file
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

File = dir(fullfile(InstInfo.Path,'ACEFTS_L2_v*p*_GLC.nc'));

if numel(File) == 0; error('No ACE file (ACEFTS_L2_v5p3_GLC.nc) found in %s',InstInfo.Path); end

%if there are several versions, use the newest
[~,idx]  = sort({File.name});
File     = File(idx(end));
FileList = {File.name};
File     = fullfile(File.folder,File.name);
clear idx

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% load the data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if Settings.Verbose == 1; disp('----> Loading ACE data'); end

%find the profiles on the days we want, and put them in time order
Time = datenum(ncread(File,'year'),ncread(File,'month'),ncread(File,'day'))+ncread(File,'hour')./24;
Rows = find(Time >= floor(min(Settings.TimeRange)) & Time < floor(max(Settings.TimeRange))+1);
[~,idx] = sort(Time(Rows));
Rows    = Rows(idx);
clear idx

Alt    = ncread(File,'altitude');
NLevs  = numel(Alt);
NProfs = numel(Rows);

%names of variables in the file
Names = struct('Lat','GLC_latitude','Lon','GLC_longitude','Temp','temperature','Pres','pressure');
InFile = {ncinfo(File).Variables.Name};

%get variables
Data = struct();
for iVar=1:1:numel(Vars)
  switch Vars{iVar}
    case 'Time';             Working = Time(Rows);
    case {'Alt','altitude'}; Working = repmat(Alt',NProfs,1);
    case 'SourceProf';       Working = Rows;
    case 'SourceFile';       Working = ones(NProfs,1);
    otherwise
      Name = Vars{iVar};
      if isfield(Names,Name); Name = Names.(Name); end
      if ~ismember(Name,InFile)
        error('get_limbsounders:VarNotFound','Variable %s not found in %s',Name,File);
      end
      Working = double(ncread(File,Name));
      if ~iscolumn(Working); Working = Working'; end
      Working = Working(Rows,:);
      if strcmp(Vars{iVar},'Pres'); Working = Working./100; end %Pa to hPa
  end

  %repeat per-profile variables over height
  if size(Working,2) == 1; Working = repmat(Working,1,NLevs); end
  Data.(Vars{iVar}) = Working;
end; clear iVar Working Name

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return
end
