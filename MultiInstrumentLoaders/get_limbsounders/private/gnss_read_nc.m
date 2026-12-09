function InstData = gnss_read_nc(File)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%read a merged GNSS-RO netCDF day file (merged_ro_yyyy_ddd.nc) into the
%same struct as the old merged_ro_yyyy_ddd.mat files, for module_load_ACE_GNSS()
%
%files are made by atmosgw-curate scripts/make_gnss_ro.py
%
%inputs:
%  File     - full path of the netCDF file
%
%outputs:
%  InstData - Temp (K), Pres (hPa), Lat, Lon, Azim, Bend_ang, PTRes as [profiles x levels],
%             MSL_alt (km) as [1 x levels], MetaData table with time (datenum), latitude,
%             longitude, occid, agency
%
%[Claude] for Corwin Wright, 09/DEC/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% read
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%ncread gives [levels x profiles], we want [profiles x levels]
InstData = struct();
Vars = {'Temp','Pres','Lat','Lon','Azim','Bend_ang','PTRes'};
for iVar=1:1:numel(Vars)
  InstData.(Vars{iVar}) = double(ncread(File,Vars{iVar}))';
end; clear iVar Vars

%heights are common to all profiles
InstData.MSL_alt = double(ncread(File,'MSL_alt'))';

%per-profile metadata, with time as a datenum
Time      = datenum(1970,1,1)+double(ncread(File,'time'));
latitude  = double(ncread(File,'ref_lat'));
longitude = double(ncread(File,'ref_lon'));
occid     = string(ncread(File,'occid'));
agency    = string(ncread(File,'centre'));
InstData.MetaData = table(Time(:),latitude(:),longitude(:),occid(:),agency(:), ...
                          'VariableNames',{'time','latitude','longitude','occid','agency'});
clear Time latitude longitude occid agency

return
end
