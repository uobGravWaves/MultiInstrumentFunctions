function Data = mls_read(File,Swath)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%read one swath of an MLS L2GP file, for module_load_MLS()
%
%returns the same fields as the older reader get_MLS (M. Schwartz, 2006)
%values are as stored in the file - fill values are kept and classes are unchanged
%
%inputs:
%  File  - path to the .he5 file
%  Swath - name of the swath, e.g. 'Temperature' or 'GPH'
%
%outputs:
%  Data  - struct of the data fields [levels x profiles] and geolocation fields
%          [profiles x 1] listed below ([] for any not in the file), with the
%          version, cycle and date from the file name
%
%[Claude] for Corwin Wright, 01/DEC/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~isfile(File) || ~endsWith(File,'.he5')
  error('get_limbsounders:MLSFile','%s is not an MLS .he5 file',File);
end

%version, cycle and date, from e.g. MLS-Aura_L2GP-Temperature_v06-01-c01_2007d001.he5
[~,Name] = fileparts(File);
Parts    = strsplit(Name,'_');
Dash     = find(Parts{3} == '-',1,'last');
Data.version = Parts{3}(1:Dash-1);
Data.l2cycle = Parts{3}(Dash+1:end);
Data.date    = strtok(Parts{4},'.');

Data.file  = File;
Data.swath = Swath;

%fields to read
DataFields = {'L2gpValue','L2gpPrecision','Quality','Status','Convergence'};
GeoFields  = {'ChunkNumber','Latitude','LineOfSightAngle','LocalSolarTime','Longitude', ...
              'OrbitGeodeticAngle','Pressure','SolarZenithAngle','Time'};
Fields = [DataFields,GeoFields];
Groups = [repmat({'Data Fields'},size(DataFields)),repmat({'Geolocation Fields'},size(GeoFields))];

for iField=1:1:numel(Fields)
  try;   Data.(Fields{iField}) = h5read(File,['/HDFEOS/SWATHS/',Swath,'/',Groups{iField},'/',Fields{iField}]);
  catch; Data.(Fields{iField}) = [];
  end
end

%attributes are not read (empty, as get_MLS returned by default)
Data.att = struct([]);

end
