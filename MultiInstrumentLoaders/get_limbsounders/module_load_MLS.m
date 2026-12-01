function [Data,FileList] = module_load_MLS(Settings,InstInfo,Vars)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to prepare data from MLS for get_limbsounders()
%
%Corwin Wright, c.wright@bath.ac.uk, 05/NOV/2023
%
%Heights of the 55 levels (Settings.MLSHeight, set by get_limbsounders): 'gph' (default) geopotential height of the
%same day's ML2GPH file, converted to geometric height; 'hydrostatic' integrated from the temperature, anchored at
%100 hPa to a table; 'pressure' the standard-atmosphere heights of the pressure levels (the same for every profile).
%Unlike the Python loader, no MLS screening is applied: only fill values are removed (a temperature with no height is NaN).
%
%change log:
%  2026/12/01 [Claude] files chosen by product name (L2GP-Temperature); MLSHeight option: gph, hydrostatic (100 hPa anchor linear in time between mid-months), pressure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% setup
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%empty structure to store data
Data = struct();
for iVar=1:1:numel(Vars); Data.(Vars{iVar}) = []; end
FileCount = 0;
FileList = {};
Duplicates = {}; %days with more than one matching file
Mode = Settings.MLSHeight; %'gph', 'hydrostatic' or 'pressure'
FallbackDays = {}; FallbackRows = 0; FallbackRowsDays = 0; TotalRows = 0; %profiles with hydrostatic heights in 'gph' mode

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
  File = mls_product_files(AllFiles,'L2GP-Temperature'); %(the temperature product only: ML2GPH files may be in the same folders)
  if numel(File) == 0; clear y dn File AllFiles; continue; end

  %several files for one day (e.g. v05-04 and v06-04): use the newest version, not the first in name order
  File = File(cellfun(@isfile,File));
  if numel(File) == 0; clear y dn File; continue; end
  if numel(File) > 1
    File = newest_mls_version(File);
    Duplicates{end+1} = sprintf('%s (used %s)',datestr(DayNumber,'yyyy-mm-dd'),File{1}); %#ok<AGROW>
  end

  %load data for day
  Working = get_MLS(File{1},'Temperature');

  %convert fill values to NaN. get_MLS (unchanged, archival reader) returns raw values; MLS declares
  %_FillValue = MissingValue (-999.99, stored in the field's own class) for each field, read here from the file.
  %Negative L2gpPrecision values are meaningful (a priori influence), not fills, and are kept
  Working = mls_fill_to_nan(Working);

  %store file information
  FileCount = FileCount+1;
  f = strsplit(File{1},filesep); FileList{end+1} = f{end}; clear f;

  %heights from the ML2GPH product or the temperature (not for 'pressure': below, as always)
  Alt = []; AltSrc = [];
  if ~strcmp(Mode,'pressure') && any(strcmp(Vars,'Alt'))
    TotalRows = TotalRows + sum(any(isfinite(Working.L2gpValue),1)); %(profiles with a temperature)
    [Alt,AltSrc,Info] = mls_heights(Mode,DayNumber,Working,File{1},mls_product_files(AllFiles,'L2GP-GPH'));
    if ~isempty(Info.Duplicate); Duplicates{end+1} = Info.Duplicate; end %#ok<AGROW>
    if Info.NoFile; FallbackDays{end+1} = datestr(DayNumber,'yyyy-mm-dd'); FallbackRowsDays = FallbackRowsDays + sum(any(isfinite(Working.L2gpValue),1)); end %#ok<AGROW>
    FallbackRows = FallbackRows + Info.FallbackRows;
    %a temperature with no height is not a value (only fill values are removed here, as for everything else)
    if any(isnan(Alt(:))); T = double(Working.L2gpValue)'; T(isnan(Alt)) = NaN; Working.L2gpValue = T'; clear T; end
  end

  %load variables we need
  Store = struct();
  for iVar=1:1:numel(Vars)
    switch Vars{iVar}
      case 'Temp';       Store.Temp         = Working.L2gpValue';
      case 'Lat';        Store.Lat          = Working.Latitude;
      case 'Lon';        Store.Lon          = Working.Longitude;
      case 'Alt';        if isempty(Alt); Store.Alt = p2h(Working.Pressure); else; Store.Alt = Alt; end %Alt: [profiles x levels] from the ML2GPH heights or the temperature
      case 'AltSource';  Store.AltSource    = AltSrc; %[profiles x levels]: 1 ML2GPH product, 2 hydrostatic from temperature, 3 product at a point failing the screening rules, 4 hydrostatic through a temperature failing them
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
  if isempty(Alt); Store.Alt = repmat(Store.Alt', [size(Store.Temp,1),1]); end %(the same heights for every profile)
  for iField=1:1:numel(Settings.AdditionalVars);
    F = Store.(Settings.AdditionalVars{iField});
    if     numel(F) == size(Store.Temp,2); F = repmat(F',[size(Store.Temp,1),1]);
    elseif numel(F) == size(Store.Temp,1); F = repmat(F, [1,size(Store.Temp,2)]);
    end
    Store.(Settings.AdditionalVars{iField}) = F;
  end

  %store in main repository
  Store = module_conform_vars(Store,Settings); %put AdditionalVars on the [profiles x levels] grid
  Data = cat_struct(Data,Store,1);

  clear Store iVar y dn File Working AllFiles Alt AltSrc Info


end; clear DayNumber
if Settings.Verbose == 1; textprogressbar(100); textprogressbar('!'); end

if ~isempty(Duplicates)
  warning('get_limbsounders:MultipleFiles', ...
          '%d day(s) had more than one matching MLS file; the newest version was used. First: %s', ...
          numel(Duplicates),Duplicates{1});
end

if FallbackRows > 0 && Settings.DateWarning == true
  FirstDay = ''; if ~isempty(FallbackDays); FirstDay = FallbackDays{1}; end
  warning('get_limbsounders:MLSHeightFallback', ...
          'MLSHeight ''gph'': %d of %d profiles have heights integrated from temperature (hydrostatic), not from the ML2GPH product: %d day(s) without a usable ML2GPH file of the temperature file''s version (first: %s), %d profile(s) with all-fill GPH. Their source is in AltSource.', ...
          FallbackRows,TotalRows,numel(FallbackDays),FirstDay,FallbackRows-FallbackRowsDays);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return

end

function File = newest_mls_version(Files)
%the file with the newest MLS version, from names such as MLS-Aura_L2GP-Temperature_v06-04-c01_2026d001.he5:
%highest version (06-04 > 06-03 > 05-04), then highest cycle (c02 > c01). Names without a version count as
%oldest; of equal versions, the first. Returned as a 1-element cell array.
Best = [-1 -1 -1]; File = Files(1);
for iFile=1:1:numel(Files)
  [~,Name,Ext] = fileparts(Files{iFile});
  T = regexpi([Name,Ext],'_v(\d+)-(\d+)-c(\d+)_','tokens','once');
  if isempty(T); continue; end
  V = str2double(T);
  for k=1:3 %lexicographic: first element that differs decides
    if V(k) > Best(k); Best = V; File = Files(iFile); break
    elseif V(k) < Best(k); break
    end
  end
end
end

function Out = mls_product_files(Files,Product)
%the files whose names (not folders) contain the product name, e.g. 'L2GP-Temperature' or 'L2GP-GPH'
Keep = false(size(Files));
for k=1:1:numel(Files); [~,N,E] = fileparts(Files{k}); Keep(k) = contains([N,E],Product); end
Out = Files(Keep);
end

function V = mls_version(File)
%[major,minor,cycle] from a name such as MLS-Aura_L2GP-GPH_v06-01-c01_2007d001.he5 ([] if none)
[~,N,E] = fileparts(File);
T = regexpi([N,E],'_v(\d+)-(\d+)-c(\d+)_','tokens','once');
if isempty(T); V = []; else; V = str2double(T); end
end

function Working = mls_fill_to_nan(Working)
%convert fill values to NaN, in the field's own class first (see the comment where this is called)
for Name = fieldnames(Working)'
  X = Working.(Name{1});
  if ~isnumeric(X) || isempty(X); continue; end
  for Group = {'Data Fields','Geolocation Fields'}
    try;   FV = h5readatt(Working.file,['/HDFEOS/SWATHS/',Working.swath,'/',Group{1},'/',Name{1}],'_FillValue');
    catch; continue; end   %not in this group, or no fill value declared
    Bad = (X == FV);       %compared in the field's own class, so single-precision fills match exactly
    if any(Bad(:)); X = double(X); X(Bad) = NaN; Working.(Name{1}) = X; end
    break
  end
end
end

function [Alt,Src,Info] = mls_heights(Mode,DayNumber,Working,TempFile,Candidates)
%heights as mls_heights_core, plus placeholder heights at levels with neither a temperature nor a height (see mls_fill_gap_heights)
[Alt,Src,Info] = mls_heights_core(Mode,DayNumber,Working,TempFile,Candidates);
Alt = mls_fill_gap_heights(Alt,double(Working.Pressure(:))',double(Working.L2gpValue)');
end

function Alt = mls_fill_gap_heights(Alt,P,T)
%levels with neither a temperature nor a height (a missing temperature where the product, or the integration, has no value
%either) get a height interpolated linearly in ln(p) between the nearest levels of the profile that have one (NaN beyond them),
%so that the interpolation to the height grid, which drops levels without a height, does not bridge the gap (as with 'pressure'
%heights). Placeholders for that purpose: the point has no value and no AltSource. Same as fill_gap_heights in the Python loader.
Gap = ~isfinite(Alt) & ~isfinite(T); LnP = log(P);
for r = find(any(Gap,2))'
  Known = isfinite(Alt(r,:));
  if sum(Known) < 2; continue; end
  Alt(r,Gap(r,:)) = interp1(fliplr(LnP(Known)),fliplr(Alt(r,Known)),LnP(Gap(r,:)));
end
end

function [Alt,Src,Info] = mls_heights_core(Mode,DayNumber,Working,TempFile,Candidates)
%heights [profiles x levels] (km, NaN where there is none) and source of each profile (1 ML2GPH product, 2 hydrostatic
%from temperature) for one day. Mode 'gph': the ML2GPH file of the day (same version major.minor as the temperature file,
%newest cycle) converted to geometric height; profiles with all-fill GPH, and days without a file, are hydrostatic.
%Candidates: the day's ML2GPH files found. Files that do not belong with the temperature file are an error.
Info = struct('Duplicate','','NoFile',false,'FallbackRows',0);
T = double(Working.L2gpValue)'; P = double(Working.Pressure(:))'; Lat = double(Working.Latitude(:)); nP = size(T,1); %(get_MLS gives [levels x profiles]; here [profiles x levels])
[Yr,~,~] = datevec(DayNumber); NDays = 365 + double((mod(Yr,4) == 0 && mod(Yr,100) ~= 0) || mod(Yr,400) == 0);
BadT = mls_bad(Working); %(the screening rules of the Python loader, used only to choose the source codes and the points of the thickness check: no value is removed for them)
[Alt,Src] = mls_hydrostatic_heights(T,P,Lat,date2doy(DayNumber)-0.5,NDays,BadT); %heights at every level with a temperature; anchor table time: the middle of the day, in days since 1 January
if strcmp(Mode,'hydrostatic'); return; end

%the ML2GPH file: same version (major, minor) as the temperature file, the newest cycle
V = mls_version(TempFile); GPH = {};
for k=1:1:numel(Candidates)
  Vk = mls_version(Candidates{k});
  if ~isempty(V) && ~isempty(Vk) && isequal(Vk(1:2),V(1:2)) && isfile(Candidates{k}); GPH{end+1} = Candidates{k}; end %#ok<AGROW>
end
if numel(GPH) == 0; Info.NoFile = true; Info.FallbackRows = sum(any(isfinite(T),2)); return; end
if numel(GPH) > 1
  GPH = newest_mls_version(GPH);
  Info.Duplicate = sprintf('%s (GPH; used %s)',datestr(DayNumber,'yyyy-mm-dd'),GPH{1});
end
G = mls_fill_to_nan(get_MLS(GPH{1},'GPH'));

%is it this day's temperature file, row for row?
[~,N1,E1] = fileparts(TempFile); [~,N2,E2] = fileparts(GPH{1});
Where = sprintf('MLS %s: %s and %s',datestr(DayNumber,'yyyy-mm-dd'),[N1,E1],[N2,E2]);
GV = double(G.L2gpValue)';
if size(GV,1) ~= nP; error('get_limbsounders:MLSPairing','%s have different numbers of profiles (%d, %d): cannot pair them. Use MLSHeight ''pressure'' or ''hydrostatic'', or remove the GPH file.',Where,nP,size(GV,1)); end
if ~isequaln(double(G.Pressure(:)),double(Working.Pressure(:))); error('get_limbsounders:MLSPairing','%s have different pressure levels.',Where); end
Valid = isfinite(double(G.Latitude(:))) & isfinite(double(G.Longitude(:))) & isfinite(double(G.Time(:))); %rows whose GPH geolocation is not fill
TT = double(Working.Time(:)); TG = double(G.Time(:));
if ~isequal(TT(Valid),TG(Valid)); error('get_limbsounders:MLSPairing','%s have different profile times: cannot pair them row for row.',Where); end
for Name = {'Latitude','Longitude'}
  a = double(Working.(Name{1})(:)); b = double(G.(Name{1})(:));
  if ~isequaln(a(Valid),b(Valid)); error('get_limbsounders:MLSPairing','%s have different profile %ss: cannot pair them row for row.',Where,lower(Name{1})); end
end
for Name = {'Status','Quality','Convergence'}
  a = double(Working.(Name{1})(:)); b = double(G.(Name{1})(:));
  if ~isempty(a) && ~isempty(b) && ~isequaln(a(Valid),b(Valid)); error('get_limbsounders:MLSPairing','%s differ in %s on rows present in both: the two files'' screening would differ.',Where,Name{1}); end
end

%the temperature-integrated thickness from 100 hPa must agree with the product (points passing the documents' screening, >= 0.002 hPa)
Has = Valid & any(isfinite(GV),2);
BadG = mls_bad(G);
Both = ~BadT & ~BadG;
[Th,k0] = mls_hydrostatic_thickness(T,P,Both);
D = abs((GV - GV(:,k0)) - Th);
D(:,P < 0.002.*(1-1e-4)) = NaN; D(~(Both & Has)) = NaN;
Worst = max(D(:),[],'omitnan');
if Worst > 10; error('get_limbsounders:MLSPairing','MLS %s: the ML2GPH heights above 100 hPa differ from the thickness integrated from the temperatures in %s by up to %.1f m (tolerance 10 m): the files may not belong together.',datestr(DayNumber,'yyyy-mm-dd'),[N1,E1],Worst); end

%heights from the product where it has values
AltG = mls_geopotential_to_geometric(GV,Lat);
SrcG = 1 + 2.*double(BadG); SrcG(~isfinite(AltG)) = NaN; %1 the product's value at a point passing the screening rules, 3 failing them
Alt(Has,:) = AltG(Has,:); Src(Has,:) = SrcG(Has,:);
Info.FallbackRows = sum(~Has & any(isfinite(T),2)); %(profiles with a temperature but no GPH)
end

function Bad = mls_bad(W)
%the MLS data quality documents' rules for temperature (as _limb_mls.screen in the Python loader), used here only to choose
%the points of the thickness check: Status even, Convergence < 1.03, Quality > 0.2 (83 hPa and above) or > 0.9, precision > 0, 261-0.00046 hPa
P = double(W.Pressure(:))'; nP = size(W.L2gpValue,2); %(get_MLS: [levels x profiles])
Bad = repmat((P < 0.00046.*(1-1e-4)) | (P > 261.*(1+1e-4)),[nP,1]);
S = double(W.Status(:)); C = double(W.Convergence(:)); Q = double(W.Quality(:));
Thr = 0.9.*ones(1,numel(P)); Thr(P < 90) = 0.2;
Bad = Bad | repmat(~isfinite(S) | mod(S,2) == 1,[1,numel(P)]) | repmat(~(C < 1.03),[1,numel(P)]) | ~(Q > Thr) | ~(double(W.L2gpPrecision)' > 0);
end

function [Th,k0] = mls_hydrostatic_thickness(T,P,Usable)
%geopotential height (m) of every level above the 100 hPa level, from temperature T [profiles x levels] (K) at pressures P
%(hPa, decreasing): trapezoid in ln(p), integrated away from 100 hPa across usable levels only (NaN at a level that is not
%usable and beyond it, and everywhere if the 100 hPa level is not). R/g0 = R*/M0/g0 of the U.S. Standard Atmosphere 1976
%constants (as atmosphere.py). Same method as _limb_mls_height.hydrostatic_thickness in the Python loader.
if ~(P(1) > P(end)); error('get_limbsounders:MLSPairing','MLS pressure levels are not in decreasing order.'); end
[~,k0] = min(abs(log(P./100)));
if abs(P(k0)./100-1) > 1e-3; error('get_limbsounders:MLSPairing','MLS levels have no 100 hPa level.'); end
C = 8.31432e3./28.9644./9.80665;
T = double(T); OK = Usable & isfinite(T); LnP = log(P); nL = numel(P);
Th = NaN(size(T));
Th(OK(:,k0),k0) = 0; Chain = OK(:,k0);
for j=k0:1:nL-1 %upwards
  Chain = Chain & OK(:,j+1);
  Step = C.*0.5.*(T(:,j)+T(:,j+1)).*(LnP(j)-LnP(j+1));
  Th(Chain,j+1) = Th(Chain,j) + Step(Chain);
end
Chain = OK(:,k0);
for j=k0-1:-1:1 %downwards
  Chain = Chain & OK(:,j);
  Step = C.*0.5.*(T(:,j)+T(:,j+1)).*(LnP(j)-LnP(j+1));
  Th(Chain,j) = Th(Chain,j+1) - Step(Chain);
end
end

function [Alt,Src] = mls_hydrostatic_heights(T,P,Lat,Day,NDays,Bad)
%geometric heights (km) from the temperature thickness and the 100 hPa anchor table. The integration goes through every level
%with a temperature (Bad [profiles x levels]: failing the screening rules, e.g. a priori dominated), including a 100 hPa level
%that fails them, and stops at a missing temperature. Src [profiles x levels]: 2 where the integration from 100 hPa to the level
%(both ends included) uses only temperatures passing the rules, 4 where it goes through one that fails (every level of a profile
%whose 100 hPa temperature fails); NaN where there is no height. Same as _limb_mls_height.hydrostatic_heights in the Python loader.
Th = mls_hydrostatic_thickness(T,P,true(size(T)));
Clean = mls_hydrostatic_thickness(T,P,~Bad);
Alt = mls_geopotential_to_geometric(Th + mls_anchor_gph(Lat,Day,NDays),Lat);
Src = 2 + 2.*double(~isfinite(Clean)); Src(~isfinite(Alt)) = NaN;
end

function A = mls_anchor_gph(Lat,Day,NDays)
%100 hPa geopotential height (m) of the ML2GPH product: mean of the screened profiles by calendar month (rows) and 10-degree
%latitude band (columns, centres -85 ... 85), linear in latitude between centres, constant beyond the end centres, and linear in
%time between the months' values placed at the middle of each month, cyclic over the year (December to January). Day: time in
%days since 1 January 00:00 (the middle of the request day: day of year - 0.5), in a year of NDays days (365 or 366).
%Made by tests/tools/make_mls_gph_anchor_table.py of atmosgw-curate from 2,390 days of ML2GPH v06-01 and v06-02 files,
%2004 day 215 to 2011 day 74 (8,091,262 screened profiles). Against the product on those profiles: rms 133 m, 5th-95th
%percentile -203 to +234 m (with the month's value as a step: rms 138 m, -215 to +243 m).
%Regenerate when the archive is complete (the Python loader holds the same table).
Len = [31 28 31 30 31 30 31 31 30 31 30 31]; Len(2) = Len(2) + (NDays == 366);
Mid = cumsum(Len) - Len./2; Knots = [Mid(end)-NDays, Mid, Mid(1)+NDays];
Pos = interp1(Knots,-1:12,Day); Row = floor(Pos); W = Pos - Row; Lo = mod(Row,12)+1; Hi = mod(Row+1,12)+1;
Centres = -85:10:85;
AnchorGPH = [ ...
  15867.5 15879.0 15937.2 16085.0 16313.1 16504.1 16589.7 16587.4 16574.2 16571.6 16558.2 16450.2 16213.1 15966.8 15730.8 15489.6 15264.3 15168.8 ; ...
  15767.2 15804.0 15917.5 16112.3 16343.7 16514.6 16594.4 16593.2 16579.4 16577.6 16566.9 16455.4 16206.5 15957.2 15742.3 15566.4 15446.9 15407.9 ; ...
  15597.3 15654.9 15816.0 16043.8 16281.7 16463.5 16572.3 16592.9 16582.7 16580.5 16567.6 16460.5 16236.1 16022.8 15845.3 15685.6 15535.0 15466.8 ; ...
  15284.7 15376.5 15614.0 15899.7 16172.4 16376.6 16526.4 16595.4 16605.3 16604.4 16589.8 16498.3 16320.1 16148.8 16007.8 15891.2 15777.0 15725.3 ; ...
  14992.4 15099.4 15405.2 15766.2 16074.2 16295.8 16480.4 16591.3 16614.7 16616.0 16611.9 16563.4 16443.3 16302.3 16195.1 16134.0 16098.3 16085.7 ; ...
  14787.4 14894.1 15220.6 15640.8 15999.6 16256.0 16469.7 16586.6 16603.2 16605.7 16624.7 16642.1 16588.8 16481.4 16399.3 16359.0 16336.0 16326.4 ; ...
  14607.2 14719.8 15069.7 15545.3 15973.1 16272.7 16492.5 16585.1 16591.4 16594.2 16630.1 16697.9 16711.8 16626.3 16525.3 16480.1 16456.5 16443.4 ; ...
  14489.2 14599.1 14967.9 15518.3 15998.2 16291.2 16495.3 16583.2 16588.8 16591.9 16628.8 16691.3 16701.4 16615.3 16487.5 16398.1 16334.9 16303.9 ; ...
  14538.1 14639.3 15009.5 15585.0 16063.7 16327.1 16498.8 16580.0 16587.7 16590.3 16616.3 16648.5 16615.8 16488.4 16316.9 16172.5 16062.7 16019.5 ; ...
  14705.9 14820.9 15220.5 15749.3 16146.2 16359.3 16503.6 16573.2 16580.3 16581.1 16588.4 16570.8 16469.7 16289.8 16086.5 15914.7 15770.7 15707.7 ; ...
  15057.5 15163.7 15500.5 15910.3 16211.3 16387.7 16509.1 16566.6 16572.8 16572.4 16562.9 16491.9 16316.0 16103.7 15888.9 15700.8 15541.9 15474.4 ; ...
  15558.9 15610.7 15774.2 16007.4 16246.1 16430.0 16545.9 16575.0 16568.7 16566.8 16554.2 16457.3 16234.2 15994.4 15769.1 15555.4 15366.6 15288.3 ];
X = min(max(Lat,-85),85);
A = (1-W).*interp1(Centres,AnchorGPH(Lo,:),X) + W.*interp1(Centres,AnchorGPH(Hi,:),X);
A(~isfinite(Lat)) = NaN;
end

function Z = mls_geopotential_to_geometric(H,Lat)
%geometric height (km, above the geoid) from geopotential height H (m, scaled by g0 = 9.80665) at latitude Lat (degrees,
%[profiles x 1]). Mahoney's method as set out in Cooper, A. (2017), "Recommendation re a geopotential-height variable", NCAR/EOL
%Research Aviation Facility Algorithm Memorandum: gravity at the geoid ge(1+g1 sin^2)/sqrt(1-g2 sin^2), decreasing with height as
%g r^2/(r+z)^2 with r = 2/(k1-k2 sin^2); so H = (g/g0) r z/(r+z), inverted here as z = r h/(r-h), h = H g0/g.
%Constants of that memorandum (eq. 2): ge = 9.780327, g1 = 0.001931851, g2 = 0.006694380, k1 = 3.1570428706e-07, k2 = 2.1026896504e-09.
%The same as _limb_mls_height.geopotential_to_geometric in the Python loader.
G0 = 9.80665; GE = 9.780327; G1 = 0.001931851; G2 = 0.006694380; K1 = 3.1570428706e-07; K2 = 2.1026896504e-09;
S2 = sin(double(Lat).*(pi./180)).^2;
Ratio = GE.*(1+G1.*S2)./sqrt(1-G2.*S2)./G0;
R = 2./(K1-K2.*S2);
Hs = double(H)./Ratio;
Z = R.*Hs./(R-Hs);
Z(Hs >= R) = NaN;
Z = Z.*1e-3;
end