function [Alt,AltSource,NHydro] = mls_heights(DayNumber,Working,GPH)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%geometric heights of MLS temperature profiles, for module_load_MLS()
%
%taken from the ML2GPH product where it has values, and otherwise integrated
%hydrostatically from the temperature, anchored at 100 hPa to a climatology
%same method as the Python loader (atmosgw-curate, _limb_mls_height.py)
%
%inputs:
%  DayNumber - Matlab datenum of the day
%  Working   - temperature file as loaded by mls_read(), fill values as NaN
%  GPH       - ML2GPH file of the same day, likewise. [] gives hydrostatic heights only
%
%outputs:
%  Alt       - height in km, [profiles x levels], NaN where there is none
%  AltSource - 1 product, 2 hydrostatic, or 3 and 4 for the same where the point
%              (or a temperature integrated through) fails the MLS screening rules
%  NHydro    - number of profiles with a temperature but no product heights
%
%[Claude] for Corwin Wright, 01/DEC/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% setup
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%mls_read gives [levels x profiles], we want [profiles x levels]
Temp    = double(Working.L2gpValue)';
Pres    = double(Working.Pressure(:))';
Lat     = double(Working.Latitude(:));
BadTemp = mls_screen(Working);

%time for the anchor climatology: middle of the day, in days since 1 January
[Year,~,~] = datevec(DayNumber);
DaysInYear = 365 + double((mod(Year,4) == 0 && mod(Year,100) ~= 0) || mod(Year,400) == 0);
Day        = date2doy(DayNumber)-0.5;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% hydrostatic heights
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%integrate through every level with a temperature, stopping at a missing one
Thickness = hydrostatic_thickness(Temp,Pres,true(size(Temp)));
Alt       = geopotential_to_geometric(Thickness + anchor_gph(Lat,Day,DaysInYear),Lat);

%source is 2 if every temperature from 100 hPa to the level passes the screening, 4 if not
Clean     = hydrostatic_thickness(Temp,Pres,~BadTemp);
AltSource = 2 + 2.*double(~isfinite(Clean));
AltSource(~isfinite(Alt)) = NaN;

NHydro = sum(any(isfinite(Temp),2));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% product heights
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~isempty(GPH)

  %check the two files belong together, row for row
  [GPHValue,HasGPH,BadGPH] = check_pairing(DayNumber,Working,GPH,Temp,Pres,BadTemp);

  %use the product for profiles where it has values
  %source is 1 at a point passing the screening, 3 if not
  AltGPH    = geopotential_to_geometric(GPHValue,Lat);
  SourceGPH = 1 + 2.*double(BadGPH);
  SourceGPH(~isfinite(AltGPH)) = NaN;

  Alt(      HasGPH,:) = AltGPH(   HasGPH,:);
  AltSource(HasGPH,:) = SourceGPH(HasGPH,:);

  NHydro = sum(~HasGPH & any(isfinite(Temp),2));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% placeholder heights in gaps
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%levels with neither a temperature nor a height get one interpolated in ln(p),
%so that the later interpolation to the height grid does not bridge the gap
Gap    = ~isfinite(Alt) & ~isfinite(Temp);
LnPres = log(Pres);
for iProf = find(any(Gap,2))'
  Known = isfinite(Alt(iProf,:));
  if sum(Known) < 2; continue; end
  Alt(iProf,Gap(iProf,:)) = interp1(fliplr(LnPres(Known)),fliplr(Alt(iProf,Known)),LnPres(Gap(iProf,:)));
end

end

function [GPHValue,HasGPH,BadGPH] = check_pairing(DayNumber,Working,GPH,Temp,Pres,BadTemp)
%check a temperature file and an ML2GPH file belong together
%GPHValue - geopotential height in m, [profiles x levels]
%HasGPH   - profiles with product heights
%BadGPH   - points failing the screening rules in the ML2GPH file

ID = 'get_limbsounders:MLSPairing';
DayString = datestr(DayNumber,'yyyy-mm-dd');
[~,Name,Ext] = fileparts(Working.file); TempName = [Name,Ext];
[~,Name,Ext] = fileparts(GPH.file);     GPHName  = [Name,Ext];
Where = sprintf('MLS %s: %s and %s',DayString,TempName,GPHName);

%same profiles and levels
GPHValue = double(GPH.L2gpValue)';
if size(GPHValue,1) ~= size(Temp,1)
  error(ID,['%s have different numbers of profiles (%d, %d): cannot pair them. ', ...
            'Use MLSHeight ''pressure'' or ''hydrostatic'', or remove the GPH file.'], ...
        Where,size(Temp,1),size(GPHValue,1));
end
if ~isequaln(double(GPH.Pressure(:)),double(Working.Pressure(:)))
  error(ID,'%s have different pressure levels.',Where);
end

%same geolocation and quality flags, on rows where the GPH geolocation is not fill
Valid = isfinite(double(GPH.Latitude(:))) & isfinite(double(GPH.Longitude(:))) & isfinite(double(GPH.Time(:)));
for Field = {'Time','Latitude','Longitude','Status','Quality','Convergence'}
  A = double(Working.(Field{1})(:));
  B = double(GPH.(    Field{1})(:));
  switch Field{1}
    case {'Time','Latitude','Longitude'}
      if ~isequaln(A(Valid),B(Valid))
        error(ID,'%s have different profile %ss: cannot pair them row for row.',Where,lower(Field{1}));
      end
    otherwise
      if ~isempty(A) && ~isempty(B) && ~isequaln(A(Valid),B(Valid))
        error(ID,'%s differ in %s on rows present in both: the two files'' screening would differ.',Where,Field{1});
      end
  end
end

%thickness above 100 hPa integrated from the temperature must match the product to 10 m,
%at points passing the screening in both files and at pressures of 0.002 hPa or more
HasGPH = Valid & any(isfinite(GPHValue),2);
BadGPH = mls_screen(GPH);
Both   = ~BadTemp & ~BadGPH;
[Thickness,i100] = hydrostatic_thickness(Temp,Pres,Both);
Difference = abs((GPHValue - GPHValue(:,i100)) - Thickness);
Difference(:,Pres < 0.002.*(1-1e-4)) = NaN;
Difference(~(Both & HasGPH))         = NaN;
Worst = max(Difference(:),[],'omitnan');
if Worst > 10
  error(ID,['MLS %s: the ML2GPH heights above 100 hPa differ from the thickness integrated from the ', ...
            'temperatures in %s by up to %.1f m (tolerance 10 m): the files may not belong together.'], ...
        DayString,TempName,Worst);
end

end

function Bad = mls_screen(File)
%points failing the MLS screening rules for temperature
%rules of the MLS data quality documents, as _limb_mls.screen in the Python loader:
%Status even, Convergence < 1.03, Quality > 0.2 (83 hPa and above) or > 0.9,
%precision > 0, pressure 261-0.00046 hPa
%used only for AltSource and the pairing check: no data are removed
%Bad is [profiles x levels]

Pres   = double(File.Pressure(:))';
Status = double(File.Status(:));
NProfs = size(File.L2gpValue,2);
NLevs  = numel(Pres);

MinQuality = 0.9.*ones(1,NLevs); MinQuality(Pres < 90) = 0.2;

Bad =       repmat(Pres < 0.00046.*(1-1e-4) | Pres > 261.*(1+1e-4),[NProfs,1]);
Bad = Bad | repmat(~isfinite(Status) | mod(Status,2) == 1,         [1,NLevs]);
Bad = Bad | repmat(~(double(File.Convergence(:)) < 1.03),          [1,NLevs]);
Bad = Bad | ~(double(File.Quality(:))     > MinQuality);
Bad = Bad | ~(double(File.L2gpPrecision)' > 0);

end

function [Thickness,i100] = hydrostatic_thickness(Temp,Pres,Usable)
%geopotential height above the 100 hPa level, from temperature
%Temp is [profiles x levels] in K, Pres in hPa and decreasing, Thickness in m
%trapezoid in ln(p), away from 100 hPa across usable levels only: NaN at a level
%that is not usable and beyond it, and everywhere if the 100 hPa level is not
%R/g0 from the U.S. Standard Atmosphere 1976 constants (R*, M0, g0)

ID = 'get_limbsounders:MLSPairing';
if ~(Pres(1) > Pres(end)); error(ID,'MLS pressure levels are not in decreasing order.'); end
[~,i100] = min(abs(log(Pres./100)));
if abs(Pres(i100)./100-1) > 1e-3; error(ID,'MLS levels have no 100 hPa level.'); end

ROverG = 8.31432e3./28.9644./9.80665;
LnPres = log(Pres);
NLevs  = numel(Pres);
Ok     = Usable & isfinite(Temp);

Thickness = NaN(size(Temp));
Thickness(Ok(:,i100),i100) = 0;

%upwards
Chain = Ok(:,i100);
for iLev=i100:1:NLevs-1
  Chain = Chain & Ok(:,iLev+1);
  Step  = ROverG.*0.5.*(Temp(:,iLev)+Temp(:,iLev+1)).*(LnPres(iLev)-LnPres(iLev+1));
  Thickness(Chain,iLev+1) = Thickness(Chain,iLev) + Step(Chain);
end

%downwards
Chain = Ok(:,i100);
for iLev=i100-1:-1:1
  Chain = Chain & Ok(:,iLev);
  Step  = ROverG.*0.5.*(Temp(:,iLev)+Temp(:,iLev+1)).*(LnPres(iLev)-LnPres(iLev+1));
  Thickness(Chain,iLev) = Thickness(Chain,iLev+1) - Step(Chain);
end

end

function Anchor = anchor_gph(Lat,Day,DaysInYear)
%100 hPa geopotential height climatology
%mean 100 hPa geopotential height (m) of the ML2GPH product, by calendar month (rows)
%and 10-degree latitude band (columns, centres -85 to 85)
%linear in latitude between centres and constant beyond the end ones
%linear in time between mid-months, cyclic over the year. Day is in days since 1 January 00:00
%
%made by tests/tools/make_mls_gph_anchor_table.py of atmosgw-curate from ML2GPH v06-01 and v06-02,
%2004 day 215 to 2011 day 74. rms 133 m against the product. The Python loader holds the same table

%position of the day between mid-months
MonthLength = [31 28 31 30 31 30 31 31 30 31 30 31]; MonthLength(2) = MonthLength(2) + (DaysInYear == 366);
MidMonth    = cumsum(MonthLength) - MonthLength./2;
Position    = interp1([MidMonth(end)-DaysInYear, MidMonth, MidMonth(1)+DaysInYear],-1:12,Day);
Before      = floor(Position);
Weight      = Position - Before;
MonthBefore = mod(Before,  12)+1;
MonthAfter  = mod(Before+1,12)+1;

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

LatClamped = min(max(Lat,-85),85);
Anchor = (1-Weight).*interp1(Centres,AnchorGPH(MonthBefore,:),LatClamped) ...
       +    Weight .*interp1(Centres,AnchorGPH(MonthAfter, :),LatClamped);
Anchor(~isfinite(Lat)) = NaN;

end

function Height = geopotential_to_geometric(GeopHeight,Lat)
%geopotential height to geometric height
%GeopHeight in m (scaled by g0 = 9.80665), Lat in degrees [profiles x 1], Height in km above the geoid
%
%Mahoney's method, with the constants of eq. 2 of Cooper, A. (2017), "Recommendation re a
%geopotential-height variable", NCAR/EOL Research Aviation Facility Algorithm Memorandum
%gravity at the geoid is ge(1+g1 sin^2)/sqrt(1-g2 sin^2), falling with height as r^2/(r+z)^2
%where r = 2/(k1-k2 sin^2), so H = (g/g0) r z/(r+z). Inverted here as z = r h/(r-h), h = H g0/g

g0 = 9.80665; ge = 9.780327; g1 = 0.001931851; g2 = 0.006694380;
k1 = 3.1570428706e-07; k2 = 2.1026896504e-09;

Sin2   = sin(double(Lat).*(pi./180)).^2;
Ratio  = ge.*(1+g1.*Sin2)./sqrt(1-g2.*Sin2)./g0;
Radius = 2./(k1-k2.*Sin2);
Scaled = double(GeopHeight)./Ratio;

Height = Radius.*Scaled./(Radius-Scaled);
Height(Scaled >= Radius) = NaN;
Height = Height.*1e-3;

end
