function Data = module_load_pwdata(Data,Settings,InstInfo)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%module to add Hindley23 planetary waves to raw data already loaded:
%Temp_PW [profiles x levels x 9] from the saved fits of atmosgw.curate
%(see private/pw_saved_waves.m) and Temp_Residual = Temp - sum of Temp_PW,
%in place of Temp
%
%waves are given only where the temperature passes get_limbsounders' outlier
%test, and only for profiles inside the time range (so no fits are needed for
%the days read around it)
%
%Corwin Wright, c.wright@bath.ac.uk, 05/NOV/2023
%2026/12/15 [Claude] rewritten for curate's PWfits netCDF (old _PWs_ .mat files retired)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%times of the profiles kept by the time range only
PWTime = NaN(size(Data.Time));
InTime = inrange(mean(Data.Time,2,'omitnan'),Settings.TimeRange);
PWTime(InTime,:) = Data.Time(InTime,:);

%waves at each point
Data.Temp_PW = pw_saved_waves(Data.Lat,Data.Lon,Data.Alt,PWTime,Settings.Instrument,InstInfo.PWPath,Settings.MLSHeight);

%only where the temperature is kept
TempOk = isfinite(Data.Temp);
if Settings.KeepOutliers == 0; TempOk = TempOk & Data.Temp >= 100 & ~(Data.Temp > 400 & Data.Alt < 100); end
Data.Temp_PW(repmat(~TempOk,[1,1,size(Data.Temp_PW,3)])) = NaN;

%residual in place of temperature
Data.Temp_Residual = Data.Temp - sum(Data.Temp_PW,3);
Data = rmfield(Data,'Temp');

return

end
