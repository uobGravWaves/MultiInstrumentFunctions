function Working = mls_fill_to_nan(Working)
%convert fill values to NaN
%mls_read returns raw values, so use the _FillValue each field declares in the file
%negative L2gpPrecision values are meaningful (a priori influence), and are kept

for Name = fieldnames(Working)'
  X = Working.(Name{1});
  if ~isnumeric(X) || isempty(X); continue; end
  for Group = {'Data Fields','Geolocation Fields'}

    %skip if the field is not in this group, or declares no fill value
    try;   Fill = h5readatt(Working.file,['/HDFEOS/SWATHS/',Working.swath,'/',Group{1},'/',Name{1}],'_FillValue');
    catch; continue; end

    %compare in the field's own class, so that single-precision fills match exactly
    Bad = (X == Fill);
    if any(Bad(:)); X = double(X); X(Bad) = NaN; Working.(Name{1}) = X; end
    break
  end
end

end
