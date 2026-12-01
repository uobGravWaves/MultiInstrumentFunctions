function X = hirdls_fill_to_nan(X)
%replace the HIRDLS L2 fill value (-999, declared as _FillValue and MissingValue) with NaN
X(X == -999) = NaN;
end
