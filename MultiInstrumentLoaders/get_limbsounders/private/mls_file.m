function [File,NFound] = mls_file(Files,Product,Like)
%newest file of a product for the day
%Product is e.g. 'L2GP-Temperature', matched against the file name only
%Like is optional: a file whose version (major and minor) must be shared
%File is a 1-element cell array, or empty if NFound is 0

%version [major minor cycle] of each file, -1 if not in the name
Version = -ones(numel(Files),3);
Keep    = false(numel(Files),1);
for iFile=1:1:numel(Files)
  [~,Name,Ext]     = fileparts(Files{iFile});
  Keep(iFile)      = contains([Name,Ext],Product) && isfile(Files{iFile});
  Version(iFile,:) = mls_version(Files{iFile});
end

if nargin > 2
  Wanted = mls_version(Like);
  Keep   = Keep & Wanted(1) >= 0 & Version(:,1) == Wanted(1) & Version(:,2) == Wanted(2);
end

Files   = Files(Keep);
Version = Version(Keep,:);
NFound  = numel(Files);

%highest version then highest cycle (06-04 > 06-03 > 05-04, c02 > c01); the first of equals
[~,Newest] = max(Version*[1e8;1e4;1]);
File = Files(Newest);

end

function Version = mls_version(File)
%version of a file, from its name
%e.g. [6 1 1] from MLS-Aura_L2GP-GPH_v06-01-c01_2007d001.he5

[~,Name,Ext] = fileparts(File);
Tokens = regexpi([Name,Ext],'_v(\d+)-(\d+)-c(\d+)_','tokens','once');
if isempty(Tokens); Version = [-1 -1 -1]; else; Version = str2double(Tokens); end

end
