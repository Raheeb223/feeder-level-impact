function download_data(root, force)
%DOWNLOAD_DATA  Fetch the two public raw datasets if they are not present.
%   1) NASA POWER hourly 2-m air temperature (T2M), Dhaka, 2023, local solar time
%   2) UCI "PGCB Hourly Generation Dataset (Bangladesh)", doi:10.24432/C59P6V
%   The exact URLs and the download date are appended to data/download_log.txt.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 2, force = false; end
dd = fullfile(root, 'data');
logf = fullfile(dd, 'download_log.txt');
nasaURL = ['https://power.larc.nasa.gov/api/temporal/hourly/point?parameters=T2M' ...
    '&community=RE&longitude=90.4125&latitude=23.8103&start=20230101&end=20231231' ...
    '&format=CSV&time-standard=LST'];
uciURL = 'https://archive.ics.uci.edu/static/public/1175/pgcb+hourly+generation+dataset+(bangladesh).zip';
nasaFile = fullfile(dd, 'nasa_power_raw.csv');
pgcbFile = fullfile(dd, 'raw_pgcb', 'PGCB_date_power_demand.xlsx');
opts = weboptions('Timeout', 300);
if force || ~exist(nasaFile, 'file')
    websave(nasaFile, nasaURL, opts);
    append_log(logf, nasaURL);
end
if force || ~exist(pgcbFile, 'file')
    if ~exist(fullfile(dd, 'raw_pgcb'), 'dir'), mkdir(fullfile(dd, 'raw_pgcb')); end
    z = fullfile(dd, 'raw_pgcb', 'pgcb.zip');
    websave(z, uciURL, opts);
    unzip(z, fullfile(dd, 'raw_pgcb'));
    append_log(logf, uciURL);
end
end

function append_log(f, url)
fid = fopen(f, 'a');
fprintf(fid, '%s  %s\n', char(datetime('now', 'TimeZone', 'UTC', 'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z''')), url);
fclose(fid);
end
