function T = batch_rr_files(pattern, outfile, varargin)
%BATCH_RR_FILES  HRV indices of every RR file that matches a pattern.
%
%   T = BATCH_RR_FILES(PATTERN) reads each file that matches PATTERN, for
%   example 'data/*.txt', computes HRV_SUMMARY and returns a table with one
%   row per file.  A file holds one recording as plain text: one RR
%   interval in milliseconds per line.
%
%   T = BATCH_RR_FILES(PATTERN, OUTFILE) also writes the table to OUTFILE
%   as comma-separated values.
%
%   T = BATCH_RR_FILES(PATTERN, OUTFILE, 'Name', value, ...) passes the
%   options on to HRV_SUMMARY, for example 'Segment', 300.  Use [] for
%   OUTFILE to pass options without writing a file.
%
%   Example
%     T = batch_rr_files('holter/*.txt', 'hrv_results.csv', 'Segment', 300);

%   HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

if nargin < 2
    outfile = [];
end
addpath(fileparts(fileparts(mfilename('fullpath'))));

files = dir(pattern);
files = files(~[files.isdir]);
if isempty(files)
    error('batch_rr_files:nofiles', 'No file matches "%s".', pattern);
end

rows = cell(numel(files), 1);
for i = 1:numel(files)
    rr = load(fullfile(files(i).folder, files(i).name));
    s = hrv_summary(rr(:, 1), varargin{:});
    rows{i} = [{files(i).name}; struct2cell(s)].';
end
names = [{'file'}; fieldnames(s)].';
T = cell2table(vertcat(rows{:}), 'VariableNames', names);

if ~isempty(outfile)
    writetable(T, outfile);
end
end
