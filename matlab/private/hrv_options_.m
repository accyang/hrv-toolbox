function opt = hrv_options_(args, names, defaults)
%HRV_OPTIONS_  Parse name-value options.
%
%   OPT = HRV_OPTIONS_(ARGS, NAMES, DEFAULTS) returns a structure with one
%   field per entry of NAMES (lower case), filled from the name-value pairs
%   in ARGS or, failing that, from DEFAULTS.  Names are matched without
%   regard to case.  An unknown name is an error.

%   HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

opt = cell2struct(defaults(:), names(:), 1);
if mod(numel(args), 2) ~= 0
    error('hrv:input', 'Options must be given as name-value pairs.');
end
for i = 1:2:numel(args)
    name = args{i};
    if ~(ischar(name) || (isstring(name) && isscalar(name)))
        error('hrv:input', 'Option names must be text.');
    end
    key = lower(char(name));
    if ~any(strcmp(key, names))
        error('hrv:input', 'Unknown option "%s". The options are: %s.', ...
            char(name), strjoin(names, ', '));
    end
    opt.(key) = args{i + 1};
end
end
