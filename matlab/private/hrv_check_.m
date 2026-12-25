function rr = hrv_check_(rr)
%HRV_CHECK_  Validate an RR-interval series and return it as a double column.

%   HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

if ~(isnumeric(rr) || islogical(rr)) || ~isreal(rr) || ~isvector(rr) || isempty(rr)
    error('hrv:input', 'RR must be a real numeric vector of intervals in milliseconds.');
end
rr = double(rr(:));
end
