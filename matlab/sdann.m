function s = sdann(rr, seglen)
%SDANN  Standard deviation of the 5-minute averages of the RR intervals.
%
%   S = SDANN(RR) divides the recording into consecutive segments of 300
%   seconds, averages the RR intervals of each segment and returns the
%   standard deviation of those averages, in the unit of RR (milliseconds).
%   It is meant for long recordings such as 24-hour Holter monitoring.
%
%   Time runs from the start of the first interval; an interval belongs to
%   the segment in which it ends.  Only complete segments are used: beats
%   after the last full 300 seconds are left out.  S is NaN when the
%   recording holds fewer than two complete segments.
%
%   S = SDANN(RR, SEGLEN) uses segments of SEGLEN seconds.
%
%   See also SDRR, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

if nargin < 2 || isempty(seglen)
    seglen = 300;
end
if ~isnumeric(seglen) || ~isscalar(seglen) || ~(seglen > 0) || ~isfinite(seglen)
    error('hrv:input', 'SEGLEN must be a positive number of seconds.');
end
rr = hrv_check_(rr);

t = cumsum(rr / 1000);                  % time at which each interval ends
nseg = floor(t(end) / seglen);          % complete segments
if ~(nseg >= 2)
    s = NaN;
    return
end
seg = ceil(t / seglen);                 % segment of each interval
keep = seg >= 1 & seg <= nseg;
total = accumarray(seg(keep), rr(keep), [nseg 1]);
count = accumarray(seg(keep), 1, [nseg 1]);
m = total ./ count;                     % NaN for a segment without beats
s = std(m(~isnan(m)));
if sum(~isnan(m)) < 2
    s = NaN;
end
end
