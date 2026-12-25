function s = sdrr(rr)
%SDRR  Standard deviation of the RR intervals (SDNN).
%
%   S = SDRR(RR) returns the standard deviation of the intervals in RR, in
%   the unit of RR (milliseconds).  The divisor is N - 1.  When RR holds
%   normal-to-normal intervals this is the index called SDNN.
%
%   Example
%     s = sdrr(rroutlier(rr));
%
%   See also SDANN, RMSSD, SDSD, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

rr = hrv_check_(rr);
s = std(rr);
end
