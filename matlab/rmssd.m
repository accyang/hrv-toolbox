function r = rmssd(rr)
%RMSSD  Root mean square of successive differences of the RR intervals.
%
%   R = RMSSD(RR) returns sqrt(mean(diff(RR).^2)), in the unit of RR
%   (milliseconds).
%
%   Example
%     r = rmssd(rroutlier(rr));
%
%   See also SDSD, PNNX, SD1, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

rr = hrv_check_(rr);
r = sqrt(mean(diff(rr) .^ 2));
end
