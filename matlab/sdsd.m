function s = sdsd(rr)
%SDSD  Standard deviation of successive differences of the RR intervals.
%
%   S = SDSD(RR) returns std(diff(RR)), in the unit of RR (milliseconds).
%   The divisor is N - 1.
%
%   See also RMSSD, SD1, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

rr = hrv_check_(rr);
s = std(diff(rr));
end
