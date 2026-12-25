function s = sd1(rr)
%SD1  Short-axis standard deviation of the Poincare plot.
%
%   S = SD1(RR) returns the standard deviation of the points of the
%   Poincare plot (each interval against the next one) measured across the
%   line of identity: std(diff(RR) / sqrt(2)), in the unit of RR
%   (milliseconds).  It reflects beat-to-beat variability and equals
%   SDSD / sqrt(2).
%
%   See also SD2, SDSD, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

rr = hrv_check_(rr);
s = std(diff(rr) / sqrt(2));
end
