function s = sd2(rr)
%SD2  Long-axis standard deviation of the Poincare plot.
%
%   S = SD2(RR) returns the standard deviation of the points of the
%   Poincare plot (each interval against the next one) measured along the
%   line of identity:
%
%       std( (RR(i) + RR(i+1) - mean(RR(1:end-1)) - mean(RR(2:end))) / sqrt(2) )
%
%   in the unit of RR (milliseconds).  It reflects longer-term variability.
%
%   See also SD1, SDRR, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

rr = hrv_check_(rr);
if numel(rr) < 2
    s = NaN;
    return
end
meanx = mean(rr(1:end-1));
meany = mean(rr(2:end));
d = (rr(1:end-1) + rr(2:end) - meanx - meany) / sqrt(2);
s = std(d);
end
