function hr = meanhr(rr)
%MEANHR  Mean heart rate of an RR-interval series.
%
%   HR = MEANHR(RR) returns the mean heart rate in beats per minute.  RR
%   holds the RR (or NN) intervals in milliseconds.  Each interval is first
%   converted to a rate, 60000 / RR, and the rates are averaged.
%
%   Example
%     hr = meanhr([800 810 790 805]);      % 74.9 beats per minute
%
%   See also SDRR, RMSSD, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

rr = hrv_check_(rr);
hr = mean(60000 ./ rr);
end
