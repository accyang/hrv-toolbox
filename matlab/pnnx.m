function p = pnnx(rr, x)
%PNNX  Percentage of successive RR intervals that differ by more than X ms.
%
%   P = PNNX(RR, X) returns the percentage (0 to 100) of the successive
%   differences of RR whose absolute value is greater than X.  RR and X are
%   in milliseconds.  PNNX(RR, 50) is pNN50 and PNNX(RR, 20) is pNN20.
%   X defaults to 50.  P is NaN if RR contains NaN.
%
%   Example
%     pnn50 = pnnx(rroutlier(rr), 50);
%
%   See also RMSSD, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

if nargin < 2 || isempty(x)
    x = 50;
end
if ~isnumeric(x) || ~isscalar(x) || ~(x >= 0)
    error('hrv:input', 'X must be a number of milliseconds, 0 or larger.');
end
rr = hrv_check_(rr);
d = abs(diff(rr));
if any(isnan(d))
    p = NaN;                            % undefined, as for the other indices
else
    p = sum(d > x) / numel(d) * 100;
end
end
