function [alpha, alpha1, alpha2, n, F] = hrv_dfa(rr, varargin)
%HRV_DFA  Detrended fluctuation analysis of an RR-interval series.
%
%   [ALPHA, ALPHA1, ALPHA2] = HRV_DFA(RR) returns the scaling exponents of
%   detrended fluctuation analysis (Peng et al., 1995):
%
%     1. The series is integrated after its mean is removed.
%     2. The integrated series is cut into boxes of N beats.  A straight
%        line is fitted to each box and subtracted.
%     3. F(N) is the root mean square of what remains.
%     4. A scaling exponent is the slope of log F(N) against log N.
%
%     ALPHA    slope over all box sizes, 4 to 37 beats
%     ALPHA1   short-term exponent, box sizes 4 to 11 beats
%     ALPHA2   long-term exponent, box sizes 12 to 37 beats
%
%   Boxes do not overlap and start at the first beat; beats left over at
%   the end are not used.  An exponent is NaN when fewer than two of its
%   box sizes fit into the series.
%
%   [...] = HRV_DFA(RR, 'Name', value) changes the settings:
%     'Scales'   box sizes in beats, whole numbers of 3 or more (default 4:37)
%     'Alpha1'   [smallest largest] box size for ALPHA1       (default [4 11])
%     'Alpha2'   [smallest largest] box size for ALPHA2       (default [12 37])
%
%   [ALPHA, ALPHA1, ALPHA2, N, F] = HRV_DFA(...) also returns the box sizes
%   and the fluctuation F(N).
%
%   The default box sizes are those of the laboratory's earlier scripts.
%
%   Example
%     [a, a1, a2] = hrv_dfa(rroutlier(rr));
%     [a, a1, a2] = hrv_dfa(rr, 'Scales', 4:64, 'Alpha2', [12 64]);
%
%   See also HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

opt = hrv_options_(varargin, {'scales', 'alpha1', 'alpha2'}, {4:37, [4 11], [12 37]});
n = opt.scales;
if ~isnumeric(n) || isempty(n) || ~isvector(n) || any(n ~= fix(n)) || any(n < 3)
    error('hrv:input', 'Scales must be whole numbers of 3 or more.');
end
n = double(n(:));
r1 = local_range(opt.alpha1, 'Alpha1');
r2 = local_range(opt.alpha2, 'Alpha2');
x = hrv_check_(rr);

N = numel(x);
F = nan(numel(n), 1);
if all(isfinite(x))
    y = cumsum(x - mean(x));                % integrated series
    for i = 1:numel(n)
        ni = n(i);
        K = floor(N / ni);                  % number of boxes
        if K < 1
            continue
        end
        Y = reshape(y(1:K * ni), ni, K);    % one box per column
        t = (1:ni).' - (ni + 1) / 2;        % centred time within a box
        slope = (t.' * Y) / (t.' * t);
        R = Y - t * slope - mean(Y, 1);     % residual of the straight-line fit
        F(i) = sqrt(sum(R(:) .^ 2) / (K * ni));
    end
end

alpha  = local_slope(n, F, [-Inf Inf]);
alpha1 = local_slope(n, F, r1);
alpha2 = local_slope(n, F, r2);
end

function r = local_range(r, name)
if ~isnumeric(r) || numel(r) ~= 2 || ~(r(1) <= r(2))
    error('hrv:input', '%s must be [smallest largest] box size.', name);
end
r = double(r(:)).';
end

function a = local_slope(n, F, range)
use = n >= range(1) & n <= range(2) & isfinite(F) & F > 0;
if sum(use) < 2
    a = NaN;
    return
end
p = polyfit(log(n(use)), log(F(use)), 1);
a = p(1);
end
