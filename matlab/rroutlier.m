function [rrf, valid, replaced] = rroutlier(rr, varargin)
%RROUTLIER  Remove outliers and ectopic beats from an RR-interval series.
%
%   RRF = RROUTLIER(RR) cleans a series of RR intervals in milliseconds:
%
%     1. Intervals shorter than 300 ms or longer than 1800 ms are marked
%        as missing.
%     2. A moving median over 100 beats is computed, ignoring the missing
%        intervals.
%     3. Intervals that differ from the moving median by more than 20% are
%        marked as missing.  The first and the last interval are instead
%        set to the moving median, so that the series can be interpolated
%        from end to end.
%     4. Missing intervals are filled by linear interpolation between the
%        neighbouring intervals that were kept.
%
%   RRF is a column with as many intervals as RR.  NaN in RR is treated as
%   a missing interval.
%
%   Missing intervals before the first or after the last interval that was
%   kept cannot be filled and stay NaN.  With the default settings this
%   happens only when none of the first 50 or of the last 51 intervals is
%   plausible, for example when a recording starts with a stretch of noise.
%   HRV_SUMMARY leaves such ends out; to do the same by hand, use
%   RRF(~isnan(RRF)).
%
%   [RRF, VALID] = RROUTLIER(RR) also returns the fraction of intervals
%   that were kept (0 to 1).  The first and the last interval count as
%   kept.
%
%   [RRF, VALID, REPLACED] = RROUTLIER(RR) also returns a logical column
%   that is true where RRF differs from RR.
%
%   RRF = RROUTLIER(RR, 'Name', value) changes the settings:
%     'MinRR'      shortest plausible interval in ms       (default 300)
%     'MaxRR'      longest plausible interval in ms        (default 1800)
%     'Window'     length of the moving median in beats    (default 100)
%     'Threshold'  largest relative difference from the moving median
%                  (default 0.2)
%
%   With the default settings the result is identical to rroutlier.m of
%   the laboratory's earlier scripts.
%
%   Example
%     rr = load('subject01.txt');          % RR intervals in ms
%     [rrf, valid] = rroutlier(rr);
%     fprintf('%.1f%% of the beats were kept\n', 100 * valid);
%
%   See also HRV_SUMMARY, SDRR, RMSSD, HRV_PSD.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

opt = hrv_options_(varargin, ...
    {'minrr', 'maxrr', 'window', 'threshold'}, {300, 1800, 100, 0.2});
rr = hrv_check_(rr);
if ~isscalar(opt.window) || opt.window < 1 || opt.window ~= fix(opt.window)
    error('hrv:input', 'Window must be a positive whole number of beats.');
end

n = numel(rr);
y = rr;

% 1. implausible intervals
y(y < opt.minrr) = NaN;
y(y > opt.maxrr) = NaN;

% 2. moving median of the plausible intervals
m = movmedian(y, opt.window, 'omitnan');

% 3. the two ends are set to the moving median, interior beats are dropped
if isnan(y(1)),   y(1)   = m(1);   end
if isnan(y(end)), y(end) = m(end); end
if abs((y(1) - m(1)) / m(1)) > opt.threshold
    y(1) = m(1);
end
if abs((y(end) - m(end)) / m(end)) > opt.threshold
    y(end) = m(end);
end
k = (2:n - 1).';
y(k(abs((y(k) - m(k)) ./ m(k)) > opt.threshold)) = NaN;

% 4. fill the gaps; what lies outside the kept intervals stays missing
gap = isnan(y);
valid = (n - sum(gap)) / n;
rrf = y;
if sum(~gap) >= 2
    rrf = interp1(find(~gap), y(~gap), (1:n).');
end
if nargout > 2
    replaced = ~(rrf == rr);
end
end
