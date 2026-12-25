function [TP, VLF, LF, HF, LF_HF, f, pxx] = hrv_psd(rr, varargin)
%HRV_PSD  Frequency-domain heart rate variability from RR intervals.
%
%   [TP, VLF, LF, HF, LF_HF] = HRV_PSD(RR) estimates the power spectrum of
%   an RR-interval series (in milliseconds) and returns the power in the
%   standard bands, in ms^2:
%
%     TP      total power, all frequencies above zero up to 0.40 Hz
%     VLF     very low frequency, above 0.003 up to 0.04 Hz
%     LF      low frequency,      above 0.04  up to 0.15 Hz
%     HF      high frequency,     above 0.15  up to 0.40 Hz
%     LF_HF   LF divided by HF
%
%   A frequency that falls exactly on a limit belongs to the band below it.
%
%   The steps are:
%     1. The intervals are placed on a time axis (each at the time it ends)
%        and resampled at 4 Hz by linear interpolation.
%     2. The resampled series is detrended by removing a straight line and
%        multiplied by a Hann window.
%     3. The one-sided periodogram is computed and summed over each band.
%
%   Clean the series first (see RROUTLIER): ectopic beats and artefacts
%   add power at all frequencies.
%
%   [...] = HRV_PSD(RR, 'Segment', SECONDS) cuts the resampled series into
%   consecutive segments of the given length (for example 300 for five
%   minutes), computes the spectrum of each as above and averages the
%   spectra before the bands are summed.  A last, incomplete segment is
%   left out.  Without this option the whole recording is one segment.
%
%   [...] = HRV_PSD(RR, 'Fs', RATE) resamples at RATE hertz instead of 4.
%
%   [...] = HRV_PSD(RR, 'Interp', 'spline') resamples with a cubic spline
%   instead of straight lines.  Straight lines smooth the series and so
%   lower the power of fast rhythms, HF most of all; a spline does this
%   far less (see docs/METHODS.md).  The default, 'linear', is the method
%   of the laboratory's earlier scripts.
%
%   [TP, VLF, LF, HF, LF_HF, F, PXX] = HRV_PSD(...) also returns the
%   frequencies in Hz and the spectrum in ms^2/Hz.
%
%   All outputs are NaN when fewer than two intervals are given (four with
%   a spline), when an interval is NaN, zero or negative, or when no
%   complete segment is available.  A segment without variation (all
%   intervals equal) has no power; if every segment is like that, the four
%   powers are 0 and LF_HF is NaN.
%
%   With the default settings the result equals hrv_psd.m of the
%   laboratory's earlier scripts, which called pwelch of the Signal
%   Processing Toolbox.  This function needs no toolbox.
%
%   Example
%     rrf = rroutlier(rr);
%     [tp, vlf, lf, hf, ratio] = hrv_psd(rrf, 'Segment', 300);
%     ln_hf = log(hf);
%
%   See also RROUTLIER, HRV_SUMMARY.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

opt = hrv_options_(varargin, {'fs', 'segment', 'interp'}, {4, [], 'linear'});
fs = opt.fs;
method = opt.interp;
if ~(ischar(method) || (isstring(method) && isscalar(method))) || ...
        ~any(strcmpi(char(method), {'linear', 'spline'}))
    error('hrv:input', 'Interp must be ''linear'' or ''spline''.');
end
method = lower(char(method));
if ~isnumeric(fs) || ~isscalar(fs) || ~(fs > 0) || ~isfinite(fs)
    error('hrv:input', 'Fs must be a positive number of hertz.');
end
seglen = opt.segment;
if ~isempty(seglen) && (~isnumeric(seglen) || ~isscalar(seglen) || ~(seglen > 0) || ~isfinite(seglen))
    error('hrv:input', 'Segment must be a positive number of seconds, or [].');
end
rr = hrv_check_(rr);

TP = NaN; VLF = NaN; LF = NaN; HF = NaN; LF_HF = NaN; f = []; pxx = [];
if numel(rr) < 2 || any(~isfinite(rr)) || any(rr <= 0) || ...
        (strcmp(method, 'spline') && numel(rr) < 4)
    return
end

% 1. evenly sampled tachogram
t  = cumsum(rr / 1000);
tt = t(1):1 / fs:t(end);
if strcmp(method, 'linear')
    yy = interp1(t, rr, tt);
else
    yy = interp1(t, rr, tt, 'spline');
end

% 2-3. spectrum of each segment
if isempty(seglen)
    n = numel(yy);
    nseg = 1;
else
    n = round(seglen * fs);
    nseg = floor(numel(yy) / n);
end
if n < 2 || nseg < 1
    return
end
w = hrv_hann_(n);
U = w' * w;
nf = floor(n / 2) + 1;
acc = zeros(nf, 1);
for s = 1:nseg
    seg = yy((s - 1) * n + 1:s * n);
    x = detrend(seg);
    if max(abs(x)) <= 1e-10 * max(abs(seg))
        continue                        % no variation: only rounding error is left
    end
    X = fft(x(:) .* w, n);
    Sxx = real(X .* conj(X)) / U;
    % one-sided: every bin except zero frequency and Nyquist is doubled
    if mod(n, 2) == 0
        Sxx = [Sxx(1); 2 * Sxx(2:nf - 1); Sxx(nf)];
    else
        Sxx = [Sxx(1); 2 * Sxx(2:nf)];
    end
    acc = acc + Sxx / fs;
end
pxx = acc / nseg;
% Multiply before dividing: a frequency that falls exactly on a band limit
% (0.15 Hz with 5-minute segments, for example) is then exactly that number
% and belongs to the lower band, as stated above.
f = (0:nf - 1).' * fs / n;

% band power: sum of the spectrum times the frequency step
df = fs / n;
itp  = find(f <= 0.4);
itp  = itp(2:end);                      % leave out zero frequency
ivlf = f > 0.003 & f <= 0.04;
ilf  = f > 0.04  & f <= 0.15;
ihf  = f > 0.15  & f <= 0.4;
TP  = sum(pxx(itp))  * df;
VLF = sum(pxx(ivlf)) * df;
LF  = sum(pxx(ilf))  * df;
HF  = sum(pxx(ihf))  * df;
LF_HF = sum(pxx(ilf)) / sum(pxx(ihf));
end
