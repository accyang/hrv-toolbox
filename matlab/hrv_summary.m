function s = hrv_summary(rr, varargin)
%HRV_SUMMARY  Standard heart rate variability indices of one RR series.
%
%   S = HRV_SUMMARY(RR) cleans a series of RR intervals in milliseconds
%   with RROUTLIER and returns a structure of indices computed from the
%   cleaned series:
%
%     Recording
%       n          number of intervals analysed
%       duration   their total length in seconds
%       valid      fraction of the intervals of RR kept by RROUTLIER (0 to 1)
%     Time domain (ms unless noted)
%       meanhr     mean heart rate, beats per minute        (MEANHR)
%       meanrr     mean interval, also called AVNN
%       sdnn       standard deviation of the intervals      (SDRR)
%       sdann      SD of the 5-minute averages              (SDANN)
%       rmssd      root mean square of successive differences (RMSSD)
%       sdsd       SD of successive differences             (SDSD)
%       pnn20      % of successive differences above 20 ms  (PNNX)
%       pnn50      % of successive differences above 50 ms  (PNNX)
%     Poincare plot (ms)
%       sd1, sd2   short- and long-axis SD                  (SD1, SD2)
%       sd1_sd2    their ratio
%     Frequency domain (ms^2 unless noted)                  (HRV_PSD)
%       tp, vlf, lf, hf   total, very low, low and high frequency power
%       lf_hf      LF divided by HF
%       lfnu, hfnu LF and HF as a percentage of LF + HF
%     Detrended fluctuation analysis                        (HRV_DFA)
%       alpha, alpha1, alpha2
%     Entropy (needs the msentropy toolbox; NaN without it)
%       sampen     sample entropy, m = 2, r = 0.15
%       mse_1_5    mean multiscale entropy over scales 1 to 5
%       mse_6_10   mean multiscale entropy over scales 6 to 10
%
%   Intervals at the start or the end of RR that RROUTLIER could not fill
%   (a recording that begins or ends with a stretch of noise) are left out
%   of the analysis, so n can be smaller than the number of intervals in
%   RR.  Look at valid before using the indices.
%
%   S = HRV_SUMMARY(RR, 'Name', value) changes the settings:
%     'Clean'     true (default) or false.  With false RR is analysed as
%                 given and valid is NaN.
%     'Segment'   segment length in seconds for the spectrum, for example
%                 300; see HRV_PSD.  Default [], the whole recording.
%     'Interp'    'linear' (default) or 'spline': how the series is
%                 resampled for the spectrum; see HRV_PSD.
%
%   To tabulate several recordings, collect the structures in an array and
%   use STRUCT2TABLE; see examples/batch_rr_files.m.
%
%   Example
%     rr = load('subject01.txt');          % RR intervals in ms
%     s = hrv_summary(rr, 'Segment', 300);
%     fprintf('SDNN %.1f ms, RMSSD %.1f ms, LF/HF %.2f\n', s.sdnn, s.rmssd, s.lf_hf);
%
%   See also RROUTLIER, HRV_PSD, HRV_DFA, SDANN.

%   HRV toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

opt = hrv_options_(varargin, {'clean', 'segment', 'interp'}, {true, [], 'linear'});
if ~isscalar(opt.clean) || ~(islogical(opt.clean) || (isnumeric(opt.clean) && any(opt.clean == [0 1])))
    error('hrv:input', 'Clean must be true or false.');
end
rr = hrv_check_(rr);

if opt.clean
    [x, valid] = rroutlier(rr);
    filled = find(~isnan(x));
    if ~isempty(filled)
        x = x(filled(1):filled(end));   % ends that could not be filled are left out
    end
else
    x = rr;
    valid = NaN;
end

s = struct();
s.n        = numel(x);
s.duration = sum(x) / 1000;
s.valid    = valid;

s.meanhr = meanhr(x);
s.meanrr = mean(x);
s.sdnn   = sdrr(x);
s.sdann  = sdann(x);
s.rmssd  = rmssd(x);
s.sdsd   = sdsd(x);
s.pnn20  = pnnx(x, 20);
s.pnn50  = pnnx(x, 50);

s.sd1     = sd1(x);
s.sd2     = sd2(x);
s.sd1_sd2 = s.sd1 / s.sd2;

[s.tp, s.vlf, s.lf, s.hf, s.lf_hf] = hrv_psd(x, 'Segment', opt.segment, 'Interp', opt.interp);
s.lfnu = 100 * s.lf / (s.lf + s.hf);
s.hfnu = 100 * s.hf / (s.lf + s.hf);

[s.alpha, s.alpha1, s.alpha2] = hrv_dfa(x);

s.sampen   = NaN;
s.mse_1_5  = NaN;
s.mse_6_10 = NaN;
if exist('msentropy', 'file') == 2 && all(isfinite(x))
    try
        e = msentropy(x, 2, 0.15, 10);
        if isnumeric(e) && numel(e) == 10
            e = e(:);
            s.sampen   = e(1);
            s.mse_1_5  = local_mean(e(1:5));
            s.mse_6_10 = local_mean(e(6:10));
        end
    catch
        % another function called msentropy is on the path: leave NaN
    end
end
end

function m = local_mean(v)
v = v(isfinite(v));
if isempty(v)
    m = NaN;
else
    m = mean(v);
end
end
