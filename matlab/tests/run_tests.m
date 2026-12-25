function nfail = run_tests()
%RUN_TESTS  Self-test of the HRV toolbox (MATLAB).
%
%   RUN_TESTS runs every check, prints one line per group and raises an
%   error if any check fails.  NFAIL = RUN_TESTS returns the number of
%   failed groups instead of raising an error.
%
%   The reference values in testdata/reference.json were computed with the
%   laboratory's earlier scripts, so passing these tests means this release
%   reproduces their numbers.

%   HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
td = fullfile(fileparts(fileparts(here)), 'testdata');

nfail = 0;
ntotal = 0;
close_to = @(a, b, tol) all(abs(a(:) - b(:)) <= tol * max(1, abs(b(:))));

% ---- 1. Reference values from the earlier scripts ------------------------
ref = jsondecode(fileread(fullfile(td, 'reference.json')));
bad = 0;
worst = 0;
nvalues = 0;
for c = 1:numel(ref.cases)
    k = ref.cases(c);
    rr = load_signal(td, k.signal);
    want_clean = load_signal(td, k.cleaned);
    [rrf, valid] = rroutlier(rr);
    s = hrv_summary(rr);
    ok = isequal(size(rrf), [k.n 1]) && close_to(rrf, want_clean, 1e-12) && sum(~(rrf == rr)) == k.changed;
    keys = fieldnames(k.expected);
    for q = 1:numel(keys)
        want = str2double(k.expected.(keys{q}));
        got = s.(keys{q});
        d = abs(got - want) / max(1, abs(want));
        worst = max(worst, d);
        nvalues = nvalues + 1;
        ok = ok && d <= 1e-10;
    end
    ok = ok && valid == s.valid;
    if ~ok
        bad = bad + 1;
        fprintf('   reference case %s differs\n', k.signal);
    end
end
[nfail, ntotal] = report(nfail, ntotal, bad == 0, ...
    sprintf('reference values, %d signals, %d indices (largest relative difference %.1e)', ...
    numel(ref.cases), nvalues, worst));

% ---- 2. Time domain and Poincare plot on a series worked out by hand -----
rr = [800 850 780 820];                 % successive differences 50, -70, 40
ok = close_to(meanhr(rr), (75 + 60000 / 850 + 60000 / 780 + 60000 / 820) / 4, 1e-13) && ...
     close_to(sdrr(rr), sqrt(2675 / 3), 1e-13) && ...
     close_to(rmssd(rr), sqrt(3000), 1e-13) && ...
     close_to(sdsd(rr), sqrt(13300 / 3), 1e-13) && ...
     close_to(pnnx(rr, 50), 100 / 3, 1e-13) && pnnx(rr, 20) == 100 && pnnx(rr) == pnnx(rr, 50) && ...
     pnnx(rr, 70) == 0 && ...
     close_to(sd1(rr), sqrt(13300 / 6), 1e-13) && ...
     close_to(sd2(rr), sqrt(950 / 3), 1e-13) && ...
     close_to(sd1(rr), sdsd(rr) / sqrt(2), 1e-13);
ok = ok && isequal(sdrr(rr'), sdrr(rr)) && isnan(rmssd(800)) && isnan(sd2(800)) && isnan(pnnx(800, 50)) && ...
     meanhr(800) == 75;
gap = [800 NaN 820 810];                % a missing interval: undefined
ok = ok && isnan(pnnx(gap, 50)) && isnan(pnnx(gap, 0)) && isnan(rmssd(gap)) && isnan(sdrr(gap));
[nfail, ntotal] = report(nfail, ntotal, ok, 'time-domain and Poincare indices on a hand-computed series');

% ---- 3. Cleaning ----------------------------------------------------------
rr = 800 * ones(300, 1);
rr([50 100 150]) = [1600 200 2000];     % doubled beat, too short, too long
rr(200) = NaN;                          % missing
rr(1) = 2500; rr(300) = 100;            % bad ends
[rrf, valid, replaced] = rroutlier(rr);
ok = isequal(rrf, 800 * ones(300, 1)) && valid == 296 / 300 && ...
     isequal(find(replaced)', [1 50 100 150 200 300]) && iscolumn(rroutlier(rr'));
ramp = (800:10:1190)';                  % 40 beats, all within 20% of their median
bad = ramp; bad(10) = 2000;
ok = ok && isequal(rroutlier(ramp), ramp) && isequal(rroutlier(bad), ramp);
slow = 2000 * ones(50, 1);              % slower than the default upper limit
[r1, v1] = rroutlier(slow);
[r2, v2] = rroutlier(slow, 'MaxRR', 2500);
ok = ok && all(isnan(r1)) && v1 == 0 && isequal(r2, slow) && v2 == 1;
step = 800 * ones(60, 1); step(30) = 900;       % 12.5% above the median
[~, v3] = rroutlier(step);
[r4, v4] = rroutlier(step, 'Threshold', 0.1);
ok = ok && v3 == 1 && v4 == 59 / 60 && r4(30) == 800;
[r5, v5] = rroutlier(step, 'Window', 5, 'MinRR', 850);  % only the 900 ms beat is plausible
ok = ok && r5(30) == 900 && sum(isnan(r5)) == 59 && v5 == 1 / 60;
% ends that cannot be filled stay missing
base = 800 + 10 * sin((1:300)' / 5);
head = base; head(1:60) = 2000;         % no plausible interval near the start
[r6, v6] = rroutlier(head);
tail = base; tail(241:300) = 100;       % ... and near the end
[r7, v7] = rroutlier(tail);
short = base; short(1:40) = 2000;       % 40 beats: the start can still be filled
[r8, v8] = rroutlier(short);
ok = ok && all(isnan(r6(1:60))) && isequal(r6(61:300), base(61:300)) && v6 == 240 / 300 && ...
     all(isnan(r7(241:300))) && isequal(r7(1:240), base(1:240)) && v7 == 240 / 300 && ...
     all(isfinite(r8)) && v8 == 261 / 300 && rroutlier(800) == 800;
[nfail, ntotal] = report(nfail, ntotal, ok, 'rroutlier: range, ectopic beats, ends, missing values, options');

% ---- 4. SDANN -------------------------------------------------------------
% Seven blocks of exactly 300 s, each with a constant interval.  The
% intervals are multiples of 125 ms, so the time axis is exact.
vals = [500 750 1000 1250 1500 625 2000];
rr = [];
for v = vals
    rr = [rr; v * ones(300000 / v, 1)]; %#ok<AGROW>
end
ok = close_to(sdann(rr), std(vals), 1e-13) && close_to(sdann(rr, 150), std([vals vals]), 1e-13) && ...
     isnan(sdann(rr(1:600))) && isnan(sdann(800 * ones(100, 1))) && ...
     close_to(sdann([rr; 1000 * ones(100, 1)]), std(vals), 1e-13);   % an incomplete last segment is left out
[nfail, ntotal] = report(nfail, ntotal, ok, 'sdann on blocks of known length');

% ---- 5. Frequency domain ---------------------------------------------------
% An interval series that oscillates at 0.10 Hz with an amplitude of 30 ms
% has a power of 30^2 / 2 = 450 ms^2, all of it in the LF band.  Linear
% interpolation of the tachogram attenuates it by about 4%.
rr = sinus_rr(1400, 800, 30, 0.10);
[tp, vlf, lf, hf, ratio, f, pxx] = hrv_psd(rr);
ok = abs(lf - 450) / 450 < 0.06 && lf / tp > 0.99 && hf < 1 && vlf < 1 && close_to(ratio, lf / hf, 1e-9);
t = cumsum(rr / 1000);
N = numel(t(1):0.25:t(end));            % points of the 4 Hz tachogram
ok = ok && f(1) == 0 && numel(f) == floor(N / 2) + 1 && numel(pxx) == numel(f) && ...
     close_to(f(2), 4 / N, 1e-12) && ...
     close_to(sum(pxx(f > 0 & f <= 0.4)) * (4 / N), tp, 1e-12);
rr2 = sinus_rr(1400, 800, 20, 0.25);
[~, ~, lf2, hf2] = hrv_psd(rr2);
ok = ok && hf2 > 100 && hf2 < 200 && lf2 < 1;           % 0.25 Hz falls in the HF band
[~, ~, lf3] = hrv_psd(rr, 'Segment', 300);
[~, ~, lf4] = hrv_psd(rr, 'Fs', 2);
ok = ok && abs(lf3 - lf) / lf < 0.10 && abs(lf4 - lf) / lf < 0.05;
% A spline follows fast rhythms better than straight lines: 0.25 Hz at 20 ms is 200 ms^2.
[~, ~, ~, hf5] = hrv_psd(rr2, 'Interp', 'spline');
[~, ~, lf5] = hrv_psd(rr, 'Interp', 'spline');
ok = ok && abs(hf5 - 200) / 200 < 0.03 && hf5 > hf2 && abs(lf5 - 450) / 450 < 0.01;
z1 = hrv_psd([800 810 790], 'Interp', 'spline');        % too few intervals for a spline
z2 = hrv_psd([800 810 0 790 805]);                      % an interval of zero
ok = ok && isnan(z1) && isnan(z2);
[t1, v1, l1, h1, q1] = hrv_psd(800);                    % one interval
[t2, ~, ~, ~, ~, f2, p2] = hrv_psd(rr(1:100), 'Segment', 300);   % shorter than one segment
ok = ok && all(isnan([t1 v1 l1 h1 q1 t2])) && isempty(f2) && isempty(p2);
% With 5-minute segments at 4 Hz, 0.04, 0.15 and 0.40 Hz are frequencies of
% the spectrum.  Each belongs to the band below it.
long = load_signal(td, 'rr_clean_3000.txt');
[tp8, vlf8, lf8, hf8, ~, f8, p8] = hrv_psd(long, 'Segment', 300);
ok = ok && numel(f8) == 601 && f8(13) == 0.04 && f8(46) == 0.15 && f8(121) == 0.4 && ...
     close_to(vlf8, sum(p8(2:13)) / 300, 1e-12) && close_to(lf8, sum(p8(14:46)) / 300, 1e-12) && ...
     close_to(hf8, sum(p8(47:121)) / 300, 1e-12) && close_to(tp8, sum(p8(2:121)) / 300, 1e-12);
for cfg = [60 120 600 300; 4 2 4 8]     % segment length in s; resampling rate in Hz
    [~, ~, ~, ~, ~, f9] = hrv_psd(long, 'Segment', cfg(1), 'Fs', cfg(2));
    for edge = [0.04 0.15 0.4]
        k = round(edge * cfg(1));
        if abs(edge * cfg(1) - k) < 1e-9
            ok = ok && f9(k + 1) == edge;
        end
    end
end
% a series without variation has no power
flat = 800 * ones(600, 1);
[t3, v3, l3, h3, q3] = hrv_psd(flat);
[t4, v4, l4, h4, q4] = hrv_psd(flat, 'Segment', 60);
[t5, ~, ~, h5, q5] = hrv_psd(flat, 'Interp', 'spline');
ok = ok && isequal([t3 v3 l3 h3 t4 v4 l4 h4 t5 h5], zeros(1, 10)) && all(isnan([q3 q4 q5]));
mixed = [rr(1:700); 800 * ones(700, 1)];                % a flat stretch only lowers the average
[~, ~, l6] = hrv_psd(mixed, 'Segment', 120);
[~, ~, l7] = hrv_psd(rr(1:700), 'Segment', 120);
ok = ok && l6 > 0 && l6 < l7;
[nfail, ntotal] = report(nfail, ntotal, ok, 'hrv_psd: sinusoids of known power, bands, segments, resampling rate, spline');

% ---- 6. Detrended fluctuation analysis -------------------------------------
u = lcg(4000) - 0.5;                    % uncorrelated values
[a, a1, a2, nn, F] = hrv_dfa(u);
[aw, aw1, aw2] = hrv_dfa(cumsum(u));    % random walk
ok = a > 0.40 && a < 0.65 && aw > 1.40 && aw < 1.60 && aw1 > 1.2 && aw2 > 1.3 && ...
     isequal(nn, (4:37)') && isequal(size(F), [34 1]) && all(F > 0);
% F(n) against a straight-line fit of every box, one box at a time
x = u(1:500);
y = cumsum(x - mean(x));
worst = 0;
for ni = [4 7 16 37]
    K = floor(500 / ni);
    ss = 0;
    for b = 1:K
        seg = y((b - 1) * ni + 1:b * ni);
        p = polyfit((1:ni)', seg, 1);
        ss = ss + sum((seg - polyval(p, (1:ni)')) .^ 2);
    end
    [~, ~, ~, ~, Fi] = hrv_dfa(x, 'Scales', ni);
    worst = max(worst, abs(Fi - sqrt(ss / (K * ni))) / Fi);
end
ok = ok && worst < 1e-9;
[b, b1, b2] = hrv_dfa(u, 'Scales', 4:64, 'Alpha1', [4 16], 'Alpha2', [16 64]);
ok = ok && all(isfinite([b b1 b2])) && close_to(a1, slope_of(nn, F, 4, 11), 1e-12) && close_to(a2, slope_of(nn, F, 12, 37), 1e-12);
[c, c1, c2] = hrv_dfa(u(1:10));         % too short for the long-term exponent
ok = ok && isfinite(c1) && isnan(c2) && isfinite(c);
[nfail, ntotal] = report(nfail, ntotal, ok, 'hrv_dfa: white noise, random walk, box-by-box fit, options');

% ---- 7. Summary --------------------------------------------------------------
rr = load_signal(td, 'rr_artefact_3000.txt');
s = hrv_summary(rr);
x = rroutlier(rr);
names = {'n'; 'duration'; 'valid'; 'meanhr'; 'meanrr'; 'sdnn'; 'sdann'; 'rmssd'; 'sdsd'; 'pnn20'; 'pnn50'; ...
         'sd1'; 'sd2'; 'sd1_sd2'; 'tp'; 'vlf'; 'lf'; 'hf'; 'lf_hf'; 'lfnu'; 'hfnu'; 'alpha'; 'alpha1'; 'alpha2'; ...
         'sampen'; 'mse_1_5'; 'mse_6_10'};
[tp, vlf, lf, hf, ratio] = hrv_psd(x);
[a, a1, a2] = hrv_dfa(x);
ok = isequal(fieldnames(s), names) && s.n == 3000 && close_to(s.duration, sum(x) / 1000, 1e-12) && ...
     s.meanhr == meanhr(x) && s.meanrr == mean(x) && s.sdnn == sdrr(x) && s.sdann == sdann(x) && ...
     s.rmssd == rmssd(x) && s.sdsd == sdsd(x) && s.pnn20 == pnnx(x, 20) && s.pnn50 == pnnx(x, 50) && ...
     s.sd1 == sd1(x) && s.sd2 == sd2(x) && s.sd1_sd2 == sd1(x) / sd2(x) && ...
     isequal([s.tp s.vlf s.lf s.hf s.lf_hf], [tp vlf lf hf ratio]) && ...
     close_to(s.lfnu + s.hfnu, 100, 1e-12) && close_to(s.lfnu, 100 * lf / (lf + hf), 1e-12) && ...
     isequal([s.alpha s.alpha1 s.alpha2], [a a1 a2]);
raw = hrv_summary(rr, 'Clean', false);
seg = hrv_summary(rr, 'Segment', 300);
[tps, ~, lfs] = hrv_psd(x, 'Segment', 300);
ok = ok && isnan(raw.valid) && raw.sdnn == sdrr(rr) && seg.tp == tps && seg.lf == lfs && seg.sdnn == s.sdnn;
% a recording that starts with noise: the part that cannot be cleaned is left out
noisy = load_signal(td, 'rr_clean_3000.txt');
noisy(1:80) = 2500;
kept = rroutlier(noisy);
kept = kept(~isnan(kept));
head = hrv_summary(noisy);
same = hrv_summary(kept, 'Clean', false);
ok = ok && head.n == 2920 && numel(kept) == 2920 && head.valid == 2920 / 3000 && ...
     head.duration == same.duration && head.sdnn == same.sdnn && head.rmssd == same.rmssd && ...
     head.pnn50 == same.pnn50 && head.hf == same.hf && head.alpha1 == same.alpha1;
flat = hrv_summary(800 * ones(600, 1));
ok = ok && flat.sdnn == 0 && flat.tp == 0 && isnan(flat.lf_hf) && isnan(flat.lfnu) && isnan(flat.sd1_sd2) && isnan(flat.alpha1);
if exist('msentropy', 'file') == 2
    e = msentropy(x, 2, 0.15, 10);
    ok = ok && s.sampen == e(1) && close_to(s.mse_1_5, mean(e(1:5)), 1e-12) && close_to(s.mse_6_10, mean(e(6:10)), 1e-12);
    label = 'hrv_summary (with the msentropy toolbox)';
else
    ok = ok && isnan(s.sampen) && isnan(s.mse_1_5) && isnan(s.mse_6_10);
    label = 'hrv_summary (msentropy toolbox not on the path: entropy fields are NaN)';
end
[nfail, ntotal] = report(nfail, ntotal, ok, label);

% ---- 8. Input checking ----------------------------------------------------------
rr = load_signal(td, 'rr_short_360.txt');
bad_calls = { ...
    @() sdrr([]), ...
    @() sdrr('abc'), ...
    @() rmssd(ones(3, 3)), ...
    @() meanhr(rr + 1i), ...
    @() pnnx(rr, -1), ...
    @() pnnx(rr, [20 50]), ...
    @() sdann(rr, 0), ...
    @() rroutlier(rr, 'Window', 2.5), ...
    @() rroutlier(rr, 'Treshold', 0.2), ...
    @() rroutlier(rr, 'Window'), ...
    @() hrv_psd(rr, 'Fs', 0), ...
    @() hrv_psd(rr, 'Segment', -300), ...
    @() hrv_psd(rr, 'Interp', 'cubic'), ...
    @() hrv_dfa(rr, 'Scales', [2 4 8]), ...
    @() hrv_dfa(rr, 'Alpha1', [11 4]), ...
    @() hrv_summary(rr, 'Clean', 2), ...
    @() hrv_summary({rr})};
nerr = 0;
for i = 1:numel(bad_calls)
    try
        bad_calls{i}();
    catch err
        if strncmp(err.identifier, 'hrv:', 4)
            nerr = nerr + 1;
        end
    end
end
[nfail, ntotal] = report(nfail, ntotal, nerr == numel(bad_calls), ...
    sprintf('invalid input is rejected (%d of %d calls)', nerr, numel(bad_calls)));

fprintf('%d of %d groups passed.\n', ntotal - nfail, ntotal);
if nargout == 0
    if nfail > 0
        error('hrv:tests', '%d test group(s) failed.', nfail);
    end
    clear nfail
end
end

% -------------------------------------------------------------------------
function x = load_signal(td, name)
fid = fopen(fullfile(td, name), 'r');
x = fscanf(fid, '%f');
fclose(fid);
end

function [nfail, ntotal] = report(nfail, ntotal, ok, label)
ntotal = ntotal + 1;
if ok
    fprintf('  ok    %s\n', label);
else
    nfail = nfail + 1;
    fprintf('  FAIL  %s\n', label);
end
end

function rr = sinus_rr(n, base, amplitude, freq)
% Intervals that follow base + amplitude*sin(2*pi*freq*t), t in seconds.
rr = zeros(n, 1);
t = 0;
for i = 1:n
    rr(i) = base + amplitude * sin(2 * pi * freq * t);
    t = t + rr(i) / 1000;
end
end

function u = lcg(n)
% Reproducible uniform numbers in (0, 1): the same sequence in MATLAB and Python.
u = zeros(n, 1);
state = 12345;
for i = 1:n
    state = mod(16807 * state, 2147483647);
    u(i) = state / 2147483647;
end
end

function a = slope_of(n, F, lo, hi)
use = n >= lo & n <= hi;
p = polyfit(log(n(use)), log(F(use)), 1);
a = p(1);
end
