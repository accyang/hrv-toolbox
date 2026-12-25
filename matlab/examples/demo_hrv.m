%DEMO_HRV  Heart rate variability of a simulated recording, with and without artefacts.
%
%   The script simulates RR intervals around 850 ms with a rhythm at
%   0.10 Hz (LF band) and one at 0.25 Hz (HF band), then adds a missed
%   beat, a false detection and a premature beat.  It prints the indices of
%   the clean series, of the series with artefacts as it is, and of the
%   series with artefacts after cleaning.  Four bad intervals among 2000
%   are enough to change most indices; cleaning restores them.
%
%   Run it from any folder: it adds the toolbox to the path itself.

%   HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(1);
n = 2000;
rr = zeros(n, 1);
t = 0;
for i = 1:n
    rr(i) = round(850 + 30 * sin(2 * pi * 0.10 * t) + 20 * sin(2 * pi * 0.25 * t) + 10 * randn);
    t = t + rr(i) / 1000;
end

bad = rr;
bad(500)  = 2 * bad(500);               % a missed beat doubles the interval
bad(1200) = 150;                        % a false detection
bad(1500) = round(0.6 * bad(1500));     % a premature beat ...
bad(1501) = round(1.4 * bad(1501));     % ... and the pause that follows it

[rrf, valid] = rroutlier(bad);
fprintf('%d of %d intervals were replaced; %.2f%% were kept.\n\n', sum(rrf ~= bad), n, 100 * valid);

a = hrv_summary(rr);
b = hrv_summary(bad, 'Clean', false);
c = hrv_summary(bad);
show = {'meanhr', 'sdnn', 'rmssd', 'pnn50', 'sd1', 'sd2', 'lf', 'hf', 'lf_hf', 'alpha1'};
fprintf('%-8s %12s %16s %12s\n', 'index', 'clean', 'with artefacts', 'cleaned');
for k = 1:numel(show)
    fprintf('%-8s %12.2f %16.2f %12.2f\n', show{k}, a.(show{k}), b.(show{k}), c.(show{k}));
end
