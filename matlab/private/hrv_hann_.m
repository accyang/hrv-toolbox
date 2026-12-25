function w = hrv_hann_(n)
%HRV_HANN_  Symmetric Hann window of N points without the zero end points.
%
%   w(k) = 0.5 * (1 - cos(2*pi*k / (N + 1))),  k = 1 .. N
%
%   The second half is the mirror image of the first, so the window is
%   exactly symmetric.

%   HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

if mod(n, 2) == 0
    half = n / 2;
    w = 0.5 * (1 - cos(2 * pi * (1:half).' / (n + 1)));
    w = [w; w(end:-1:1)];
else
    half = (n + 1) / 2;
    w = 0.5 * (1 - cos(2 * pi * (1:half).' / (n + 1)));
    w = [w; w(end - 1:-1:1)];
end
end
