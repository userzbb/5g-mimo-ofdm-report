function [y, Hflat] = MIMO_Channel(x, Nt_in, Nr_in, snr_dB_in, seed_in)
%#codegen
% MIMO Rayleigh flat-fading channel (i.i.d. CN(0,1) per subcarrier) + AWGN.
% External signals are column vectors: x (4*K x 1), y (4*K x 1),
% Hflat (16*K x 1). Internally all arrays are 2-D (no 3-D arrays) for
% MATLAB Function code generation compatibility.

coder.extrinsic('rng');
rng(seed_in + 1000);

K = 64000;
sigma2 = 10^(-snr_dB_in / 10);
xMat = reshape(x, 4, K);

% Hrows((t-1)*4 + r, k) stores H(r, t, k), r,t = 1..4
Hrows = complex(zeros(16, K));
yMat  = complex(zeros(4, K));

for r = 1:4
    if r <= Nr_in
        for t = 1:4
            if t <= Nt_in
                idx = (t - 1) * 4 + r;
                Hrows(idx, :) = (randn(1, K) + 1j * randn(1, K)) / sqrt(2);
            end
        end
        n = (randn(1, K) + 1j * randn(1, K)) * sqrt(sigma2 / 2);
        acc = complex(zeros(1, K));
        for t = 1:4
            if t <= Nt_in
                idx = (t - 1) * 4 + r;
                acc = acc + Hrows(idx, :) .* xMat(t, :);
            end
        end
        yMat(r, :) = acc + n;
    end
end

y = yMat(:);
Hflat = Hrows(:);
end
