function [berZF, berMMSE, constZF, constMMSE] = Detect_ZF_MMSE(y, Hflat, bits, Nt_in, Nr_in, ModOrder_in, snr_dB_in)
%#codegen
% MIMO signal detection with ZF and MMSE equalizers plus QAM
% demodulation and BER counting. All arrays are 2-D (K along columns) so
% the code is compatible with MATLAB Function block code generation.

K = 64000;
sigma2 = 10^(-snr_dB_in / 10);
yMat   = reshape(y, 4, K);
Hrows  = reshape(Hflat, 16, K);   % Hrows((t-1)*4 + r, k) = H(r,t,k)
bitMat = reshape(bits, 24, K);

% G = H^H * H (Nt x Nt), stored in Grows((j-1)*4 + i, k) = G(i,j,k)
% HH = H^H (Nt x Nr), stored in HHrows((r-1)*4 + i, k) = HH(i,r,k)
Grows  = complex(zeros(16, K));
HHrows = complex(zeros(16, K));

for i = 1:4
    if i <= Nt_in
        for j = 1:4
            if j <= Nt_in
                acc = complex(zeros(1, K));
                for r = 1:4
                    if r <= Nr_in
                        hi = Hrows((i - 1) * 4 + r, :);
                        hj = Hrows((j - 1) * 4 + r, :);
                        acc = acc + conj(hi) .* hj;
                    end
                end
                Grows((j - 1) * 4 + i, :) = acc;
            end
        end
        for r = 1:4
            if r <= Nr_in
                HHrows((r - 1) * 4 + i, :) = conj(Hrows((i - 1) * 4 + r, :));
            end
        end
    end
end

% ZF: W = (H^H H)^(-1) H^H
Wzf = solve_batch(Grows, HHrows, Nt_in, Nr_in);

% MMSE: W = (H^H H + sigma2 I)^(-1) H^H
Gmm = Grows;
for i = 1:4
    if i <= Nt_in
        idx = (i - 1) * 4 + i;
        Gmm(idx, :) = Gmm(idx, :) + sigma2;
    end
end
Wmm = solve_batch(Gmm, HHrows, Nt_in, Nr_in);

% Equalize: W(t,r) stored at row (r-1)*4 + t
xZ = complex(zeros(4, K));
xM = complex(zeros(4, K));
for t = 1:4
    if t <= Nt_in
        accZ = complex(zeros(1, K));
        accM = complex(zeros(1, K));
        for r = 1:4
            if r <= Nr_in
                idx = (r - 1) * 4 + t;
                accZ = accZ + Wzf(idx, :) .* yMat(r, :);
                accM = accM + Wmm(idx, :) .* yMat(r, :);
            end
        end
        xZ(t, :) = accZ;
        xM(t, :) = accM;
    end
end

% QAM demodulation (binary square-QAM mapping) and BER
k   = log2(ModOrder_in);
m   = sqrt(ModOrder_in);
bpa = k / 2;
scale = sqrt(2 * (ModOrder_in - 1) / 3);
tot   = Nt_in * k * K;
errZ  = 0;
errM  = 0;

for s = 1:4
    if s <= Nt_in
        base = (s - 1) * 6;
        for d = 1:2
            if d == 1
                xs = xZ(s, :);
            else
                xs = xM(s, :);
            end
            I = real(xs) * scale;
            Q = imag(xs) * scale;
            vi = min(max(round((I + (m - 1)) / 2), 0), m - 1);
            vq = min(max(round((Q + (m - 1)) / 2), 0), m - 1);
            prevBi = zeros(1, K);
            prevBq = zeros(1, K);
            for bi = 1:3
                if bi <= bpa
                    w = 2^(bpa - bi);
                    gi = mod(floor(vi / w), 2);
                    gq = mod(floor(vq / w), 2);
                    if bi == 1
                        biHat = gi;
                        bqHat = gq;
                    else
                        biHat = double(xor(logical(gi), logical(prevBi)));
                        bqHat = double(xor(logical(gq), logical(prevBq)));
                    end
                    prevBi = biHat;
                    prevBq = bqHat;
                    eI = sum(biHat ~= bitMat(base + 3 - bpa + bi, :));
                    eQ = sum(bqHat ~= bitMat(base + 6 - bpa + bi, :));
                    if d == 1
                        errZ = errZ + eI + eQ;
                    else
                        errM = errM + eI + eQ;
                    end
                end
            end
        end
    end
end

berZF   = errZ / tot;
berMMSE = errM / tot;
constZF = transpose(xZ(1, 1:2000));
constMMSE = transpose(xM(1, 1:2000));
end

function X = solve_batch(A, B, Nt, Nr)
% Gauss-Jordan elimination across K column-wise matrix pages.
% A((j-1)*4 + i, k) = A(i,j,k); B((r-1)*4 + i, k) = B(i,r,k).
M = A;
R = B;
for c = 1:4
    if c <= Nt
        piv = M((c - 1) * 4 + c, :);
        for j = 1:4
            if j <= Nt
                ridx = (j - 1) * 4 + c;
                M(ridx, :) = M(ridx, :) ./ piv;
            end
        end
        for r = 1:4
            if r <= Nr
                ridx = (r - 1) * 4 + c;
                R(ridx, :) = R(ridx, :) ./ piv;
            end
        end
        for r = 1:4
            if r <= Nt && r ~= c
                f = M((c - 1) * 4 + r, :);
                for j = 1:4
                    if j <= Nt
                        rjc = (j - 1) * 4 + r;
                        rcc = (j - 1) * 4 + c;
                        M(rjc, :) = M(rjc, :) - f .* M(rcc, :);
                    end
                end
                for rr = 1:4
                    if rr <= Nr
                        rjc = (rr - 1) * 4 + r;
                        rcc = (rr - 1) * 4 + c;
                        R(rjc, :) = R(rjc, :) - f .* R(rcc, :);
                    end
                end
            end
        end
    end
end
X = R;
end
