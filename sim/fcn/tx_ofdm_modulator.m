function [x, bits, txConst] = Tx_OFDM_Modulator(Nt_in, ModOrder_in, seed_in)
%#codegen
% MIMO-OFDM transmitter: bit generation and square-QAM modulation.
% External signals are column vectors (Simulink native): x is 4*K x 1,
% bits is 24*K x 1, txConst is 2000 x 1.

coder.extrinsic('rng');
rng(seed_in);

K   = 64000;          % nFFT(64) * nSym(1000)
k   = log2(ModOrder_in);
m   = sqrt(ModOrder_in);
bpa = k / 2;
scale = sqrt(2 * (ModOrder_in - 1) / 3);

bitMat = zeros(24, K);
xMat   = complex(zeros(4, K));

for s = 1:4
    if s <= Nt_in
        rb = rand(6, K);
        b  = rb > 0.5;                       % 3 rows I + 3 rows Q
        base = (s - 1) * 6;
        bitMat(base+1:base+6, :) = b;
        Iint = zeros(1, K);
        Qint = zeros(1, K);
        for bi = 1:3
            if bi <= bpa
                w = 2^(bpa - bi);
                if bi == 1
                    gi = b(3 - bpa + bi, :);
                    gq = b(6 - bpa + bi, :);
                else
                    gi = xor(b(3 - bpa + bi, :), b(3 - bpa + bi - 1, :));
                    gq = xor(b(6 - bpa + bi, :), b(6 - bpa + bi - 1, :));
                end
                Iint = Iint + w * double(gi);
                Qint = Qint + w * double(gq);
            end
        end
        I = 2 * Iint - (m - 1);
        Q = 2 * Qint - (m - 1);
        xMat(s, :) = complex(I, Q) / scale;
    end
end

x = xMat(:);
bits = bitMat(:);
txConst = transpose(xMat(1, 1:2000));
end
