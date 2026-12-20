function mimo_ofdm_detection()
% MIMO-OFDM signal detection simulation (ZF and MMSE)
% Produces BER data CSV, figures, and summary for the training report.

rng(2026, 'twister');

%% ---------------- Parameters ----------------
nFFT    = 64;          % number of OFDM subcarriers
nCP     = 16;          % cyclic prefix length
nSym    = 1000;        % OFDM symbols per SNR point
snrDb   = 0:2:24;      % SNR range (dB)
mods    = {'QPSK', '16QAM', '64QAM'};
Mlist   = [4, 16, 64];
cfgs    = [2 2; 4 4];  % [Nt Nr]
nUsed   = nFFT * nSym; % channel uses per SNR point

rootDir = fileparts(fileparts(mfilename('fullpath')));
if isempty(rootDir), rootDir = pwd; end
figDir  = fullfile(rootDir, 'figures');
resDir  = fullfile(rootDir, 'results');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(resDir, 'dir'), mkdir(resDir); end

tStart = tic;

%% ---------------- Transmit data (shared across configs/SNRs) ----------------
maxNt = max(cfgs(:,1));
bitsByMod = cell(1, numel(mods));
symByMod  = cell(1, numel(mods));
for mi = 1:numel(mods)
    M = Mlist(mi);
    k = log2(M);
    bits = false(k, nUsed, maxNt);
    sym  = zeros(maxNt, nUsed);
    w = 2.^(k-1:-1:0)';           % integer symbol mapping (MSB first)
    for s = 1:maxNt
        b = randi([0 1], k, nUsed) > 0;
        bits(:, :, s) = b;
        idx = (w.' * double(b)).';
        sym(s, :) = qammod(idx, M, 'UnitAveragePower', true).';
    end
    bitsByMod{mi} = bits;
    symByMod{mi}  = sym;
end

%% ---------------- BER simulation ----------------
nRows = size(cfgs,1) * numel(mods) * numel(snrDb);
berRec = zeros(nRows, 6); % Nt Nr ModIdx SNR BER_ZF BER_MMSE
row = 0;

for ci = 1:size(cfgs, 1)
    Nt = cfgs(ci, 1);
    Nr = cfgs(ci, 2);
    for si = 1:numel(snrDb)
        snr    = snrDb(si);
        sigma2 = 10^(-snr/10);   % noise variance per receive antenna

        % Independent Rayleigh flat fading per subcarrier/symbol
        H  = (randn(Nr, Nt, nUsed) + 1j*randn(Nr, Nt, nUsed)) / sqrt(2);
        N0 = (randn(Nr, nUsed) + 1j*randn(Nr, nUsed)) * sqrt(sigma2/2);

        HH = conj(pagetranspose(H));          % H^H, Nt x Nr x K
        G  = pagemtimes(HH, H);               % H^H H, Nt x Nt x K
        Gmmse = G + reshape(sigma2 * eye(Nt), [Nt, Nt, 1]);

        Wzf   = pagemldivide(G, HH);
        Wmmse = pagemldivide(Gmmse, HH);

        for mi = 1:numel(mods)
            M  = Mlist(mi);
            k  = log2(M);
            x  = symByMod{mi}(1:Nt, :);                 % Nt x K
            xp = reshape(x, [Nt, 1, nUsed]);
            y  = reshape(pagemtimes(H, xp), [Nr, nUsed]) + N0;
            yp = reshape(y, [Nr, 1, nUsed]);

            xhatZf = reshape(pagemtimes(Wzf, yp),   [Nt, nUsed]);
            xhatMm = reshape(pagemtimes(Wmmse, yp), [Nt, nUsed]);

            berZf = computeBER(xhatZf, bitsByMod{mi}(:, :, 1:Nt), M, k, Nt, nUsed);
            berMm = computeBER(xhatMm, bitsByMod{mi}(:, :, 1:Nt), M, k, Nt, nUsed);

            row = row + 1;
            berRec(row, :) = [Nt, Nr, mi, snr, berZf, berMm];
        end
    end
end

%% ---------------- Write BER CSV ----------------
csvFile = fullfile(resDir, 'ber_results.csv');
fid = fopen(csvFile, 'w');
fprintf(fid, 'Nt,Nr,Modulation,SNR_dB,BER_ZF,BER_MMSE\n');
for r = 1:row
    fprintf(fid, '%d,%d,%s,%g,%.8g,%.8g\n', ...
        berRec(r,1), berRec(r,2), mods{berRec(r,3)}, berRec(r,4), berRec(r,5), berRec(r,6));
end
fclose(fid);

%% ---------------- Trend checks ----------------
checks = struct();
checks.mmse_not_worse_than_zf = true;
maxMmseRatio = 0;
for r = 1:row
    ratio = berRec(r,6) / max(berRec(r,5), 1e-12);
    maxMmseRatio = max(maxMmseRatio, ratio);
    if berRec(r,6) > berRec(r,5) * 1.05 + 1e-6
        checks.mmse_not_worse_than_zf = false;
        fprintf('WARN: MMSE > ZF at row %d: %g vs %g\n', r, berRec(r,6), berRec(r,5));
    end
end
checks.snr_monotonic = true;
checks.higher_mod_worse = true;
for ci = 1:size(cfgs, 1)
    for mi = 1:numel(mods)
        idx = find(berRec(:,1) == cfgs(ci,1) & berRec(:,2) == cfgs(ci,2) & berRec(:,3) == mi);
        [~, ord] = sort(berRec(idx,4));
        idx = idx(ord);
        for det = 5:6
            if berRec(idx(end), det) >= berRec(idx(1), det) * 0.9
                checks.snr_monotonic = false;
                fprintf('WARN: SNR trend weak cfg %d mod %d det %d\n', ci, mi, det);
            end
        end
    end
end
for ci = 1:size(cfgs, 1)
    for si = 1:numel(snrDb)
        idx = find(berRec(:,1) == cfgs(ci,1) & berRec(:,2) == cfgs(ci,2) & berRec(:,4) == snrDb(si));
        for det = 5:6
            b = berRec(idx, det);
            if ~(b(3) > b(1) && b(2) > b(1)) % 64QAM worse than QPSK and 16QAM
                checks.higher_mod_worse = false;
                fprintf('WARN: modulation ordering weak cfg %d snr %g det %d\n', ci, snrDb(si), det);
            end
        end
    end
end

%% ---------------- Figures: BER curves ----------------
mask2x2 = berRec(:,1)==2 & berRec(:,2)==2;
mask4x4 = berRec(:,1)==4 & berRec(:,2)==4;

% Fig 1: algorithm comparison (2x2 QPSK, ZF vs MMSE)
f = figure('Visible','off','Position',[100 100 760 560]);
sel = mask2x2 & berRec(:,3)==1;
semilogy(berRec(sel,4), berRec(sel,5), '-o', 'LineWidth', 1.4, 'MarkerSize', 6); hold on;
semilogy(berRec(sel,4), berRec(sel,6), '-s', 'LineWidth', 1.4, 'MarkerSize', 6);
grid on; xlabel('SNR (dB)'); ylabel('BER');
title('2x2 MIMO-OFDM, QPSK: ZF vs MMSE');
legend('ZF', 'MMSE', 'Location', 'southwest');
xlim([0 24]);
exportgraphics(f, fullfile(figDir, 'fig_ber_algorithm_2x2_qpsk.png'), 'Resolution', 150);
close(f);

% Fig 2: modulation comparison (2x2 MMSE: QPSK/16QAM/64QAM)
f = figure('Visible','off','Position',[100 100 760 560]);
marks = {'-o','-s','-^'};
for mi = 1:3
    sel = mask2x2 & berRec(:,3)==mi;
    semilogy(berRec(sel,4), berRec(sel,6), marks{mi}, 'LineWidth', 1.4, 'MarkerSize', 6); hold on;
end
grid on; xlabel('SNR (dB)'); ylabel('BER');
title('2x2 MIMO-OFDM, MMSE: QPSK / 16QAM / 64QAM');
legend(mods, 'Location', 'southwest');
xlim([0 24]);
exportgraphics(f, fullfile(figDir, 'fig_ber_modulation_2x2.png'), 'Resolution', 150);
close(f);

% Fig 3: antenna configuration comparison (QPSK, ZF and MMSE)
f = figure('Visible','off','Position',[100 100 760 560]);
sel = mask2x2 & berRec(:,3)==1;
semilogy(berRec(sel,4), berRec(sel,5), '-o', 'LineWidth', 1.2, 'MarkerSize', 5); hold on;
semilogy(berRec(sel,4), berRec(sel,6), '--s', 'LineWidth', 1.2, 'MarkerSize', 5);
sel = mask4x4 & berRec(:,3)==1;
semilogy(berRec(sel,4), berRec(sel,5), '-o', 'LineWidth', 1.2, 'MarkerSize', 5);
semilogy(berRec(sel,4), berRec(sel,6), '--s', 'LineWidth', 1.2, 'MarkerSize', 5);
grid on; xlabel('SNR (dB)'); ylabel('BER');
title('QPSK MIMO-OFDM: 2x2 vs 4x4 (ZF / MMSE)');
legend('2x2 ZF','2x2 MMSE','4x4 ZF','4x4 MMSE','Location','southwest');
xlim([0 24]);
exportgraphics(f, fullfile(figDir, 'fig_ber_antenna_qpsk.png'), 'Resolution', 150);
close(f);

%% ---------------- Figures: constellations (2x2, 20 dB) ----------------
snrConst = 20;
sigma2C  = 10^(-snrConst/10);
nSymC    = 150;
nUseC    = nFFT * nSymC;
for mi = 1:2
    M = Mlist(mi); k = log2(M);
    w = 2.^(k-1:-1:0)';
    bitsC = randi([0 1], k, nUseC, 2) > 0;
    xC = zeros(2, nUseC);
    for s = 1:2
        idx = (w.' * double(bitsC(:, :, s))).';
        xC(s, :) = qammod(idx, M, 'UnitAveragePower', true).';
    end
    HC  = (randn(2, 2, nUseC) + 1j*randn(2, 2, nUseC)) / sqrt(2);
    N0C = (randn(2, nUseC) + 1j*randn(2, nUseC)) * sqrt(sigma2C/2);
    HHC = conj(pagetranspose(HC));
    GC  = pagemtimes(HHC, HC);
    WzfC = pagemldivide(GC, HHC);
    WmmC = pagemldivide(GC + reshape(sigma2C*eye(2), [2 2 1]), HHC);
    yC = reshape(pagemtimes(HC, reshape(xC, [2 1 nUseC])), [2 nUseC]) + N0C;
    ypC = reshape(yC, [2 1 nUseC]);
    xzfC = reshape(pagemtimes(WzfC, ypC), [2 nUseC]);
    xmmC = reshape(pagemtimes(WmmC, ypC), [2 nUseC]);

    f = figure('Visible','off','Position',[100 100 1150 380]);
    subplot(1,3,1);
    plot(real(xC(1,:)), imag(xC(1,:)), '.', 'MarkerSize', 6); hold on;
    grid on; axis equal; xlim([-1.8 1.8]); ylim([-1.8 1.8]);
    xlabel('In-phase'); ylabel('Quadrature'); title([mods{mi} ' Tx']);
    subplot(1,3,2);
    plot(real(xzfC(1,:)), imag(xzfC(1,:)), '.', 'MarkerSize', 4); hold on;
    grid on; axis equal; xlim([-1.8 1.8]); ylim([-1.8 1.8]);
    xlabel('In-phase'); ylabel('Quadrature'); title([mods{mi} ' ZF (20 dB)']);
    subplot(1,3,3);
    plot(real(xmmC(1,:)), imag(xmmC(1,:)), '.', 'MarkerSize', 4); hold on;
    grid on; axis equal; xlim([-1.8 1.8]); ylim([-1.8 1.8]);
    xlabel('In-phase'); ylabel('Quadrature'); title([mods{mi} ' MMSE (20 dB)']);
    if mi == 1
        fname = 'fig_constellation_qpsk.png';
    else
        fname = 'fig_constellation_16qam.png';
    end
    exportgraphics(f, fullfile(figDir, fname), 'Resolution', 150);
    close(f);
end

%% ---------------- Figure: system block diagram ----------------
drawBlockDiagram(fullfile(figDir, 'fig_system_block.png'));

%% ---------------- Summary file ----------------
elapsed = toc(tStart);
sumFile = fullfile(resDir, 'simulation_summary.txt');
fid = fopen(sumFile, 'w');
fprintf(fid, 'MIMO-OFDM Signal Detection Simulation Summary\n');
fprintf(fid, 'MATLAB version: %s\n', version);
fprintf(fid, 'Parameters: nFFT=%d, nCP=%d, nSymbolsPerSNR=%d, K=%d\n', nFFT, nCP, nSym, nUsed);
fprintf(fid, 'Modulations: %s\n', strjoin(mods, ', '));
fprintf(fid, 'Antenna configs: 2x2, 4x4 (Rayleigh flat fading, perfect CSI)\n');
fprintf(fid, 'SNR range: %g..%g dB step %g\n', snrDb(1), snrDb(end), snrDb(2)-snrDb(1));
fprintf(fid, 'Elapsed: %.1f s\n\n', elapsed);
fprintf(fid, '%-4s %-4s %-6s %-6s %-12s %-12s\n', 'Nt','Nr','Mod','SNR','BER_ZF','BER_MMSE');
for r = 1:row
    if ismember(berRec(r,4), [0 8 16 24])
        fprintf(fid, '%-4d %-4d %-6s %-6g %-12.4e %-12.4e\n', ...
            berRec(r,1), berRec(r,2), mods{berRec(r,3)}, berRec(r,4), berRec(r,5), berRec(r,6));
    end
end
fprintf(fid, '\nTrend checks:\n');
fprintf(fid, '  MMSE not worse than ZF: %d (max ratio %.3f)\n', checks.mmse_not_worse_than_zf, maxMmseRatio);
fprintf(fid, '  SNR monotonic drop: %d\n', checks.snr_monotonic);
fprintf(fid, '  Higher modulation worse: %d\n', checks.higher_mod_worse);
allPass = checks.mmse_not_worse_than_zf && checks.snr_monotonic && checks.higher_mod_worse;
if allPass
    fprintf(fid, 'Overall: PASS\n');
else
    fprintf(fid, 'Overall: CHECK\n');
end
fclose(fid);

fprintf('Rows: %d (expected %d)\n', row, nRows);
fprintf('Saved CSV: %s\n', csvFile);
fprintf('Elapsed: %.1f s\n', elapsed);
fprintf('MMSE<=ZF check: %d (max ratio %.3f)\n', checks.mmse_not_worse_than_zf, maxMmseRatio);
fprintf('SNR monotonic check: %d\n', checks.snr_monotonic);
fprintf('Modulation ordering check: %d\n', checks.higher_mod_worse);
if allPass
    fprintf('SIMULATION PASS\n');
else
    fprintf('SIMULATION CHECK REQUIRED\n');
end
end

%% ---------------- Local functions ----------------
function ber = computeBER(xhat, bits, M, k, Nt, nUsed)
    totalErr = 0; totalBits = 0;
    for s = 1:Nt
        symHat = qamdemod(xhat(s, :).', M, 'UnitAveragePower', true);
        bitsHat = de2bi(symHat, k, 'left-msb').';   % k x nUsed
        bs = bits(:, :, s);
        totalErr = totalErr + sum(bitsHat(:) ~= bs(:));
        totalBits = totalBits + k * nUsed;
    end
    ber = totalErr / totalBits;
end

function drawBlockDiagram(outFile)
    f = figure('Visible','off','Position',[100 100 1200 300]);
    ax = axes('Position',[0 0 1 1]); axis(ax, 'off'); hold(ax, 'on');
    xlim(ax, [0 12]); ylim(ax, [0 3]);
    labels = {
        sprintf('信源\n比特流'), ...
        sprintf('调制\nQPSK/16/64QAM'), ...
        sprintf('串并转换\n与子载波映射'), ...
        sprintf('OFDM调制\nIFFT + 加CP'), ...
        sprintf('MIMO\n瑞利衰落信道'), ...
        sprintf('OFDM解调\n去CP + FFT'), ...
        sprintf('MIMO信号检测\nZF / MMSE'), ...
        sprintf('解调与\n误码统计')
    };
    n = numel(labels);
    bw = 1.15; bh = 0.85; gap = (12 - n*bw) / (n + 1);
    xs = zeros(1, n);
    for i = 1:n
        x = gap + (i-1)*(bw + gap);
        xs(i) = x;
        y = 1.05;
        rectangle(ax, 'Position', [x y bw bh], 'Curvature', 0.12, ...
            'EdgeColor', [0.15 0.35 0.65], 'FaceColor', [0.93 0.96 1.0], 'LineWidth', 1.4);
        text(ax, x + bw/2, y + bh/2, labels{i}, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'FontName', 'Microsoft YaHei', 'FontSize', 10);
        if i < n
            x2 = xs(i) + bw;
            x3 = gap + i*(bw + gap);
            annotation('arrow', [x2/12, x3/12], [0.5 0.5], 'Color', [0.15 0.35 0.65], 'LineWidth', 1.2);
        end
    end
    text(ax, 6, 2.72, 'MIMO-OFDM 系统仿真总体框图', 'HorizontalAlignment', 'center', ...
        'FontName', 'Microsoft YaHei', 'FontSize', 14, 'FontWeight', 'bold');
    exportgraphics(f, outFile, 'Resolution', 200);
    close(f);
end
