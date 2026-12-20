function generate_extra_figures()
% Generate additional BER analysis figures from results/ber_results.csv.
% Note: the four algorithm flowcharts are authored as draw.io diagrams
% (figures/fig_flow_*.drawio) and exported to PNG with draw.io Desktop.
root = fileparts(fileparts(mfilename('fullpath')));
figDir = fullfile(root, 'figures');
resFile = fullfile(root, 'results', 'ber_results.csv');
if ~exist(figDir, 'dir'), mkdir(figDir); end

T = readtable(resFile, 'TextType', 'string');
draw_mmse_gain(T, fullfile(figDir, 'fig_ber_mmse_gain.png'));
draw_4x4_vs_2x2(T, fullfile(figDir, 'fig_ber_4x4_vs_2x2.png'));
fprintf('Extra BER analysis figures generated in %s\n', figDir);
end

function draw_mmse_gain(T, outFile)
mods = {'QPSK', '16QAM', '64QAM'};
colors = {[0 0.4470 0.7410], [0.8500 0.3250 0.0980], [0.4660 0.6740 0.1880]};
markers = {'o', 's', '^'};
f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 760 520]);
hold on; grid on; box on;
for i = 1:3
    mask = T.Nt == 2 & T.Nr == 2 & T.Modulation == mods{i};
    snr = T.SNR_dB(mask);
    zf = T.BER_ZF(mask); mm = T.BER_MMSE(mask);
    gain = (zf - mm) ./ zf * 100;
    plot(snr, gain, ['-' markers{i}], 'Color', colors{i}, 'LineWidth', 1.8, ...
        'MarkerSize', 6, 'MarkerFaceColor', colors{i});
end
xlabel('SNR (dB)'); ylabel('MMSE relative BER reduction (%)');
legend(mods, 'Location', 'northwest');
xlim([0 24]); ylim([0 60]);
set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
exportgraphics(f, outFile, 'Resolution', 200); close(f);
end

function draw_4x4_vs_2x2(T, outFile)
m2 = T.Nt == 2 & T.Nr == 2 & T.Modulation == 'QPSK';
m4 = T.Nt == 4 & T.Nr == 4 & T.Modulation == 'QPSK';
[snr2, idx2] = sort(T.SNR_dB(m2));
zf2 = T.BER_ZF(m2); zf2 = zf2(idx2);
mm2 = T.BER_MMSE(m2); mm2 = mm2(idx2);
[snr4, idx4] = sort(T.SNR_dB(m4));
zf4 = T.BER_ZF(m4); zf4 = zf4(idx4);
mm4 = T.BER_MMSE(m4); mm4 = mm4(idx4);
assert(isequal(snr2, snr4));
gainZf = (zf2 - zf4) ./ zf2 * 100;
gainMm = (mm2 - mm4) ./ mm2 * 100;
f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 760 520]);
hold on; grid on; box on;
plot(snr2, gainMm, '-o', 'Color', [0 0.4470 0.7410], 'LineWidth', 1.8, ...
    'MarkerSize', 6, 'MarkerFaceColor', [0 0.4470 0.7410]);
plot(snr2, gainZf, '-s', 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1.8, ...
    'MarkerSize', 6, 'MarkerFaceColor', [0.8500 0.3250 0.0980]);
xlabel('SNR (dB)'); ylabel('4x4 relative to 2x2 BER reduction (%)');
legend({'MMSE', 'ZF'}, 'Location', 'northwest');
xlim([0 24]); ylim([-5 60]);
set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
exportgraphics(f, outFile, 'Resolution', 200); close(f);
end
