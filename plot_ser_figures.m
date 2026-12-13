%PLOT_SER_FIGURES  Figures 4 and 5 of the paper.
%
%   Monte-Carlo run over the 1000 UWB CM1 channel realizations of
%   data/h_finale.mat, at the nominal operating point of the paper
%   (N = 128, Bt = 358, bmax = 6, target SER = 1e-6), comparing the
%   proposed multi-level gap loading with the constant-gap baseline.
%
%   Fig. 4 : distribution, over the realizations, of the number of
%            sub-channels that fail to meet the target symbol error rate
%            under a constant gap.
%   Fig. 5 : symbol error rate achieved on each modulation level, averaged
%            over the realizations, for both schemes.
%
%   The figures are written to results/ (PNG, 600 dpi, and vector PDF when
%   exportgraphics is available) and the key numbers are printed.
%
%   Run time: about one minute for 1000 realizations.

clear; clc; close all;

BMAX   = 6;        % constellation ceiling of the reported campaign
SEVERE = 2;        % "severe" violation: achieved SER above 2 x target

P0  = config_params();
if P0.bmax < BMAX
    error('plot_ser_figures: config_params must declare P.bmax >= %d.', BMAX);
end
P   = set_bmax(P0, BMAX);
lib = revlib();
rng(P.seed);

S = load(find_channel(P.chan_file));
n_real = min(P.n_real, size(S.h,2));
L = numel(P.levels);

fprintf('N = %d, Bt = %d, bmax = %d, target SER = %.0e, %d realizations\n', ...
        P.N, P.Bt, P.bmax, P.SER_target, n_real);
fprintf('Constant gap = %.2f dB\n\n', P.Gap_const_dB);

% ---- Monte-Carlo ---------------------------------------------------------
viol_c   = nan(n_real,1);     % sub-channels above the target (constant gap)
sev_c    = nan(n_real,1);     % ... above SEVERE x target
viol_p   = nan(n_real,1);     % same count for the proposed scheme
act_c    = nan(n_real,1);     % active sub-channels (constant gap)
act_p    = nan(n_real,1);
serlev_p = nan(n_real,L);     % mean achieved SER per level
serlev_c = nan(n_real,L);
dP_dB    = nan(n_real,1);     % power of constant gap relative to proposed

for r = 1:n_real
    Hf = abs(fft(S.h(:,r), P.fft_size))/sqrt(P.fft_size);
    g  = (Hf(1:P.N).').^2 / P.Pnoise;

    [bp, Pp] = lib.alloc_proposed(g, P);
    [bc, Pc] = lib.alloc_constant(g, P);
    ep = lib.achieved_ser(bp, Pp, g, P);
    ec = lib.achieved_ser(bc, Pc, g, P);

    viol_p(r) = ep.n_viol;
    viol_c(r) = ec.n_viol;
    sev_c(r)  = sum(ec.ser_k > SEVERE*P.SER_target);
    act_p(r)  = sum(bp > 0);
    act_c(r)  = sum(bc > 0);
    serlev_p(r,:) = ep.ser_level;
    serlev_c(r,:) = ec.ser_level;
    dP_dB(r) = 10*log10(sum(Pc)) - 10*log10(sum(Pp));

    if mod(r, max(1,floor(n_real/10))) == 0
        fprintf('  %3.0f %%\n', 100*r/n_real);
    end
end

serP = mean(serlev_p, 1, 'omitnan');
serC = mean(serlev_c, 1, 'omitnan');
names = {P.levels.name};

% ---- Key numbers ---------------------------------------------------------
fprintf('\nActive sub-channels      : proposed %.1f, constant gap %.1f\n', ...
        mean(act_p), mean(act_c));
fprintf('Sub-channels above target: proposed %.1f, constant gap %.1f (%.1f %% of active)\n', ...
        mean(viol_p), mean(viol_c), 100*mean(viol_c)/mean(act_c));
fprintf('Above %d x target          : constant gap %.1f (%.1f %% of active)\n', ...
        SEVERE, mean(sev_c), 100*mean(sev_c)/mean(act_c));
fprintf('Power, constant gap vs proposed: %+.3f dB\n\n', mean(dP_dB));
fprintf('%-8s %12s %12s %10s\n', 'Level', 'SER prop.', 'SER const.', 'ratio');
for l = 1:L
    fprintf('%-8s %12.3e %12.3e %10.1f\n', names{l}, serP(l), serC(l), ...
            serC(l)/P.SER_target);
end

% ---- Figure 4 : violating sub-channels, constant gap ---------------------
f4 = figure('Color','w','Position',[100 100 620 380]);
histogram(viol_c, 'BinMethod','integers', 'Normalization','probability', ...
          'FaceColor',[0.5 0.5 0.5], 'EdgeColor','k', 'LineWidth',0.5);
hold on;
xline(mean(viol_c), 'k--', 'LineWidth', 1.4);
yl = ylim;
text(mean(viol_c), 0.98*yl(2), sprintf('  mean = %.1f', mean(viol_c)), ...
     'VerticalAlignment','top');
hold off;
xlabel('Sub-channels not meeting the target SER (constant gap)');
ylabel('Relative frequency');
title(sprintf('%.0f%% of active sub-channels, %d realizations', ...
      100*mean(viol_c)/mean(act_c), n_real), 'FontWeight','normal');
grid on; box on;
save_fig(f4, P.outdir, 'fig4_ser_violations');

% ---- Figure 5 : achieved SER per modulation level ------------------------
f5 = figure('Color','w','Position',[100 550 620 380]);
hb = bar(1:L, [serP(:) serC(:)], 0.78, 'EdgeColor','k', 'LineWidth',0.7);
hb(1).FaceColor = [0.5 0.5 0.5];
hb(2).FaceColor = [1 1 1];
for k = 1:2, hb(k).BaseValue = 1e-8; end
set(gca, 'YScale','log');
hold on;
hy = yline(P.SER_target, 'k-', 'LineWidth', 1.4);
for l = 1:L
    rr = serC(l)/P.SER_target;
    if rr > SEVERE
        text(l+0.20, serC(l)*1.9, sprintf('\\times%.1f', rr), ...
             'FontWeight','bold', 'HorizontalAlignment','center');
    end
end
hold off;
set(gca, 'XTick',1:L, 'XTickLabel',names);
ylim([1e-8 1e-3]);
xlabel('Modulation level');
ylabel('Achieved symbol error rate');
legend([hb(1) hb(2) hy], {'Proposed (multi-level gap)', 'Constant gap', ...
       sprintf('Target SER = %.0e', P.SER_target)}, ...
       'Location','northeast', 'Box','off');
grid on; box on;
save_fig(f5, P.outdir, 'fig5_ser_per_level');

% ---- Data behind the figures ---------------------------------------------
writetable(table((1:n_real).', viol_c, sev_c, act_c, ...
           'VariableNames', {'realization','violating_constant_gap', ...
                             'severe_constant_gap','active_constant_gap'}), ...
           fullfile(P.outdir, 'fig4_ser_violations.csv'));
writetable(table(names(:), P.Gap_l_dB(:), serP(:), serC(:), serC(:)/P.SER_target, ...
           'VariableNames', {'level','gap_dB','ser_proposed','ser_constant', ...
                             'ratio_constant_to_target'}), ...
           fullfile(P.outdir, 'fig5_ser_per_level.csv'));
fprintf('\nFigures and data written to %s\n', P.outdir);

% ==========================================================================
function P = set_bmax(P0, bmax)
P = P0;
P.bmax     = bmax;
P.levels   = P0.levels(1:bmax);
P.Gap_l    = P0.Gap_l(1:bmax);
P.Gap_l_dB = P0.Gap_l_dB(1:bmax);
end

function save_fig(f, outdir, name)
if ~exist(outdir, 'dir'); mkdir(outdir); end
if exist('exportgraphics', 'file')          % R2020a and later
    exportgraphics(f, fullfile(outdir, [name '.pdf']), 'ContentType','vector');
    exportgraphics(f, fullfile(outdir, [name '.png']), 'Resolution', 600);
else
    print(f, fullfile(outdir, name), '-dpng', '-r600');
end
end

function f = find_channel(name)
cand = { fullfile('data',name), name };
for i = 1:numel(cand)
    if exist(cand{i},'file'); f = cand{i}; return; end
end
error('Channel file ''%s'' not found.', name);
end
