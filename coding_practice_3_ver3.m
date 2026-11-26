%% Norm-Decile Folded-Angle PDF Analysis  (v2 - noise-reduced)
%
%  Improvements over v1, all toggleable at the top:
%    - BIN_COUNT      : fewer, wider bins  -> less sqrt(n) jitter
%    - SMOOTH_WIN     : circular moving-average smoothing of each PDF curve
%    - SHOW_DECILES   : draw all 10, or just a representative few
%    - SHOW_CI        : bootstrap 95% confidence band on selected deciles
%
%  v1's 5-degree bins + no smoothing produced curves dominated by
%  per-bin counting noise. With ~3500 neurons per decile spread over 36
%  bins, each bin holds only ~100 neurons, so the PDF jittered ~10% bin
%  to bin. The settings below address that.
%
%  Recommended starting point: BIN_COUNT=18, SMOOTH_WIN=3.
%
%  Input : 2P_imaging_dataset_weight.mat,  weight_all (N x 6)
%          col 1=Stim_c1, 2=Stim_c2, 3=Choice_c1, 4=Choice_c2,
%          col 5=Action_c1, 6=Action_c2
% -------------------------------------------------------------------------

clear; clc; close all;

%% ===== USER SETTINGS =====================================================
BIN_COUNT   = 18;        % number of angle bins over [0,180]. v1 used 36.
SMOOTH_WIN  = 3;         % moving-average window (odd number). 1 = no smoothing.
SHOW_DECILES= 'all';     % 'all' = 10 curves, 'few' = top/mid/bottom only
SHOW_CI     = false;     % true = bootstrap 95% CI band on top & bottom decile
N_BOOT      = 200;       % bootstrap resamples (only used if SHOW_CI = true)
%% =========================================================================

%% Load -------------------------------------------------------------------

%쌍봉 관찰됨 악 아아악 악 악 악!!!!! 악 악 악 으악 악 

S        = load('2P_imaging_dataset_weight.mat');
W        = S.weight_all;
N        = size(W,1);
varNames = {'Stimulus','Choice','Action'};
colIdx   = @(ctx,var) (var-1)*2 + ctx;

nDeciles = 10;
binEdges = linspace(0, 180, BIN_COUNT+1);
binCtrs  = binEdges(1:end-1) + diff(binEdges)/2;
cmap     = parula(nDeciles);

fprintf('Loaded %d neurons. Bins=%d (%.1f deg), smooth window=%d.\n', ...
        N, BIN_COUNT, 180/BIN_COUNT, SMOOTH_WIN);

%% ----- Figure 1 : within Ctx1 ------------------------------------------
withinPairs = [1 2; 1 3; 2 3];
figure('Name','Within Ctx1 - decile folded-angle PDF (v2)', ...
       'Color','w','Position',[60 80 1500 460]);
for k = 1:3
    va = withinPairs(k,1); vb = withinPairs(k,2);
    subplot(1,3,k);
    plotDecilePDF(W(:,colIdx(1,va)), W(:,colIdx(1,vb)), ...
        binEdges, binCtrs, cmap, nDeciles, ...
        SMOOTH_WIN, SHOW_DECILES, SHOW_CI, N_BOOT, ...
        sprintf('Ctx1: %s vs %s', varNames{va}, varNames{vb}));
end
sgtitle('Within Ctx1  -  folded-angle PDF by norm decile','FontWeight','bold');

%% ----- Figure 2 : within Ctx2 ------------------------------------------
figure('Name','Within Ctx2 - decile folded-angle PDF (v2)', ...
       'Color','w','Position',[60 80 1500 460]);
for k = 1:3
    va = withinPairs(k,1); vb = withinPairs(k,2);
    subplot(1,3,k);
    plotDecilePDF(W(:,colIdx(2,va)), W(:,colIdx(2,vb)), ...
        binEdges, binCtrs, cmap, nDeciles, ...
        SMOOTH_WIN, SHOW_DECILES, SHOW_CI, N_BOOT, ...
        sprintf('Ctx2: %s vs %s', varNames{va}, varNames{vb}));
end
sgtitle('Within Ctx2  -  folded-angle PDF by norm decile','FontWeight','bold');

%% ----- Figure 3 : across-context ---------------------------------------
figure('Name','Across-context - decile folded-angle PDF (v2)', ...
       'Color','w','Position',[60 80 1500 460]);
for v = 1:3
    subplot(1,3,v);
    plotDecilePDF(W(:,colIdx(1,v)), W(:,colIdx(2,v)), ...
        binEdges, binCtrs, cmap, nDeciles, ...
        SMOOTH_WIN, SHOW_DECILES, SHOW_CI, N_BOOT, ...
        sprintf('%s: Ctx1 vs Ctx2', varNames{v}));
end
sgtitle('Across-context  -  folded-angle PDF by norm decile','FontWeight','bold');

fprintf('Done.\n');


%% =========================================================================
%  Local functions
%  =========================================================================
function plotDecilePDF(x, y, binEdges, binCtrs, cmap, nDeciles, ...
                       smoothWin, showDeciles, showCI, nBoot, ttl)
    N        = numel(x);
    binWidth = binEdges(2) - binEdges(1);

    % --- fold angle to [0,180] ---
    vNorm = sqrt(x.^2 + y.^2);
    vAng  = mod(atan2d(y,x), 360);
    fAng  = vAng;  fAng(vAng>=180) = 360 - vAng(vAng>=180);

    % --- norm-descending order, decile boundaries ---
    [~, order] = sort(vNorm, 'descend');
    edges      = round(linspace(0, N, nDeciles+1));

    % which deciles to draw
    if strcmp(showDeciles,'few')
        drawList = [1, 5, 10];
    else
        drawList = 1:nDeciles;
    end

    hold on;
    legendStr = {};
    for d = 1:nDeciles
        if ~ismember(d, drawList); continue; end
        idx = order(edges(d)+1 : edges(d+1));
        pdf = smoothPDF(fAng(idx), binEdges, binWidth, smoothWin);

        lw = 1.6; if strcmp(showDeciles,'few'); lw = 2.4; end
        plot(binCtrs, pdf, '-', 'LineWidth', lw, 'Color', cmap(d,:));
        legendStr{end+1} = sprintf('%d-%d%%', (d-1)*10, d*10); %#ok<AGROW>

        % bootstrap CI on top (d=1) and bottom (d=10) decile
        if showCI && (d==1 || d==nDeciles)
            ni   = numel(idx);
            boot = zeros(nBoot, numel(binCtrs));
            for b = 1:nBoot
                bi        = idx(randi(ni, ni, 1));
                boot(b,:) = smoothPDF(fAng(bi), binEdges, binWidth, smoothWin);
            %한 decile의 뉴런들을 복원추출로 재표집해 PDF를 nBoot번 다시 계산 → 그 분포의 2.5~97.5 분위수가 95% 신뢰구간. 
            % "이 곡선의 떨림이 노이즈 범위인가"를 그래프가 직접 답하게 함.
            end
            lo = prctile(boot, 2.5,  1);
            hi = prctile(boot, 97.5, 1);
            fill([binCtrs fliplr(binCtrs)], [lo fliplr(hi)], ...
                 cmap(d,:), 'FaceAlpha',0.20, 'EdgeColor','none');
        end
    end
    hold off;

    grid on; box on;
    xlim([0 180]); xticks(0:45:180);
    xlabel('folded angle (deg)   [0 = x-var only, 90 = both, 180 = y-var only]');
    ylabel('PDF');
    title(ttl);
    legend(legendStr, 'Location','northeast', 'FontSize',7, 'Box','off');
end

function pdf = smoothPDF(angles, binEdges, binWidth, smoothWin)
%SMOOTHPDF  Histogram PDF with optional circular moving-average smoothing.
    counts = histcounts(angles, binEdges);
    pdf    = counts / (sum(counts) * binWidth);
    if smoothWin > 1
        % circular padding so the smoothing wraps correctly at 0 and 180
        w   = smoothWin;
        pad = [pdf(end-w+1:end), pdf, pdf(1:w)];
        k   = ones(1,w) / w;
        sm  = conv(pad, k, 'same');
        pdf = sm(w+1:end-w);
    end
end