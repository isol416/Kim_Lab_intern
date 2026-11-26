clear; clc; close all;

%Load data 
S          = load('2P_imaging_dataset_weight.mat');
W          = S.weight_all;                 
N          = size(W, 1);
varNames   = {'Stimulus','Choice','Action'};
ctxNames   = {'Ctx1','Ctx2'};

colIdx     = @(ctx, var) (var-1)*2 + ctx;

fprintf('Loaded %d neurons x %d weights\n', size(W,1), size(W,2));
fprintf('Weight stats per column:\n');
fprintf('  std  = '); fprintf('%.4f ', std(W));  fprintf('\n');
fprintf('  mean = '); fprintf('%.4f ', mean(W)); fprintf('\n\n');

%Analysis A: 같은 ctx, 다른 variable
withinPairs = [1 2;  1 3;  2 3];          
nWithin     = size(withinPairs, 1);

for ctx = 1:2
    fprintf('\n=== Analysis A : within %s ===\n', ctxNames{ctx});
    for k = 1:nWithin
        va = withinPairs(k,1);
        vb = withinPairs(k,2);
        x  = W(:, colIdx(ctx, va));
        y  = W(:, colIdx(ctx, vb));

        tag = sprintf('%s: %s vs %s', ctxNames{ctx}, ...
                      varNames{va}, varNames{vb});
        analyzePair(x, y, varNames{va}, varNames{vb}, tag);
    end
end

%Analysis B: 다른 ctx, 같은 variable
fprintf('\n\n=== Analysis B : across-context (same variable) ===\n');
for v = 1:3
    x   = W(:, colIdx(1, v));
    y   = W(:, colIdx(2, v));
    tag = sprintf('%s : Ctx1 vs Ctx2', varNames{v});
    analyzePair(x, y, [varNames{v} '-Ctx1'], [varNames{v} '-Ctx2'], tag);
end

fprintf('\nAll analyses finished.\n');


%Local function 
function analyzePair(x, y, xLabel, yLabel, tag)
    N         = numel(x);
    nNormBins = 40;
    nAngBins  = 36;
    topFrac   = 0.10;
    nTop      = round(N * topFrac);

    vNorm  = sqrt(x.^2 + y.^2);
    vAng   = mod(atan2d(y, x), 360);
    % Pearson correlation, computed manually to avoid Statistics Toolbox
    rho    = sum((x - mean(x)) .* (y - mean(y))) / ...
             sqrt(sum((x - mean(x)).^2) * sum((y - mean(y)).^2));
    [~, idx] = sort(vNorm, 'descend'); %이 부분
    angTop   = vAng(idx(1:nTop));

    fprintf('  %-40s  medN=%.4f  rho=%+0.3f  topCutoff=%.4f\n', ...
            tag, median(vNorm), rho, vNorm(idx(nTop)));

    figure('Name', tag, 'Color','w', 'Position',[80 80 1300 720]);

    % --- (1,1) scatter ---
    subplot(2,3,1);
    scatter(x, y, 5, 'filled', ...
            'MarkerFaceAlpha', 0.20, 'MarkerFaceColor', [0.10 0.40 0.80]);
    hold on; xline(0,'k-'); yline(0,'k-');
    axis equal; grid on; box on;
    xlabel(xLabel); ylabel(yLabel);
    title(sprintf('Scatter (\\rho=%+0.3f)', rho));

    % --- (1,2) Norm PDF ---
    subplot(2,3,2);
    histogram(vNorm, nNormBins, 'Normalization','pdf', ...
              'FaceColor',[0.20 0.55 0.85], 'EdgeColor','none');
    xlabel('||v||'); ylabel('PDF');
    title('Norm PDF'); grid on; box on;

    % --- (1,3) Norm CDF (sort + (1:N)/N) ---
    subplot(2,3,3);
    sN = sort(vNorm, 'ascend');
    plot(sN, (1:N)'/N, 'LineWidth', 1.6, 'Color',[0.20 0.55 0.85]);
    xlabel('||v||'); ylabel('CDF');
    title('Norm CDF'); grid on; box on; ylim([0 1]);

    % --- (2,1) Angle PDF (all neurons) ---
    subplot(2,3,4);
    histogram(vAng, nAngBins, 'BinLimits',[0 360], ...
              'Normalization','pdf', ...
              'FaceColor',[0.85 0.40 0.30], 'EdgeColor','none');
    xlabel('\theta (deg)'); ylabel('PDF');
    title('Angle PDF (all)'); grid on; box on;
    xlim([0 360]); xticks(0:60:360);

    % --- (2,2) Angle PDF, top 10% by norm ---
    subplot(2,3,5);
    histogram(angTop, nAngBins, 'BinLimits',[0 360], ...
              'Normalization','pdf', ...
              'FaceColor',[0.40 0.70 0.35], 'EdgeColor','none');
    xlabel('\theta (deg)'); ylabel('PDF');
    title(sprintf('Angle PDF (top 10%%, n=%d)', nTop));
    grid on; box on; xlim([0 360]); xticks(0:60:360);

    % --- (2,3) Angle CDF, top 10% (sort + (1:N)/N) ---
    subplot(2,3,6);
    sA = sort(angTop, 'ascend');
    plot(sA, (1:nTop)'/nTop, 'LineWidth', 1.8, 'Color',[0.40 0.70 0.35]);
    xlabel('\theta (deg)'); ylabel('CDF');
    title('Angle CDF (top 10%)');
    grid on; box on; xlim([0 360]); xticks(0:60:360); ylim([0 1]);

    sgtitle(tag, 'FontWeight','bold');
end