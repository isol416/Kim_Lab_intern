set(findall(gcf, 'Type', 'text'), 'Color', 'k');
%Load data(NX3은 데이터 세트에서 이미 제공)
dataFile = '2P_imaging_dataset_selectivity_index.mat';
S        = load(dataFile);
SI       = S.selectivity_index;            % N x 3
N        = size(SI, 1);
fprintf('Loaded %d neurons x %d epochs\n', size(SI,1), size(SI,2));
%selectivity index의 의미에 대해서 이해할 필요가 있음->오른쪽, 왼쪽 trial을
%얼마나 다르게 표상하는지 [-1,1]로 normalize mean이 거의 0->한 행은 뉴런 한
%개, 세 열은 뉴런이 s,d,r 각 시기에 <<두 조건을 얼마나 다르게 코딩했는지>>
%알려주는 부분->그래서 각도랑 길이가 의미가 있는 것 

%column 라벨링
epochNames = {'Sample','Delay','Response'};
pairs      = [1 2; 1 3; 2 3];              % (S,D), (S,R), (D,R)
nPairs     = size(pairs, 1);

%step2. scatter plot
figure('Name','Step 2 - Pairwise scatter','Color','w', ...
    'Position',[100 100 1200 380]);

for k = 1:nPairs
    a = pairs(k,1);    b = pairs(k,2);
    x = SI(:,a);       y = SI(:,b);

    subplot(1, nPairs, k);
    scatter(x, y, 6, 'filled', ...
        'MarkerFaceAlpha', 0.25, 'MarkerFaceColor', [0.1 0.4 0.8]);
    hold on;
    % reference axes through origin
    xline(0,'k-'); yline(0,'k-');
    axis equal;  grid on;  box on;
    xlabel(epochNames{a});  ylabel(epochNames{b});
    title(sprintf('%s vs %s', epochNames{a}, epochNames{b}));
end
sgtitle('Step 2: Pairwise scatter of selectivity indices');

%step3. norm, angle
polarData = cell(nPairs, 1);   % each cell: N x 2 = [norm, angle_deg]
%norm은 뉴런의 task-relevant, angle은 어느 시기에 정보를 표상하는지 정보를
%담고 있다
%따라서 원점 근처 뉴런들은 소거할 필요 있음(포스터처럼)
%사실 아직 theata의 의미가 뭔지 잘 이해한 것 같지 않음

for k = 1:nPairs
    a = pairs(k,1);   b = pairs(k,2);
    x = SI(:,a);      y = SI(:,b);

    vNorm    = sqrt(x.^2 + y.^2);
    vAngle   = atan2d(y, x);                 % [-180, 180]
    vAngle   = mod(vAngle, 360);             % [0, 360)

    polarData{k} = [vNorm, vAngle];

    fprintf('Pair %s-%s:  mean|v| = %.3f,  median|v| = %.3f\n', ...
        epochNames{a}, epochNames{b}, mean(vNorm), median(vNorm));
end

%step4. PDF, CDF(4 plots)
nNormBins  = 40;
nAngleBins = 36;     % 10-degree bins from 0 to 360

for k = 1:nPairs
    a = pairs(k,1);   b = pairs(k,2);
    vNorm  = polarData{k}(:,1);
    vAngle = polarData{k}(:,2);

    figure('Name', sprintf('Step 4 - %s vs %s', epochNames{a}, epochNames{b}), ...
        'Color','w', 'Position',[120 120 1100 720]);

    %4-1: PDF of norm
    subplot(2,2,1);
    histogram(vNorm, nNormBins, 'Normalization','pdf', ...
        'FaceColor',[0.20 0.55 0.85], 'EdgeColor','none');
    xlabel('Vector size  ||v||');  ylabel('Probability density');
    title('PDF of vector size');  grid on; box on;

    %4-2: CDF of norm
    subplot(2,2,2);
    xN = sort(vNorm);
    fN = (1:length(xN))' / length(xN);

    plot(xN, fN, 'LineWidth', 1.6, 'Color',[0.20 0.55 0.85]);
    xlabel('Vector size  ||v||');  ylabel('Cumulative probability');
    title('CDF of vector size');  grid on; box on;
    ylim([0 1]);

    %4-3: PDF of angle
    subplot(2,2,3);
    histogram(vAngle, nAngleBins, 'BinLimits',[0 360], ...
        'Normalization','pdf', ...
        'FaceColor',[0.85 0.40 0.30], 'EdgeColor','none');
    xlabel('Vector angle  \theta (deg)');  ylabel('Probability density');
    title('PDF of vector angle');  grid on; box on;
    xlim([0 360]);  xticks(0:60:360);

    %ecdf를 사용하는 방식으로도 가능하던데, 아무래도 그리고자 하는 부분을
    %sortgkrh 누적 확률 배열을 직접 계산하는 방식을 공부해보는 게 나을 것
    %같았다.(데이터 정렬 및 확률 할당 과정을 볼 필요가 있을 듯)
    %ecdf는 간단하긴 한데 이것저것 건드려 보기엔 불편한 듯

    %4-4: CDF of angle
    subplot(2,2,4);

    xA = sort(vAngle);
    fA = (1:length(xA))' / length(xA);

    plot(xA, fA, 'LineWidth', 1.6, 'Color',[0.85 0.40 0.30]);
    xlabel('Vector angle  \theta (deg)');  ylabel('Cumulative probability');
    title('CDF of vector angle');  grid on; box on;
    xlim([0 360]);  xticks(0:60:360);  ylim([0 1]);

    sgtitle(sprintf('Step 4: distributions for %s vs %s', ...
        epochNames{a}, epochNames{b}));
end

%step5. top 10%
topFrac = 0.10;
nTop    = round(N * topFrac);
fprintf('\nTop %.0f%% selection: %d / %d neurons per pair\n', ...
    topFrac*100, nTop, N);

figure('Name','Step 5 - Top 10% angle distributions','Color','w', ...
    'Position',[140 140 1200 720]);

for k = 1:nPairs
    a = pairs(k,1);   b = pairs(k,2);
    vNorm  = polarData{k}(:,1);
    vAngle = polarData{k}(:,2);

    %norm descending/take nTop
    [~, idx]   = sort(vNorm, 'descend');
    topIdx     = idx(1:nTop);
    angTop     = vAngle(topIdx);
    normCutoff = vNorm(idx(nTop));

    fprintf('  %s-%s:  norm cutoff = %.3f\n', ...
        epochNames{a}, epochNames{b}, normCutoff);

    %top 10% PDF of angle
    subplot(2, nPairs, k);
    histogram(angTop, nAngleBins, 'BinLimits',[0 360], ...
        'Normalization','pdf', ...
        'FaceColor',[0.40 0.70 0.35], 'EdgeColor','none');
    xlabel('Vector angle  \theta (deg)');  ylabel('PDF');
    title(sprintf('Top 10%%  %s vs %s  (n=%d)', ...
        epochNames{a}, epochNames{b}, nTop));
    grid on; box on;
    xlim([0 360]);  xticks(0:60:360);

    %top 10% CDF of angle
    subplot(2, nPairs, nPairs + k);
    xT = sort(angTop);
    fT = (1:length(xT))' / length(xT);

    plot(xT, fT, 'LineWidth', 1.8, 'Color',[0.40 0.70 0.35]);
    xlabel('Vector angle  \theta (deg)');  ylabel('CDF');
    title(sprintf('Top 10%%  %s vs %s', epochNames{a}, epochNames{b}));
    grid on; box on;
    xlim([0 360]);  xticks(0:60:360);  ylim([0 1]);
end
sgtitle('Step 5: angle distribution of top 10% neurons (by ||v||)');

fprintf('\nPipeline finished.\n');
