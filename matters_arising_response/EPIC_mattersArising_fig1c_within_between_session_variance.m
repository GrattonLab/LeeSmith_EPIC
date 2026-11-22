%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EPIC - Matters Arising
%
%% What this script does:
% Replicate Raja et al.'s Fig. 1C but separately show individual-level data
%
%% What this script outputs:
% Intersection points varying across participants and tasks
%
% Created on 10/28/2026
% Last modified on 11/22/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rng('shuffle')

preprocessdata = 1;  % 1: log-transform & trim outliers inside estimator; 0: use raw mean (in either case, use only correct trials)
estimatetruevariance = 0;  % 1: subtract full-session measurement error to isolate true variance; 0: use observed variance

%% Parameter settings
% Participant information
tmpSubjID = 1:12;
subjExcld = [1, 2, 11, 9]; % Excluded participants
subjID = setdiff(tmpSubjID, subjExcld);
nSubj = length(subjID);

% Task information
nTask = 3;
taskIndx = [1, 3, 4];
taskStrng = {'Flanker', 'PrimeProbe', 'STROOP'};
taskStrng_plot = {'Flanker', 'Prime-Probe', 'Stroop'};
nSession = 18;

% Estimator & Bootstrap Parameters (Match to reference script)
outlierZ = 2.58;
blockSize = 50;  % 50 consecutive trials
nBootstrap = 1000;  % Set to 10000 for final manuscript-grade precision
nSubjectBootstraps = 10000;
subjectBootstrapAlpha = 0.05;
requestedTrialSizes = [10, 20, 30, 40, 50, 70, 100, 140, 180, 220, 260, 300, 340];

%%  2. Load raw chronological trial data
% Store [condition, rt_seconds] per session, task, and participant
sessionData = cell(nSession, nTask, nSubj);
sessionCoords = nan(nSession, nTask, nSubj);
for i = 1:nSubj
    opts = detectImportOptions('session_numbering.xlsx');
    opts.Sheet = ['subj' num2str(subjID(i))];
    tmpMat = readmatrix('session_numbering.xlsx', opts);  
    for t = 1:nTask
        dirStr = ['EPIC' num2str(subjID(i))];
        sessionID = tmpMat(1:nSession, taskIndx(t));
        sessionCoords(:, t, i) = sessionID;
        
        for j = 1:nSession
            fileID = [dirStr '/' taskStrng{t} '/run' num2str(sessionID(j))];
            load(fileID); % Loads allData
            nRows = size(allData, 1);
            matn0cong = nan(nRows, 1);
            if t == 3 % Stroop
                for m = 1:nRows
                    if allData{m,3} == 0,     matn0cong(m) = 3;
                    elseif allData{m,3} == 1, matn0cong(m) = 2;
                    elseif allData{m,3} == 2, matn0cong(m) = 1;
                    else, error('Stroop congruency parsing error.');
                    end
                end
                acc = double(cell2mat(allData(:,6)));
                rt  = double(cell2mat(allData(:,5))); % Seconds
            else % Flanker & Prime-Probe
                for m = 1:nRows
                    if strcmp(allData(m,1), 'CONGRUENT'),       matn0cong(m) = 1;
                    elseif strcmp(allData(m,1), 'INCONGRUENT'), matn0cong(m) = 2;
                    else, error('Flanker/PrimeProbe congruency parsing error.');
                    end
                end
                acc = double(cell2mat(allData(:,4)));
                rt  = double(cell2mat(allData(:,5))); % Seconds
            end
            
            % Filter strictly for valid correct Congruent (1) and Incongruent (2) trials
            % while preserving exact within-session temporal sequence for block bootstrap
            validMask = (acc == 1) & isfinite(rt) & (rt > 0) & (matn0cong == 1 | matn0cong == 2);
            sessionData{j, t, i} = [matn0cong(validMask), rt(validMask)];
        end
    end
end

%%  3. Within-session block bootstrap & between-session variance
% Three main outputs:
% (a) finiteVarBySubjTask: Participant-level average finite-trial measurement
% variance across sessions, separately for each trial count
% (b) observedVarBySubj: Observed across-session residual variance after
% removing the linear session trend (using J-2 df)
% (c) trueVarBySubj: Error-corrected across-session residual variance after
% subtracting full-session measurement error
fprintf('Running condition-balanced circular moving-block bootstraps...\n');
groupFiniteVariance = cell(nTask, 1);
validTrialSizesByTask = cell(nTask, 1);
finiteVarBySubjTask = cell(nTask, 1);

observedVarBySubj = nan(nTask, nSubj);  % observed across-session variance
trueVarBySubj     = nan(nTask, nSubj);  % error-corrected across-session variance
fullMeasVarBySubj = nan(nTask, nSubj);  % need this to compute trueVarBySubj

for t = 1:nTask
    % Determine maximum balanced trial size supported across ALL sessions and subjects for this task
    minCondCount = inf;
    for i = 1:nSubj
        for j = 1:nSession
            D = sessionData{j, t, i};
            if isempty(D), continue; end
            nC = sum(D(:,1) == 1);
            nI = sum(D(:,1) == 2);
            minCondCount = min([minCondCount, nC, nI]);
        end
    end
    maxBalancedTrials = 2 * minCondCount;
    tSizes = requestedTrialSizes(requestedTrialSizes <= maxBalancedTrials);
    validTrialSizesByTask{t} = tSizes(:);
    nSizes = length(tSizes);
    
    subFiniteVar = nan(nSizes, nSubj);
    
    for i = 1:nSubj
        rawSessionCEs      = nan(nSession, 1);
        sessCoords         = sessionCoords(:, t, i);
        finiteVarBySession = nan(nSizes, nSession);  % *Finite-trial variance: measurement variance of CE using [bootstrapped number of] trials
        fullMeasBySession  = nan(nSession, 1);  % bootstrap variance of the full-session CE estimate
        
        for j = 1:nSession
            D = sessionData{j, t, i};
            if isempty(D), continue; end
            
            cond = D(:, 1);
            rt   = D(:, 2);
            
            % 1) Compute full-session raw CE estimate (log-trimmed or raw)
            rawSessionCEs(j) = compute_ce_estimator(rt(cond==1), rt(cond==2), outlierZ, preprocessdata);
            
            % 2) Run circular moving-block bootstrap for finite N and full-session N
            [finiteVarBySession(:, j), fullMeasBySession(j)] = ...
                bootstrap_one_session(cond, rt, tSizes, nBootstrap, blockSize, outlierZ, preprocessdata);
        end
        
        % 3) Session-level linear detrending on centered chronological session coordinates
        validMask = isfinite(rawSessionCEs) & isfinite(sessCoords);
        if sum(validMask) >= 3
            x = double(sessCoords(validMask));
            y = rawSessionCEs(validMask);
            xCentered = x - mean(x);
            beta = [ones(numel(xCentered), 1), xCentered] \ y;
            detrendedCE = y - beta(2) * xCentered;
            
            % Residual variance with J - 2 degrees of freedom
            df = numel(detrendedCE) - 2;
            observedVarBySubj(t, i) = sum((detrendedCE - mean(detrendedCE)).^2) / df;
            
            % Isolate TRUE between-session variance by subtracting average full-session
            % circular-block bootstrap measurement error variance
            fullMeasVarBySubj(t, i) = mean(fullMeasBySession(validMask), 'omitnan');  % average full-session bootstrap measurement variance across sessions
            trueVarBySubj(t, i) = max(0, observedVarBySubj(t, i) - fullMeasVarBySubj(t, i));  % correct observed residual variance for measurement error
        end
        
        subFiniteVar(:, i) = mean(finiteVarBySession, 2, 'omitnan');  % participant's average finite-trial measurement variance across sessions
    end
    
    finiteVarBySubjTask{t} = subFiniteVar;
    groupFiniteVariance{t} = mean(subFiniteVar, 2, 'omitnan');
end

% Select target across-session benchmark variance (True vs. Observed)
if estimatetruevariance == 1
    targetVarBySubj = trueVarBySubj;
    benchmarkLabel  = 'True across-session error';
else
    targetVarBySubj = observedVarBySubj;
    benchmarkLabel  = 'Observed across-session error';
end

%%  4. Power law fit, intersection, participant bootstrp
varianceToAbsoluteErrorMs = @(v) 1000 * sqrt(2/pi) .* sqrt(max(v, 0));
figure1CXLim = [10, 100000];
plotTrialGrid = logspace(log10(figure1CXLim(1)), log10(figure1CXLim(2)), 2000)';
ciPercent = 100 * [subjectBootstrapAlpha/2, 1 - subjectBootstrapAlpha/2];

for t = 1:nTask
    x = validTrialSizesByTask{t};
    yVar = groupFiniteVariance{t};
    subFinite = finiteVarBySubjTask{t};
    subTargetVar = targetVarBySubj(t, :)';
    groupTargetVar = mean(subTargetVar, 'omitnan');
    
    % Fit zero-asymptote power law in log-log space: V(N) = A * N^(-k)
    [A, k] = fit_zero_floor_power_curve(x, yVar);
    
    if ~isfinite(A) || A <= 0 || ~isfinite(k) || k <= 0 || groupTargetVar <= 0
        warning('Task %s: Invalid power-law fit or non-positive true variance.', taskStrng_plot{t});
        continue;
    end
    
    % Exact intersection in variance space
    intersectionTrials = (A / groupTargetVar)^(1 / k);
    
    % Participant-level bootstrap for 95% confidence intervals
    bootA = nan(nSubjectBootstraps, 1);
    bootK = nan(nSubjectBootstraps, 1);
    bootTargetVar = nan(nSubjectBootstraps, 1);
    bootIntersection = nan(nSubjectBootstraps, 1);
    
    for b = 1:nSubjectBootstraps
        sIdx = randi(nSubj, nSubj, 1);
        bCurve = mean(subFinite(:, sIdx), 2, 'omitnan');
        bTVar  = mean(subTargetVar(sIdx), 'omitnan');
        [bA, bK] = fit_zero_floor_power_curve(x, bCurve);
        
        bootA(b) = bA;
        bootK(b) = bK;
        bootTargetVar(b) = bTVar;
        if isfinite(bA) && bA > 0 && isfinite(bK) && bK > 0 && isfinite(bTVar) && bTVar > 0
            bootIntersection(b) = (bA / bTVar)^(1 / bK);
        end
    end
    
    % Pointwise confidence band for fitted power-law curve
    validBoot = isfinite(bootA) & bootA > 0 & isfinite(bootK) & bootK > 0;
    fittedLowerVar = nan(size(plotTrialGrid));
    fittedUpperVar = nan(size(plotTrialGrid));
    for g = 1:numel(plotTrialGrid)
        preds = bootA(validBoot) .* plotTrialGrid(g).^(-bootK(validBoot));
        q = prctile(preds, ciPercent);
        fittedLowerVar(g) = q(1);
        fittedUpperVar(g) = q(2);
    end
    
    targetVarCI = prctile(bootTargetVar(isfinite(bootTargetVar)), ciPercent);
    interCI     = prctile(bootIntersection(isfinite(bootIntersection)), ciPercent);
    
    % Transform variances to Expected Absolute Error (ms) for plotting
    fittedErrorMs      = varianceToAbsoluteErrorMs(A .* plotTrialGrid.^(-k));
    fittedLowerErrorMs = varianceToAbsoluteErrorMs(fittedLowerVar);
    fittedUpperErrorMs = varianceToAbsoluteErrorMs(fittedUpperVar);
    empiricalErrorMs   = varianceToAbsoluteErrorMs(yVar);
    
    targetErrorMs      = varianceToAbsoluteErrorMs(groupTargetVar);
    targetErrorCIMs    = varianceToAbsoluteErrorMs(targetVarCI);
    
    fprintf('%-12s | True Session SD: %.2f ms | Intersection: %.0f trials (95%% CI: [%.0f, %.0f])\n', ...
        taskStrng_plot{t}, 1000*sqrt(groupTargetVar), intersectionTrials, interCI(1), interCI(2));
    
    % Plotting Figure 1c
    figure('Color', 'w', 'Position', [150 + 50*t, 200, 620, 480]);
    hold on;
    
    % Confidence bands
    fill([plotTrialGrid; flipud(plotTrialGrid)], ...
         [fittedUpperErrorMs; flipud(fittedLowerErrorMs)], ...
         [0 0 1], 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
     
    fill([figure1CXLim(1), figure1CXLim(2), figure1CXLim(2), figure1CXLim(1)], ...
         [targetErrorCIMs(1), targetErrorCIMs(1), targetErrorCIMs(2), targetErrorCIMs(2)], ...
         [1 0 0], 'FaceAlpha', 0.14, 'EdgeColor', 'none', 'HandleVisibility', 'off');
     
    % Main curves
    hFinite = plot(plotTrialGrid, fittedErrorMs, 'b-', 'LineWidth', 3, 'DisplayName', 'Finite-trial error');
    hTarget = yline(targetErrorMs, 'r-', 'LineWidth', 3, 'DisplayName', benchmarkLabel);
    plot(x, empiricalErrorMs, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 5, 'HandleVisibility', 'off');
    
    % Intersection guide
    labelY = targetErrorMs + 1.5;
    plot([intersectionTrials, intersectionTrials], [0, max(0, labelY - 0.3)], 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    text(intersectionTrials * 1.12, labelY, sprintf('~%.0f trials', intersectionTrials), ...
        'FontSize', 11, 'HorizontalAlignment', 'left');
    
    set(gca, 'XScale', 'log', 'FontSize', 12);
    xlim(figure1CXLim);
    yMax = 1.15 * max([fittedUpperErrorMs(plotTrialGrid >= figure1CXLim(1)); targetErrorCIMs(:); labelY]);
    ylim([0, yMax]);
    
    xlabel('Trials per session');
    ylabel('Absolute error (ms)');
    title(['Figure 1C (True Variance Corrected): ', taskStrng_plot{t}]);
    legend([hFinite, hTarget], 'Location', 'northeast', 'Box', 'off');
    box off;
end

%% Individual-level intersection calculation & plotting
indivIntersections = nan(nSubj, nTask);  % Intersection point
for i = 1:nSubj
    for t = 1:nTask
        % Retrieve the available trial counts for this task
        tSizes = validTrialSizesByTask{t};
        % Retrieve the finite-trial variance curve for this task
        subFinite = finiteVarBySubjTask{t};
        % Skip tasks without usable data
        if isempty(tSizes) || size(subFinite, 2) < i, continue; end
        
        % Participant-specific finite-trial variance curve
        yVarSubj = subFinite(:, i);
        
        % Select true variance or observed variance based on user setting
        if estimatetruevariance == 1 && exist('trueVarBySubj', 'var')
            obsVarSubj = trueVarBySubj(t, i);
        else
            obsVarSubj = observedVarBySubj(t, i);
        end

        % Fit zero-asymptote power law
        validMask = isfinite(tSizes(:)) & isfinite(yVarSubj) & yVarSubj > 0;
        if sum(validMask) >= 3 && isfinite(obsVarSubj) && obsVarSubj > 0
            logX = log(tSizes(validMask));
            logY = log(yVarSubj(validMask));
            
            betaFitSubj = [ones(length(logX), 1), logX] \ logY;
            A_subj = exp(betaFitSubj(1));
            k_subj = -betaFitSubj(2);
            
            if k_subj > 0 && A_subj > 0
                indivIntersections(i, t) = (A_subj / obsVarSubj)^(1 / k_subj);
            end
        end
    end
end

%% Raincloud / Beeswarm plot for individual intersections
figure('Color', 'w', 'Position', [150, 150, 950, 480]);
for t = 1:nTask
    subplot(1, nTask, t);
    dataToPlot = indivIntersections(:, t);
    dataToPlot = dataToPlot(isfinite(dataToPlot));

    if isempty(dataToPlot)
        continue; 
    end

    % Beeswarm scatter with horizontal jitter
    rng(42); % Fixed seed for reproducible jitter layout
    xJitter = 1 + (rand(size(dataToPlot)) - 0.5) * 0.18;
    
    scatter(xJitter, dataToPlot, 65, 'filled', ...
        'MarkerFaceColor', [0.2 0.5 0.8], ...
        'MarkerFaceAlpha', 0.75, ...
        'MarkerEdgeColor', 'none');
    hold on;

    % Overlay clean median bar and interquartile range (IQR) vertical line
    q25 = prctile(dataToPlot, 25);
    q75 = prctile(dataToPlot, 75);
    medianVal = median(dataToPlot);

    plot([0.82, 1.18], [medianVal, medianVal], 'r-', 'LineWidth', 2.5);
    plot([1, 1], [q25, q75], 'k-', 'LineWidth', 1.5);

    xlim([0.5, 1.5]);
    
    % Adjust dynamic Y-limits based on true vs observed variance scaling
    if estimatetruevariance == 1
        ylim([0, max(2500, max(dataToPlot) * 1.1)]);
    else
        ylim([0, max(800, max(dataToPlot) * 1.1)]);
    end
    ylim([0 1500])
    set(gca, 'XTick', 1, 'XTickLabel', taskStrng_plot{t}, 'FontSize', 14, 'FontWeight', 'bold');
    
    if t == 1
        ylabel('Intersection point (number of trials)', 'FontSize', 14, 'FontWeight', 'bold');
    end
  
    title('');
    box off; 
    grid off;
end

%% ========================================================================
%  LOCAL HELPER FUNCTIONS
%  ========================================================================
function [finiteVariance, fullMeasurementVariance] = ...
    bootstrap_one_session(condition, rt, trialSizeList, numReps, blockSize, outlierZ, preprocessdata)
% Condition-balanced circular moving-block bootstrap for one session.
% Computes both finite-N variance across trialSizeList and full-session
% measurement variance at the session's actual condition counts.
% Note, fullMeasurementVariance is calculated by repeatedly generating
% full-session-sized boostrap samples and recomputing CE

    condition = condition(:);
    rt = rt(:);
    
    nCFull = sum(condition == 1);
    nIFull = sum(condition == 2);
    numSizes = numel(trialSizeList);
    
    targetC = max(nCFull, max(trialSizeList) / 2);
    targetI = max(nIFull, max(trialSizeList) / 2);
    
    bootstrapCE = nan(numReps, numSizes);
    bootstrapFullCE = nan(numReps, 1);
    
    for rep = 1:numReps
        [streamC, streamI] = circular_block_condition_streams( ...
            condition, rt, blockSize, targetC, targetI);
        
        for n = 1:numSizes
            perCondition = trialSizeList(n) / 2;
            bootstrapCE(rep, n) = compute_ce_estimator( ...
                streamC(1:perCondition), streamI(1:perCondition), outlierZ, preprocessdata);
        end
        
        bootstrapFullCE(rep) = compute_ce_estimator( ...
            streamC(1:nCFull), streamI(1:nIFull), outlierZ, preprocessdata);
    end
    
    finiteVariance = var(bootstrapCE, 0, 1, 'omitnan')';
    fullMeasurementVariance = var(bootstrapFullCE, 0, 'omitnan');
end

function [streamC, streamI] = circular_block_condition_streams( ...
    condition, rt, blockSize, targetC, targetI)
% Draws overlapping circular temporal blocks from the chronological trial
% sequence until at least targetC congruent and targetI incongruent trials
% are accumulated, preserving local autocorrelation.

    condition = condition(:);
    rt = rt(:);
    numTrials = numel(rt);
    
    streamC = zeros(0, 1);
    streamI = zeros(0, 1);
    
    maxIterations = 10000;
    iteration = 0;
    offsets = 0:(blockSize - 1);
    
    while numel(streamC) < targetC || numel(streamI) < targetI
        iteration = iteration + 1;
        if iteration > maxIterations
            error('Unable to generate condition-balanced circular block streams.');
        end
        
        remainingTotal = max(targetC - numel(streamC), 0) + max(targetI - numel(streamI), 0);
        numBlocks = max(2, ceil(2.5 * remainingTotal / blockSize) + 2);
        
        starts = randi(numTrials, numBlocks, 1);
        positions = mod(starts - 1 + offsets, numTrials) + 1;
        positions = reshape(positions.', [], 1);
        
        drawnCondition = condition(positions);
        drawnRT = rt(positions);
        
        streamC = [streamC; drawnRT(drawnCondition == 1)]; %#ok<AGROW>
        streamI = [streamI; drawnRT(drawnCondition == 2)]; %#ok<AGROW>
    end
    
    streamC = streamC(1:targetC);
    streamI = streamI(1:targetI);
end

function ce = compute_ce_estimator(rawC, rawI, outlierZ, preprocessdata)
% Evaluates CE inside each sample (matching log_trimmed_ce / conflict_metric_all4).
% Log-transformation and Z-score outlier trimming are performed dynamically
% on the specific sample passed in.

    % Convert inputs to column vectors
    rawC = rawC(:);
    rawI = rawI(:);

    % Retain only positive, finite RTs
    rawC = rawC(isfinite(rawC) & rawC > 0);
    rawI = rawI(isfinite(rawI) & rawI > 0);

    % Initialize output
    ce = NaN;

    % Both conditions must contain usable observations
    if isempty(rawC) || isempty(rawI)
        return;
    end

    if preprocessdata == 1
        % Apply the reference log-scale outlier-removal procedure
        trimC = trim_logscale(rawC, outlierZ);
        trimI = trim_logscale(rawI, outlierZ);

        % Both conditions must retain observations after trimming
        if isempty(trimC) || isempty(trimI)
            return;
        end

        % Calculate the difference between condition-specific
        % geometric mean RTs (matching ce(4) in the reference)
        gmC = exp(mean(log(trimC)));
        gmI = exp(mean(log(trimI)));
        ce = gmI - gmC;
    else
        % Raw arithmetic-mean CE (matching ce(1) in the reference)
        ce = mean(rawI) - mean(rawC);
    end
end

function keptRT = trim_logscale(rawRT, zThresh)
% TRIM_LOGSCALE
% Removes outliers separately within each condition using
% the mean +/- zThresh standard deviations of log-transformed RT.

    rawRT = rawRT(:);

    % Retain positive, finite RTs
    rawRT = rawRT(isfinite(rawRT) & rawRT > 0);

    % Match the reference minimum sample-size rule
    if numel(rawRT) < 2
        keptRT = rawRT;
        return;
    end

    % Transform RTs to log scale
    logRT = log(rawRT);

    % Calculate sample standard deviation
    sigma = std(logRT, 0);

    % Do not trim if variability cannot be estimated
    if ~isfinite(sigma) || sigma <= 0
        keptRT = rawRT;
        return;
    end

    % Calculate mean log RT
    mu = mean(logRT);

    % Retain observations within the specified log-scale threshold
    keepMask = abs(logRT - mu) <= zThresh * sigma;

    keptRT = rawRT(keepMask);

end

function [A, k] = fit_zero_floor_power_curve(trialSizes, varianceValues)
% Fits V(N) = A * N^(-k) via OLS in log-log space.

    trialSizes = trialSizes(:);
    varianceValues = varianceValues(:);
    valid = isfinite(trialSizes) & trialSizes > 0 & isfinite(varianceValues) & varianceValues > 0;
    
    x = log(trialSizes(valid));
    y = log(varianceValues(valid));
    
    if numel(y) < 3 || numel(unique(x)) < 2
        A = NaN; k = NaN;
        return;
    end
    
    beta = [ones(numel(x), 1), x] \ y;
    A = exp(beta(1));
    k = -beta(2);
    
    if ~isfinite(A) || A <= 0 || ~isfinite(k) || k <= 0
        A = NaN; k = NaN;
    end
end