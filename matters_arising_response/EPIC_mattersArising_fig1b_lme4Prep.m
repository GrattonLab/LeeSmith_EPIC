%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EPIC - Matters Arising
%
%% What this script does:
% Parametric Variance Decomposition
% Isolates true day-to-day drift from within-session trial noise by
% parameterizing Equation 1 using the full 18-session dataset.
%
%% What this script outputs:
% Export trial-level dataset to run LME4
% Create one CSV file per task containing trial-level RT data
% Output columns: subjID, RT, n0cong, congruency effect code (EC), session
% CODING
% ------
% CongruencyStatus:
%   1 = Congruent
%   2 = Incongruent
% CongruencyEC:
%   -0.5 = Congruent
%   +0.5 = Incongruent
%
% Created on 07/07/2026
% Last modified on 11/13/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

rng('shuffle')

%% Parameter settings
% Participant information
tmpSubjID = 1:12;
subjExcld = [1, 2, 11, 9];  % excluded participants
subjID = setdiff(tmpSubjID, subjExcld);
nSubj = length(subjID);

% Task information
nTask = 3;
taskIndx = [1, 3, 4];
taskStrng = {'Flanker','PrimeProbe','STROOP'};
nCond = 2;
nSession = 18;

taskFileNames = { ...
    'Flanker_RT_TrialLevel.csv', ...
    'PrimeProbe_RT_TrialLevel.csv', ...
    'STROOP_RT_TrialLevel.csv'};

for t = 1:nTask
    SubjectID        = [];
    RT               = [];
    CongruencyStatus = [];
    CongruencyEC     = [];
    Session          = [];
    TrialSequence    = [];
    for i = 1:nSubj
        currentSubject = subjID(i);
        opts = detectImportOptions('session_numbering.xlsx');
        opts.Sheet = ['subj' num2str(subjID(i))];
        tmpMat = readmatrix('session_numbering.xlsx',opts);
        sessionID = tmpMat(:,taskIndx(t));
        sessionID = sessionID(1:nSession);

        dir = ['EPIC' num2str(currentSubject)];
        for j = 1:nSession
            %% Load data
            fileID = [dir '/' taskStrng{t} '/run' num2str(sessionID(j))];
            load(fileID) % Assumed to contain 'allData'

            %% Current trial congruency
            matn0cong = nan(length(allData),1);
            if t == 3  % Stroop
                for m = 1:length(allData)
                    if allData{m,3} == 0
                        matn0cong(m) = 3;
                    elseif allData{m,3} == 1
                        matn0cong(m) = 2;
                    elseif allData{m,3} == 2
                        matn0cong(m) = 1;
                    else
                        error('Stroop congruency parsing error.');
                    end
                end
                T = table(matn0cong,double(cell2mat(allData(:,6))),double(cell2mat(allData(:,5))),'VariableNames',["n0cong","acc","rt"]);
            else  % Flanker & Prime-Probe
                for m = 1:length(allData)
                    if strcmp(allData(m,1),'CONGRUENT')
                        matn0cong(m) = 1;
                    elseif strcmp(allData(m,1),'INCONGRUENT')
                        matn0cong(m) = 2;
                    else
                        error('Flanker/PrimeProbe congruency parsing error.');
                    end
                end
                T = table(matn0cong, double(cell2mat(allData(:,4))), double(cell2mat(allData(:,5))), 'VariableNames', ["n0cong","acc","rt"]);
            end

            tempT = T(T.acc==1,:);
            if t == 3  % Stroop
                tempT = tempT(tempT.n0cong ~= 3,:);
            end
            nRows = height(tempT);
            %% Create effect coding & sequential trial numbering
            ec = nan(nRows,1);
            ec(tempT.n0cong == 1) = -0.5; % Congruent
            ec(tempT.n0cong == 2) = +0.5; % Incongruent
            
            trialSeqVector = (1:nRows)';  % Continuous single-trial sequence vector

            %% Append rows
            SubjectID = [SubjectID; repmat(currentSubject,nRows,1)];
            RT = [RT; 1000*tempT.rt];
            CongruencyStatus = [CongruencyStatus; tempT.n0cong];
            CongruencyEC = [CongruencyEC; ec];
            Session = [Session; repmat(j,nRows,1)];
            TrialSequence = [TrialSequence; trialSeqVector]; % <-- NEW TRACKING PROPERTY
        end
    end
    %% Create final output table
    OutTable = table( ...
        SubjectID, ...
        RT, ...
        CongruencyStatus, ...
        CongruencyEC, ...
        Session, ...
        TrialSequence);

    %% Save CSV
    writetable(OutTable,taskFileNames{t});
    fprintf('Saved %s\n',taskFileNames{t});
    fprintf('Rows exported: %d\n',height(OutTable));
end

%% Run LME4 in R
% output saved in:
ICClc = '/project/dir/';
outputDir = [ICClc '/EPIC'];
outputfile = 'Subject_Level_Model_Summary.csv';

%% Read LME4 output and compute variance ratios
summaryTable = readtable([outputDir '/' outputfile]);

% Convert SubjectID to categorical/string for reliable indexing
summaryTable.SubjectID = string(summaryTable.SubjectID);

tasks = {'Flanker', 'PrimeProbe', 'STROOP'};
uniqueSubs = unique(summaryTable.SubjectID);
nSubs = length(uniqueSubs);

% Matrix to store ratios: Rows = Subjects, Columns = Tasks
ratioMatrix = nan(nSubs, length(tasks));

for t = 1:length(tasks)
    for s = 1:nSubs
        rowIdx = strcmp(summaryTable.Task, tasks{t}) & ...
                 strcmp(summaryTable.SubjectID, uniqueSubs(s));
        if any(rowIdx)
            % Compute Ratio: (Between-Session Drift / Trial Residual Noise) * 100
            betweenVar = summaryTable.CongruencySlopeVariance(rowIdx);
            withinVar  = summaryTable.ResidualVariance(rowIdx);
            ratioMatrix(s, t) = (betweenVar / withinVar) * 100;
        end
    end
end

%% Plot results
figure('Color', 'w', 'Position', [100, 100, 550, 500]);
hold on;

% Define clean, modern color palette
grayColor = [0.65, 0.65, 0.65];
accentColor = [0.0, 0.45, 0.74]; % Deep high-impact journal blue

%% Plot Individual Subject Trajectories (Spaghetti Lines)
% Add subtle horizontal jittering to separate points visually
jitterAmount = 0.04;
rng(42); % Seed for reproducible jitter

for s = 1:nSubs
    xData = (1:length(tasks)) + (rand(1, length(tasks)) - 0.5) * jitterAmount;
    yData = ratioMatrix(s, :);
    
    % Plot faded individual points and connecting lines
    plot(xData, yData, '-', 'Color', [grayColor, 0.4], 'LineWidth', 1.2);
    plot(xData, yData, 'o', 'MarkerEdgeColor', grayColor, ...
         'MarkerFaceColor', 'w', 'MarkerSize', 5);
end

%% Calculate and Plot Group Summary Statistics
groupMeans = mean(ratioMatrix, 1, 'omitnan');
groupSEMs  = std(ratioMatrix, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(ratioMatrix), 1));
% 95% Confidence Intervals
ci95 = groupSEMs * 1.96; 

% Overlay Group Summary Bars/Points
for t = 1:length(tasks)
    % Draw 95% CI Error Bar
    errorbar(t, groupMeans(t), ci95(t), 'Color', accentColor, ...
             'LineWidth', 3, 'CapSize', 0);
    
    % Draw heavy group mean point
    plot(t, groupMeans(t), 's', 'MarkerEdgeColor', accentColor, ...
         'MarkerFaceColor', accentColor, 'MarkerSize', 10);
end

% Draw the 5% Benchmark Critique Line
xlims = [0.5, length(tasks) + 0.5];
plot(xlims, [5, 5], 'r--', 'LineWidth', 1.5);
%text(3, 6.2, '\bf 5% Variance', 'Color', 'r', 'FontSize', 10);

tasks_print = {'Flanker','Prime-probe','Stroop'};
set(gca, 'XLim', xlims, 'XTick', 1:length(tasks), 'XTickLabel', tasks_print, ...
         'FontSize', 12, 'TickDir', 'out', 'Box', 'off', 'LineWidth', 1.2);
set(gca, 'FontSize', 14);
ylabel('Session-to-trial variance ratio (%)', ...
       'FontSize', 14, 'FontWeight', 'bold');

% Scale Y axis tightly but leave headroom for clarity
maxVal = max(ratioMatrix(:));
ylim([0, max([maxVal * 1.15, 12])]); 
ylim([0 25]);
grid on;
set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.4);
hold off;