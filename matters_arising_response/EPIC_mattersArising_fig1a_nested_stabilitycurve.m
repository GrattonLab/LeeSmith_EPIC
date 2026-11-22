%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EPIC - Matters Arising
%
%% What this script does:
% Draw stability curves with our original method 1 (absolute difference
% between a reference set and a growing test set) but data are accumulated
% in a nested sampling approach across and within sessions
%
%% What this script outputs: 
% stability curve (original EPIC curve) vs. new stability curve with
% nested data accumulation
% [(Reply to Matters arising) Figure 1a]
%
% Created on 07/03/2026
% Last modified on 11/13/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

preserveTemporalOrder = 1;  % 1: preserve session and trial orders when adding bins

rng('shuffle')

%% Parameter settings
% Participant information
tmpSubjID = 1:12;
subjExcld = [1, 2, 11, 9];  % excluded participants
subjID = setdiff(tmpSubjID, subjExcld);
nSubj = length(subjID);

% Task information
nTask = 3;  % 1: Flanker, 2: Prime-Probe, 3: Stroop
taskIndx = [1, 3, 4];  % Congruency tasks (1=FL, 3=PP, 4=ST); you need session_numbering.xlsx
taskStrng = {'Flanker','PrimeProbe','STROOP'};
nSession = 18;  % People do it for 9 weeks and each task is used during two sessions each week
nBlocks = 4;  % per session; 4*~100=400 trials tested per session
nBlocksT = nSession*nBlocks;  % 72
bD = 2;  % break blocks into half (so you add ~50 trials (1 bin) per step)
nTotalBins = nBlocksT * bD; % 144 bins in total
nSteps = nTotalBins/2; % number of steps you add a bin to your test set; dividing by two because you split data into reference and test sets
nTrials = [100; 96; 108]./bD;  % number of trials added on each step (for each task): half a block
numTest = 5000; 

%% 1. Load raw data and divide them into bins (~50 consecutive trials)
conMSrt = cell(nTotalBins, nTask, nSubj);
incMSrt = cell(nTotalBins, nTask, nSubj);
for i_subj = 1:nSubj
    for t = 1:nTask
        dirStr = ['EPIC' num2str(subjID(i_subj))];
        opts = detectImportOptions('session_numbering.xlsx');
        opts.Sheet = ['subj' num2str(subjID(i_subj))];
        tmpMat = readmatrix('session_numbering.xlsx',opts);
        sessionID = tmpMat(:,taskIndx(t));
        sessionID = sessionID(1:nSession);

        % Step A: Pre-load and track all sessions into a composite cell/array
        % to accurately measure across-session practice trends
        sessionTables = cell(nSession, 1);
        sessMeansC = nan(nSession, 1);
        sessMeansI = nan(nSession, 1);
        for j = 1:nSession
            fileID = [dirStr '/' taskStrng{t} '/run' num2str(sessionID(j))];
            load(fileID);  % Loads allData
            matn0cong = nan(length(allData),1);
            if t == 3  % Stroop
                for m = 1:length(allData)
                    if allData{m,3} == 0, matn0cong(m) = 3;
                    elseif allData{m,3} == 1, matn0cong(m) = 2;
                    elseif allData{m,3} == 2, matn0cong(m) = 1;
                    else, error('Stroop congruency parsing error.');
                    end
                end
                T = table(matn0cong,double(cell2mat(allData(:,6))),double(cell2mat(allData(:,5))),'VariableNames',["n0cong","acc","rt"]);
            else  % Flanker & Prime-Probe
                for m = 1:length(allData)
                    if strcmp(allData(m,1),'CONGRUENT'), matn0cong(m) = 1;
                    elseif strcmp(allData(m,1),'INCONGRUENT'), matn0cong(m) = 2;
                    else, error('Flanker/PrimeProbe congruency parsing error.');
                    end
                end
                T = table(matn0cong, double(cell2mat(allData(:,4))), double(cell2mat(allData(:,5))), 'VariableNames', ["n0cong","acc","rt"]);
            end
            % Compute temporary uncorrected means for this session
            sessMeansC(j) = mean(T.rt(T.n0cong==1 & T.acc==1));
            sessMeansI(j) = mean(T.rt(T.n0cong==2 & T.acc==1));
            sessionTables{j} = T;
        end

        % Step B: Compute the linear regression trends over the 18 sessions
        X = [ones(nSession, 1), (1:nSession)'];
        Bc = X \ sessMeansC;  % Slope for congruent condition
        Bi = X \ sessMeansI;  % Slope for incongruent condition

        % Step C: Apply correction to individual trials and place into bins
        for j = 1:nSession
            T = sessionTables{j};
            corrC = Bc(2) * j;
            corrI = Bi(2) * j;

            % Subtract individual trial trends and preserve the base RT scale
            T.rt(T.n0cong==1) = T.rt(T.n0cong==1) - corrC + mean(sessMeansC);
            T.rt(T.n0cong==2) = T.rt(T.n0cong==2) - corrI + mean(sessMeansI);

            % Sort corrected trials into your participant-block bins
            for b = 1:8
                idx = (j-1)*8 + b;
                T_bin = T((b-1)*nTrials(t)+1 : b*nTrials(t), :);
                conMSrt{idx, t, i_subj} = 1000*T_bin.rt(T_bin.n0cong==1 & T_bin.acc==1);
                incMSrt{idx, t, i_subj} = 1000*T_bin.rt(T_bin.n0cong==2 & T_bin.acc==1);
            end
        end
    end
end

t = 1;  % Use flanker task
targetSubjID = 7;  % Choose between [3-8, 10, 12];
i_subj = find(subjID == targetSubjID);

%% 2. Original EPIC Method 1
absdiff_orig = nan(numTest, nSteps);
conNT = nan(numTest, nSteps);  % real trial count
incNT = nan(numTest, nSteps);
AsignBase = [zeros(1, nSteps),ones(1, nSteps)];  % 0s for reference, 1s for test set
for k = 1:numTest
    blockreasign = randperm(nTotalBins); % scramble the order
    Asigner = AsignBase(blockreasign);
    conRefFL = conMSrt(Asigner==0, t, i_subj);  % reference pool cells
    incRefFL = incMSrt(Asigner==0, t, i_subj);
    conTestFL_T = conMSrt(Asigner==1, t, i_subj);  % test pool cells
    incTestFL_T = incMSrt(Asigner==1, t, i_subj);

    % Reference set congruency effect (CE)
    refIncMat = vertcat(incRefFL{:});
    refConMat = vertcat(conRefFL{:});
    refCE_orig = mean(refIncMat) - mean(refConMat);
     
    % Test set
    TestConFL = [];
    TestIncFL = [];
    testorder = datasample(1:nSteps, nSteps, 'Replace', false);
    for s = 1:nSteps
        TestConFL = [TestConFL; conTestFL_T{testorder(s)}];
        TestIncFL = [TestIncFL; incTestFL_T{testorder(s)}];
        conNT(k,s) = length(TestConFL);
        incNT(k,s) = length(TestIncFL);
        absdiff_orig(k,s) = abs(refCE_orig - (mean(TestIncFL)-mean(TestConFL)));
    end
end
mean_diff_orig = mean(absdiff_orig, 1, 'omitnan');
mean_trials_orig = mean(conNT, 1, 'omitnan') + mean(incNT, 1, 'omitnan');

%% 3. Draw new stability curves preserving session-level information
nRefSessions = nSession/2;
nTestSessions = nSession - nRefSessions;
K_steps = 1:nTestSessions;  % Number of test sessions pooled
bins_per_session = nBlocks*bD;  % 8 bins per session
n_steps = 1:bins_per_session;  % each session has 4 blocks and you're adding half the block per step

%% Preallocate storage
permutation_diffs_CE = nan(numTest, length(K_steps), length(n_steps));
for perm = 1:numTest
    % Stratify 18 sessions into 9 reference and 9 test halves
    shuffled_sessions = randperm(nSession);
    ref_session_idx = shuffled_sessions(1:nRefSessions);
    test_session_idx = shuffled_sessions(nRefSessions+1:end);

    % --- Reference set CE: Pooled trial-level calculation ---
    ref_con_trials = [];
    ref_inc_trials = [];
    for s_ref = ref_session_idx
        idx_range = ((s_ref-1)*bins_per_session + 1) : (s_ref*bins_per_session);
        ref_con_trials = [ref_con_trials; vertcat(conMSrt{idx_range, t, i_subj})];
        ref_inc_trials = [ref_inc_trials; vertcat(incMSrt{idx_range, t, i_subj})];
    end
    gold_standard_CE = mean(ref_inc_trials) - mean(ref_con_trials);

    for k_idx = 1:length(K_steps)
        K = K_steps(k_idx);
        % Take the accumulated pool of K sessions
        accumulated_k_sessions = test_session_idx(1:K);
        if preserveTemporalOrder == 1
            % Preserve chronological session order
            active_test_sessions = sort(accumulated_k_sessions);
        else
            % Unsorted session selection
            active_test_sessions = accumulated_k_sessions;
        end

        for n_idx = 1:length(n_steps)
            n = n_steps(n_idx);
            test_con_trials = [];
            test_inc_trials = [];
            for s_active = active_test_sessions
                % Determine bin indices for this specific active session
                sess_bin_start = (s_active - 1) * bins_per_session;           
                if preserveTemporalOrder == 1
                    % Take the FIRST 'n' chronological bins inside this session
                    bin_indices = sess_bin_start + (1:n);
                else
                    % Take 'n' randomized bins inside this session
                    rand_bin_offsets = randperm(bins_per_session, n);
                    bin_indices = sess_bin_start + rand_bin_offsets;
                end       
                % Pool raw trial vectors across selected bins
                test_con_trials = [test_con_trials; vertcat(conMSrt{bin_indices, t, i_subj})];
                test_inc_trials = [test_inc_trials; vertcat(incMSrt{bin_indices, t, i_subj})];
            end

            % --- Calculate CE from pooled raw trials (matching Original EPIC) ---
            test_CE = mean(test_inc_trials) - mean(test_con_trials);
            permutation_diffs_CE(perm, k_idx, n_idx) = abs(test_CE - gold_standard_CE);
        end
    end
end
mean_absolute_error_grid_CE = squeeze(mean(permutation_diffs_CE, 1, 'omitnan'));

%% 4. Plot results
% Use the split-half baseline calculated from method 1 above
unstratified_baseline_MAE = mean_diff_orig; 

trials_per_bin = nTrials(t); 
baseline_x_cumulative = (1:nSteps) * trials_per_bin; % 50 to 3600 trials

figure('Units', 'inches', 'Position', [2, 2, 6, 5]); 
hold on;
% Generate color gradient from light blue (K=1) to dark navy (K=9)
colors = [linspace(0.6, 0.05, length(K_steps))', ...
          linspace(0.8, 0.15, length(K_steps))', ...
          linspace(1.0, 0.45, length(K_steps))'];

plot_handles = [];
legend_labels = {};
lbl_counter = 1;

% Base trials per binned block per session
trials_per_session_steps = n_steps * trials_per_bin; % e.g., 50, 100, ..., 400

for k_idx = 1:length(K_steps)
    K = K_steps(k_idx);
    
    % Shift the X-axis by multiplying by the number of active sessions (K)
    cumulative_trials = K * trials_per_session_steps; 

    h = plot(cumulative_trials, mean_absolute_error_grid_CE(k_idx, :), ...
        '-o', 'Color', colors(k_idx, :), 'LineWidth', 1.5, ...
        'MarkerFaceColor', colors(k_idx, :), 'MarkerSize', 4);

    % Track specific steps for a clean, non-crowded legend
    if ismember(K, [1, 2, 5, 9])
        plot_handles(lbl_counter) = h;
        legend_labels{lbl_counter} = sprintf('%d Session(s) (Max %d trials)', K, max(cumulative_trials));
        lbl_counter = lbl_counter + 1;
    end
end

% --- Plot original EPIC stability curve ---
h_baseline = plot(baseline_x_cumulative, unstratified_baseline_MAE, ...
    ':', 'Color', [0.85 0.33 0.10], 'LineWidth', 2.5);
% Add the baseline handle to the legend array
plot_handles(lbl_counter) = h_baseline;
legend_labels{lbl_counter} = 'Original EPIC curve';

% Formatting on log scale to accommodate values from 50 to 3600 smoothly
set(gca, 'XScale', 'log', 'FontName', 'Helvetica', 'FontSize', 14);
grid on;
set(gca, 'GridLineStyle', ':', 'GridColor', [0.5 0.5 0.5], 'GridAlpha', 0.5);

% Labels and boundaries
xlabel('Total cumulative trials sampled across sessions', 'FontSize', 14.5, 'FontWeight', 'bold');
ylabel('Absolute difference from reference set (ms)', 'FontSize', 14.5, 'FontWeight', 'bold');

% Set intelligent tick marks spanning the entire dynamic range
global_ticks = [50, 100, 200, 400, 800, 1600, 3600];
set(gca, 'XTick', global_ticks, 'XTickLabel', string(global_ticks));
xlim([40, 4000]);
ylim([0 25]);
legend(plot_handles, legend_labels, 'Location', 'NE', 'Box', 'off');