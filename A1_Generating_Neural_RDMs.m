% =========================================================================
% Step 1: Build Neural Representational Similarity Matrices (RSMs)
% =========================================================================
% This script computes 56x56 RSMs from IT and PFC spiking activity using a
% sliding window (100 ms width, 5 ms step). For each time window, we:
%   1. Extract spike counts for each neuron across 56 conditions
%      (28 unambiguous stimuli in Scheme A + 28 in Scheme B).
%   2. Normalise each neuron's response across conditions (range [0,1]).
%   3. Compute pairwise Spearman correlations between conditions.
% The output is a cell array of RSMs (one per time window) saved as .mat.
%
% Dependencies: custom functions Schema(), Correctness(), Stimuli(),
%               neuron_in_target_area_windowed() must be in the path.
% =========================================================================

clear; clc; close all;

%% ---------------------------- Parameters ---------------------------------
% folder_address = '...\Dataset\catDog2BoundsData\spikesOnly';  % <-- EDIT
folder_address='D:\WORK\Computational Neuroscience_Dr.Karimi\Dataset\catDog2BoundsData\spikesOnly';
session_dir    = dir(folder_address);
session_dir    = session_dir(3:end-1);

% Analysis window (seconds relative to sample onset)
start_point = -3.5;
end_point   =  2.7;
window_width = 0.1;      % 100 ms
step_size    = 0.005;    %  5 ms

% Data dimensions
n_conditions  = 56;      % 28 unambiguous stimuli per scheme
n_PFC_neurons = 549;
n_IT_neurons  = 154;
Fs            = 1000;    % sampling rate (Hz)
corr_type     = 'Spearman';

% Parallel pool settings
num_cores = 2;
%% --------------------------- Run for both areas ---------------------------
build_area_RSM('PFC', n_PFC_neurons, session_dir, start_point, end_point, ...
               window_width, step_size, Fs, corr_type, num_cores, folder_address,n_conditions);

build_area_RSM('IT', n_IT_neurons, session_dir, start_point, end_point, ...
               window_width, step_size, Fs, corr_type, num_cores, folder_address,n_conditions);

delete(gcp('nocreate'));  % close parallel pool
disp('All RSMs computed successfully.');
%% ------------------------ Helper function ---------------------------------
% Build RSM for one brain area (IT or PFC)
function build_area_RSM(area_name, n_neurons, session_dir, ...
                        start_point, end_point, window_width, step_size, ...
                        Fs, corr_type, num_cores, folder_address,n_conditions)
    
    % Time windows
    time_points = start_point : step_size : end_point;
    n_windows = length(time_points);
    fprintf('\n=== Processing %s (%d neurons) ===\n', area_name, n_neurons);
    fprintf('Total time windows: %d\n', n_windows);
    
    % Preallocate output cell
    RSM_cell = cell(1, n_windows);
    for i = 1:n_windows
        RSM_cell{i} = zeros(n_conditions, n_conditions);
    end
    
    % Parallel pool
    if isempty(gcp('nocreate'))
        parpool(num_cores);
    end
    
    parfor win_idx = 1:n_windows
        % Current analysis window [start, end] in seconds
        t_center = time_points(win_idx);
        analysis_win = [t_center - window_width/2, t_center + window_width/2];
        
        fprintf('%s window %d/%d (%.3f s)\n', area_name, win_idx, n_windows, t_center);
        
        % Collect spike counts per neuron per condition
        activity = nan(n_conditions, n_neurons);
        neuron_counter = 0;
        
        for sess = 1:length(session_dir)
            % Load session data
            data = load(fullfile(folder_address, session_dir(sess).name));
            
            % Identify correct trials for each scheme
            correct_trials_A = intersect(Schema(data.spikeTimes, data.trialInfo, 'A'), ...
                                         Correctness(data.spikeTimes, data.trialInfo, 1));
            correct_trials_B = intersect(Schema(data.spikeTimes, data.trialInfo, 'B'), ...
                                         Correctness(data.spikeTimes, data.trialInfo, 1));
            
            % Stimulus indices (1..28) for each trial
            stim = Stimuli(size(data.spikeTimes,1), data.trialInfo.morphLine(), data.trialInfo.morphPercent);
            
            % Get neurons in the current area for this session
            area_neurons = find(strcmp(data.unitInfo.area, area_name));
            n_area_neurons = length(area_neurons);
            if n_area_neurons == 0
                continue;
            end
            
            % Pre-extract windowed spike counts for all correct trials (optional optimisation)
            % We'll call neuron_in_target_area_windowed per condition group.
            
            % --- Scheme A conditions (1..28) ---
            for cond = 1:28
                trials_cond = find(stim == cond);
                trials_use = intersect(trials_cond, correct_trials_A);
                if isempty(trials_use)
                    continue;  % leave as NaN
                end
                % Compute firing rate (spikes/s) for each neuron in this condition
                for n_idx = 1:n_area_neurons
                    % neuron_in_target_area_windowed returns a cell array of trial-wise spike counts
                    neuron_data = neuron_in_target_area_windowed(data.spikeTimes, data.unitInfo, ...
                                        trials_use, analysis_win, Fs, area_name);
                    if isempty(neuron_data) || isempty(neuron_data{n_idx})
                        continue;
                    end
                    % Average spikes over trials, then sum over time -> count per window
                    spike_counts = mean(sum(neuron_data{n_idx}, 2));
                    activity(cond, neuron_counter + n_idx) = spike_counts;
                end
            end
            
            % --- Scheme B conditions (29..56, map to 1..28 internally) ---
            for cond = 1:28
                trials_cond = find(stim == cond);
                trials_use = intersect(trials_cond, correct_trials_B);
                if isempty(trials_use)
                    continue;
                end
                for n_idx = 1:n_area_neurons
                    neuron_data = neuron_in_target_area_windowed(data.spikeTimes, data.unitInfo, ...
                                        trials_use, analysis_win, Fs, area_name);
                    if isempty(neuron_data) || isempty(neuron_data{n_idx})
                        continue;
                    end
                    spike_counts = mean(sum(neuron_data{n_idx}, 2));
                    activity(cond + 28, neuron_counter + n_idx) = spike_counts;
                end
            end
            
            neuron_counter = neuron_counter + n_area_neurons;
        end
        % Select only the 56 unambiguous conditions (all stimuli are unambiguous here)
        % The code selects cat1(1-7), cat2(8-14), dog1(15-21), dog2(22-28)for Scheme A
        % and cat1(29-35), dog1(36-42), cat2(43-49), dog2(50-56)for Scheme B
        % which exactly correspond to 1:28 (scheme A) and 29:56 (scheme B). No further selection needed.
        cat1 = [1,2,3,4,5,6,7];cat2 = cat1+7;dog1 = cat2+7;dog2 = dog1+7;
        activity = activity([cat1,cat2,dog1,dog2,cat1+28,dog1+28,cat2+28,dog2+28],:);
        % Normalise each neuron's responses across conditions (range 0-1)
        activity_norm = normalize(activity, 2, 'range', [0 1]);
        
        % Compute correlation matrix (Spearman) between conditions
        RSM = corr(activity_norm', 'Type', corr_type, 'Rows', 'pairwise');
        RSM_cell{win_idx} = RSM;
    end    
    % Save result
    filename = sprintf('RSMs_56x56_%s_windowwidth%.3f_stepsize%.3f.mat', ...
                       area_name, window_width, step_size);
    correlation_saved = RSM_cell;
    save(filename, 'correlation_saved');
    fprintf('Saved: %s\n', filename);
end


function activity=Schema(spikeTimes,trialInfo,scheme)
%   scheme     - scheme to filter by, can be 'A', 'B', or 'both'
    n=0;
    activity = [];
    for trl = 1:size(spikeTimes,1)
        if (((strcmp(scheme, 'A') && strcmp(trialInfo.scheme(trl),scheme)) || ...
            (strcmp(scheme, 'B') && strcmp(trialInfo.scheme(trl),scheme)) || ...
            (strcmp(scheme, 'both')))) && trialInfo.badTimingTrials(trl)==0 ...
            && trialInfo.badTrials(trl)==0
            n=n+1;
            activity(n) = trl;
        end
    end
end

function activity=Correctness(spikeTimes,trialInfo,correct)
%   scheme     - scheme to filter by, can be 'A', 'B', or 'both'
    n=0;
    activity = [];
    for trl = 1:size(spikeTimes,1)
        if (trialInfo.correct(trl)== correct)
            n=n+1;
            activity(n) = trl;
        end
    end
end


function stim = Stimuli(number_of_trials, trialInfo_morphLine,trialInfo_morphPercent)
    % number_of_trials = size(spikeTimes,1)
    % trialInfo_morphLine = trialInfo.morphLine
    stim = zeros(1,number_of_trials);
    for trl=1:number_of_trials
        if strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==100
            stim(trl)=1;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'cat2') && trialInfo_morphPercent(trl)==80
            stim(trl)=2;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'cat2') && trialInfo_morphPercent(trl)==60
            stim(trl)=5;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'cat2') && trialInfo_morphPercent(trl)==40
            stim(trl)=12;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'cat2') && trialInfo_morphPercent(trl)==20
            stim(trl)=9;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==100
            stim(trl)=8;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==80
            stim(trl)=3;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==80
            stim(trl)=4;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==80
            stim(trl)=11;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==80
            stim(trl)=10;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==60
            stim(trl)=6;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==60
            stim(trl)=7;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==60
            stim(trl)=14;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==60
            stim(trl)=13;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==40
            stim(trl)=19;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==40
            stim(trl)=21;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==40
            stim(trl)=28;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==40
            stim(trl)=27;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==20
            stim(trl)=16;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==20
            stim(trl)=18;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==20
            stim(trl)=25;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==20
            stim(trl)=24;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==0
            stim(trl)=15;
        elseif strcmp(trialInfo_morphLine{trl,1},'dog1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==80
            stim(trl)=17;
        elseif strcmp(trialInfo_morphLine{trl,1},'dog1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==60
            stim(trl)=20;
        elseif strcmp(trialInfo_morphLine{trl,1},'dog1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==40
            stim(trl)=26;
        elseif strcmp(trialInfo_morphLine{trl,1},'dog1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==20
            stim(trl)=23;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==0
            stim(trl)=22;

            % now borderline stims
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'cat2') && trialInfo_morphPercent(trl)==50
            stim(trl)=29;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==50
            stim(trl)=30;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==50
            stim(trl)=31;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog1') && trialInfo_morphPercent(trl)==50
            stim(trl)=32;
        elseif strcmp(trialInfo_morphLine{trl,1},'cat2') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==50
            stim(trl)=33;
        elseif strcmp(trialInfo_morphLine{trl,1},'dog1') && strcmp(trialInfo_morphLine{trl,2},'dog2') && trialInfo_morphPercent(trl)==50
            stim(trl)=34;
        end
    end
end


function activity_area = neuron_in_target_area_windowed(spikeTimes,unitInfo, selected_trials,analysis_window, Fs, PFC_IT)
    area = strcmp(unitInfo.area,PFC_IT);
    activity_area = cell(1,sum(area));
    activity_area(:) = {zeros(size(selected_trials,2),round(diff(analysis_window)*Fs+1))};
    nrn = 0;
    for neuron = find(area)'
        nrn = nrn+1;
        for n=1:size(selected_trials,2)
            tmp_spikes = spikeTimes{selected_trials(n),neuron};
            tmp_spikes(tmp_spikes<analysis_window(1) | tmp_spikes>analysis_window(2))=[];
            spk_times=zeros(1,round(diff(analysis_window)*Fs+1));
            spk_times(round(tmp_spikes*Fs)-round(analysis_window(1)*Fs)+1)=1;
            activity_area{nrn}(n,:)=spk_times;
        end
    end

end


