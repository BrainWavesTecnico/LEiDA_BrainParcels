function LEiDA_TransitionsK

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                  LEADING EIGENVECTOR DYNAMICS ANALYSIS            
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Function to compute the transition probability matrix for each subject
% and compare the transition probabilities between conditions for a value
% of K chosen according to the analysis from LEiDA_Main. This function
% contains two sections: (A) user input parameters; and (B) code to compute
% the transition probability matrix and intergroup differences in
% transition probabilities. The user should only need to adapt section A.
%
% Start by reading the README.md file.
%
% A: User input parameters
% B: Analysis for selected K:
%    - Compute Transition Probability Matrix (TPM) for each participant
%    - Compare state-to-state transition probabilities between conditions
%    - Plot the mean TPM for each condition
%    - Plot the intergroup differences between transition probabilties
%
% Tutorial: README.md
% Version:  V2.0, October 2026
% Authors:  Joana Cabral, University of Lisbon, joanabcabral@tecnico.ulisboa.pt
%           Miguel Farinha, ICVS/2CA-Braga, miguel.farinha@ccabraga.pt

%% A: USER INPUT PARAMETERS

% Results_directory, run_name and Design_name, as set in LEiDA_Main:
Results_directory = '/path/to/results/';
run_name = 'MyStudy_AAL116';
Design_name = 'Controls_vs_Patients';

% Number of FC states K:
SelectK = 6;

% AFTER FILLING IN THE INPUT PARAMETERS:
% ||||||||||||||||||||||||||||||| CLICK RUN |||||||||||||||||||||||||||||||

%% B: ANALYSIS FOR THE SELECTED K

% Add the LEiDA functions (the folder containing this file) to the path
addpath(genpath(fileparts(mfilename('fullpath'))))

% Results of the run and statistics of the study design (from LEiDA_Main)
leida_res = [fullfile(Results_directory,['LEiDA_Results_' run_name]) filesep];
design_dir = [leida_res 'Design_' Design_name filesep];
stats_file = [design_dir 'LEiDA_Stats_FracOccup.mat'];
if ~isfile(stats_file)
    error('LEiDA:design','%s not found: run the design in LEiDA_Main first (Run_design = 1)',stats_file);
end
S = load([leida_res 'LEiDA_Clusters.mat'],'rangeK');
if ~any(S.rangeK == SelectK)
    error('LEiDA:design','K = %d is not in the range of K computed (%d to %d)',SelectK,S.rangeK(1),S.rangeK(end));
end

% Folder to save the results for the selected K (as in LEiDA_AnalysisK)
K_dir = [design_dir 'K' num2str(SelectK) filesep];
if ~exist(K_dir,'dir')
    mkdir(K_dir);
end

disp(' ')
disp(['%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% TRANSITIONS FOR K = ' num2str(SelectK) ' CLUSTERS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%'])

% Compute the transition probability matrix and perform hypothesis tests
LEiDA_stats_TransitionMatrix(leida_res,stats_file,K_dir,SelectK);

% Plot the mean transition probability matrix
Plot_K_tpm(K_dir,SelectK);

% Plot summary of differences in transition probabilities between conditions
Plot_K_diffs_transitions(K_dir,SelectK);
