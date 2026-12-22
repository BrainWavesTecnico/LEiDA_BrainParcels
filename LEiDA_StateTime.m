function LEiDA_StateTime

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                  LEADING EIGENVECTOR DYNAMICS ANALYSIS            
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Function to plot the state time courses for all participants and plot the
% state time courses for a specific subject. The user should select a value
% for K and a subject to analyse. This function contains two sections: (A)
% user input parameters; and (B) code to plot the state time curses for the
% select K and subject. The user should only need to adapt section A.
%
% Start by reading the README.md file.
%
% A: User input parameters
% B: Analysis plots for selected K and subject:
%    - Plot state time courses for all participants
%    - Plot cluster blocks on the fMRI time series for specific subject
%    - Plot cluster stairs for specific subject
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
% Subject to plot: subject ID or any other part of the file path that
% identifies the scan (the first scan found is plotted):
Subject = 'sub-01';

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
disp(['%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% STATE TIME COURSES FOR K = ' num2str(SelectK) ' CLUSTERS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%'])

% Plot state time courses for all subjects by condition
Plot_K_state_time(leida_res,stats_file,K_dir,SelectK);

% Plot state time course for specific subject and fMRI signal
Plot_subj_cluster_blocks(leida_res,K_dir,SelectK,Subject);

% Plot state time course for specific subject as stairs plot
Plot_subj_stairs(leida_res,K_dir,SelectK,Subject);
