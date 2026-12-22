function Plot_subj_stairs(data_dir,save_dir,selectedK,subj)
%
% Plot the state time course for a specific participant considering K PL
% states as a stairs plot
%
% INPUT:
% data_dir      directory where LEiDA results are stored
% save_dir      directory to save results for selected optimal K
% selectedK     K defined by the user
% subj          subject defined by the user
%
% OUTPUT:
% .fig/.png     Plot of the state time course for a given value of K and
%               subject as a stairs plot
%
% Authors: Miguel Farinha, ICVS/2CA-Braga, miguel.farinha@ccabraga.pt
%          Joana Cabral, University of Lisbon, joanabcabral@tecnico.ulisboa.pt

% File with leading eigenvectors (output from LEiDA_data.m)
file_V1 = 'LEiDA_EigenVectors.mat';
% File with the Kmeans results (output from LEiDA_cluster.m)
file_cluster = 'LEiDA_Clusters.mat';

% Load required data:
if isfile([data_dir file_V1])
    load([data_dir file_V1], 'Time_sessions', 'Data_info', 'Scan_info', 'idx_data');
end
if isfile([data_dir file_cluster])
    load([data_dir file_cluster], 'Kmeans_results', 'rangeK');
end

% Scan of the subject of interest (first one found)
s = idx_data(find(contains(Scan_info.file(idx_data),string(subj)),1));
if isempty(s)
    error('LEiDA:subject','No scan found for subject ''%s''',string(subj));
end
subj_name = Data_info(s).name;
T = Time_sessions == s;

% Number of time points of the scan (the first and last have no eigenvector)
Tmax = nnz(T) + 2;

% Getting cluster assignments for the specific subject
Ctime = Kmeans_results{rangeK == selectedK}.IDX(T);

% Colormap for the figure
if selectedK < 13
    cmap = linspecer(selectedK, 'qualitative');
else
    cmap = linspecer(selectedK);
end

X = linspace(2,Tmax-1,Tmax-2)';
Y = zeros(Tmax-2,selectedK+1);
for i = 1:size(Y,2)-1
    Y(:,i) = (selectedK+1-i)+0.5*(Ctime == i);
end

disp(' ');
disp(['Plotting stairs state time courses for ' num2str(selectedK) ' clusters for participant ' subj_name ':'])
Fig = figure('Position', get(0, 'Screensize'));
subplot(1,1,1)
h = stairs(X,Y,'LineWidth',1.5);
for j = 1:selectedK
    h(j).Color = cmap(j,:);
end
h(selectedK + 1).Color = 'black';
h(selectedK + 1).LineStyle = 'none';
legend_titles = cell(1,selectedK+1);
legend_titles{1} = '';
for j = 1:selectedK
    legend_titles{j+1} = ['PL state ' num2str(selectedK +1 - j)];
end
yticklabels(legend_titles);
xlim([1 Tmax])
xticks(2:20:Tmax-2);
xlabel('Time (TR)', 'Fontsize', 12);
set(gca,'TickLength',[0 0])
box off
Save_png(Fig, fullfile(save_dir, ['K' num2str(selectedK) '_ClusterStairs.png']));
saveas(Fig, fullfile(save_dir, ['K' num2str(selectedK) '_ClusterStairs.fig']),'fig');
disp(['- Plot successfully saved as K' num2str(selectedK) '_ClusterStairs']);

