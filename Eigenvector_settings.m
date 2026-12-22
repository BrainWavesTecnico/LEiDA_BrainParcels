function Settings = Eigenvector_settings(P)
%
% Settings of LEiDA_Main that determine the leading eigenvectors. They are
% saved with the eigenvectors to detect if they change (see LEiDA_Start and
% Changed_settings).
%
% INPUT:
% P         parameters set in LEiDA_Main
%
% OUTPUT:
% Settings  struct with the settings
%
% Author: Joana Cabral, University of Lisbon, joanabcabral@tecnico.ulisboa.pt

names = {'Data_directory','Data_space','File_pattern','Data_orientation','Data_variable',...
         'Subject_list','N_areas','apply_filter'};
% Settings only used to parcellate data in MNI space
if strcmpi(P.Data_space,'MNI')
    names = [names {'Parcellation'}];
end
% Settings only used to filter the data
if P.apply_filter
    names = [names {'flp','fhi','TR'}];
end
for n = 1:numel(names)
    Settings.(names{n}) = P.(names{n});
end
