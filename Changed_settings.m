function changed = Changed_settings(Saved,Current,n_areas_used)
%
% Names of the settings that differ between the saved eigenvectors and the
% current run (see Eigenvector_settings). Data_directory is not compared,
% since the same data may have been moved to another folder.
%
% INPUT:
% Saved         settings saved with the eigenvectors
% Current       settings of the current run
% n_areas_used  number of areas in the saved eigenvectors
%
% OUTPUT:
% changed       cell array with the names of the settings that differ
%
% Author: Joana Cabral, University of Lisbon, joanabcabral@tecnico.ulisboa.pt

changed = {};
names = union(fieldnames(Saved),fieldnames(Current));
for n = 1:numel(names)
    name = names{n};
    if strcmp(name,'Data_directory')
        continue
    end
    if ~isfield(Saved,name) || ~isfield(Current,name)
        % Settings present in only one of the runs (e.g. those of the filter)
        same = false;
    else
        same = isequal(Saved.(name),Current.(name));
        if strcmp(name,'N_areas') && isequal(Current.N_areas,n_areas_used)
            % All areas ([]) and their number are equivalent
            same = true;
        end
    end
    if ~same
        changed{end+1} = name; %#ok<AGROW>
    end
end
