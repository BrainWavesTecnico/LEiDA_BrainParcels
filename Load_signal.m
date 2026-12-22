function signal = Load_signal(file,data_variable)
%
% Load the time series of one scan from a .mat, .txt or .1D file
%
% INPUT:
% file            full path of the file
% data_variable   name of the variable/field with the time series in .mat
%                 files ('' to detect it automatically)
%
% OUTPUT:
% signal          time series, in the orientation of the file
%
% Author: Joana Cabral, University of Lisbon, joanabcabral@tecnico.ulisboa.pt

[~,~,ext] = fileparts(file);
if strcmpi(ext,'.mat')
    S = load(file);
    names = fieldnames(S);
    if ~isempty(data_variable)
        if ~isfield(S,data_variable)
            error('LEiDA:variable','Variable ''%s'' not found in %s (variables: %s)', ...
                  data_variable, file, strjoin(names',', '));
        end
        signal = S.(data_variable);
    elseif numel(names) == 1
        signal = S.(names{1});
    elseif isfield(S,'data')
        signal = S.data;
    else
        % Use the largest numeric matrix in the file
        sizes = cellfun(@(n) isnumeric(S.(n))*numel(S.(n)), names);
        [~,ind] = max(sizes);
        signal = S.(names{ind});
    end
    % Time series inside a struct
    if isstruct(signal)
        if ~isempty(data_variable) && isfield(signal,data_variable)
            signal = signal.(data_variable);
        elseif isfield(signal,'data')
            signal = signal.data;
        else
            error('LEiDA:variable','Could not find the time series in %s; set Data_variable', file);
        end
    end
else
    % Text files (.txt, .1D, ...)
    signal = importdata(file);
    if isstruct(signal)
        signal = signal.data;
    end
end
signal = double(signal);
