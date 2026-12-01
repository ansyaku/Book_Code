function [X, names] = as_design(x, n, prefix)
%AS_DESIGN Matriks desain; [] berarti konstanta saja (padanan .as_design di R).
%   x boleh matriks numerik atau table (nama kolom dipakai sebagai label).
if isempty(x)
    X = ones(n, 1);
    names = {'const'};
    return
end
if istable(x)
    names = x.Properties.VariableNames;
    X = table2array(x);
else
    X = double(x);
    names = arrayfun(@(j) sprintf('%s_%d', prefix, j), 1:size(X, 2), ...
                     'UniformOutput', false);
end
if size(X, 1) ~= n
    error('Jumlah baris matriks desain tidak sama dengan length(y)');
end
end
