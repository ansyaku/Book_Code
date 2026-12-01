function out = prefix_names(pre, names)
%PREFIX_NAMES {'a','b'} -> {'pre:a','pre:b'}
out = cellfun(@(s) [pre ':' s], names, 'UniformOutput', false);
end
