function [X, names] = bvn_designs(n, x1, x2, x3, x4, x5)
%BVN_DESIGNS Lima matriks desain (cell 1x5) + label kolomnya.
xs = {x1, x2, x3, x4, x5};
X = cell(1, 5); names = cell(1, 5);
for j = 1:5
    [X{j}, names{j}] = as_design(xs{j}, n, sprintf('x%d', j));
end
end
