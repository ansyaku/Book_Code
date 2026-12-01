function tf = releq(a, b, tol)
%RELEQ Padanan all.equal() R: selisih relatif rata-rata < tol.
if nargin < 3, tol = 1.5e-8; end
a = double(a(:)); b = double(b(:));
tf = numel(a) == numel(b) && mean(abs(a - b)) / max(mean(abs(b)), eps) < tol;
end
