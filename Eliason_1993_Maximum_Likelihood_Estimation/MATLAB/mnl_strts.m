function b = mnl_strts(yvec, x)
%MNL_STRTS Nilai awal Multinomial PF Model (proc strts, hlm. 75-77).
%   yvec bilangan bulat 1..J (kategori J = acuan); x kolom pertama = 1.
%   Urutan b = vec(bm), bm = kh x (J-1): koefisien kategori 1, lalu 2, ...
%
%   CATATAN KOREKSI: di GAUSS 'dl = pmarg - vc*dv' dengan pmarg dan dv
%   vektor BARIS -> tidak konformabel untuk h > 1. Maksudnya vektor kolom.
%   ('h = maxc(y)-1' dipakai sebelum y didefinisikan; maksudnya maxc(yvec)-1.)
[yvec, ~, h, Y] = mnl_y(yvec);
x   = double(x);
kh  = size(x, 2);
obs = numel(yvec);

xx     = x' * x;
xy     = x' * Y;                          % kh x h
pmarg  = (sum(Y, 1) / obs)';              % h x 1
pmargl = 1 - sum(pmarg);                  % kategori acuan J
dv     = log(pmarg / pmargl);             % log-odds marginal
vc     = diag(pmarg) - pmarg * pmarg';

dl   = pmarg - vc * dv;
bmls = xx \ xy;
vv   = zeros(kh, h);
vv(1, :) = dl';
bm = (bmls - vv) / vc;                    % (bmls - vv) * inv(vc)
b  = bm(:);
end
