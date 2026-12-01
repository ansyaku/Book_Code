function e = mnl_entropy(b, yvec, x)
%MNL_ENTROPY Ukuran berbasis entropi, Multinomial PF Model (proc entropy).
%   sst = obs * entropi distribusi marginal
%   sse = jumlah entropi probabilitas prediksi tiap observasi
%   (Salah ketik GAUSS 'sseei' vs 'ssei' di dalam loop sudah dibetulkan.)
[yvec, J] = mnl_y(yvec);
obs = numel(yvec);
pm  = accumarray(yvec, 1, [J 1]) / obs;
sst = obs * (-sum(pm .* log(pm)));

P   = mnl_prob(b, x);
plp = P .* log(P);
plp(P == 0) = 0;                          % 0*ln(0) = 0
sse = -sum(plp(:));

e = entropy_struct(sst, sse, sst - sse);
end
